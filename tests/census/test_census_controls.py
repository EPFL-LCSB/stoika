"""Negative and adversarial checks for the CENSUS evidence machinery.

The positive controls live in ``run_exact_controls.py``.  These tests prove
that the *checker* fails when it should: a corrupted result record, a false
exclusion, an interrupted observation and a bit/flux mismatch must all be
caught rather than silently accepted.

Solver calls made here are charged to a ledger private to the test session
(see ``LEDGER`` below), so running the tests never alters a phase's evidence.
"""
from __future__ import annotations

import json
import os
import sys
import tempfile
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "census"))
sys.path.insert(0, str(REPO / "src"))

from census_comparators import DirectMembership, Enumeration  # noqa: E402
from census_fixtures import BY_NAME  # noqa: E402
from census_ledger import CensusLedger  # noqa: E402
from census_reference import (  # noqa: E402
    Case, CardinalityMILP, NumericalPolicy, SubsetReference, check_bounds,
)

# These tests issue real native calls. They are charged to a ledger private to
# this test session, never to a phase's evidence ledger: the 2026-09-14 phase is
# closed, and appending test calls to it exhausted its cap and altered its
# record. To charge the calls to a live phase, set CENSUS_TEST_LEDGER and
# CENSUS_TEST_PHASE_ID explicitly.
PHASE_ID = os.environ.get("CENSUS_TEST_PHASE_ID", "census_tests")
LEDGER = Path(os.environ.get("CENSUS_TEST_LEDGER")
              or Path(tempfile.mkdtemp(prefix="census-test-ledger-"))
              / "ledger.jsonl")


def _led():
    return CensusLedger.open(LEDGER, phase_id=PHASE_ID, call_cap=10_000,
                             wall_cap_sec=6 * 3600)


def _case(name: str) -> Case:
    f = BY_NAME[name]
    return Case(case_id=f.name, reactions=f.reactions, counted=f.counted,
                requirement=f.requirement, counting_mode="net_flux")


# --------------------------------------------------------------------------
# the checker itself -- no solver needed
# --------------------------------------------------------------------------
def test_checker_accepts_a_correct_bound_pair():
    v = check_bounds(a_minus={"a", "c"}, a_plus={"a", "b", "c"},
                     a_star={"a", "b", "c"})
    assert v.valid
    assert v.missed_true_members == ["b"]
    assert v.conservative_excess == []
    assert v.d_union == ["b"]


def test_checker_detects_a_corrupted_inner_bound():
    """A_minus claims a component that is in no minimum-cardinality support."""
    v = check_bounds(a_minus={"a", "d"}, a_plus={"a", "b", "c", "d"},
                     a_star={"a", "b", "c"})
    assert not v.valid
    assert v.false_established_members == ["d"]
    assert any("non-member" in s for s in v.violations)


def test_checker_detects_a_corrupted_outer_bound():
    """A_plus omits a true member -- i.e. the method falsely excluded it."""
    v = check_bounds(a_minus={"a"}, a_plus={"a", "b"}, a_star={"a", "b", "c"})
    assert not v.valid
    assert any("omits" in s for s in v.violations)


def test_checker_detects_a_non_nested_pair():
    v = check_bounds(a_minus={"a", "b"}, a_plus={"a"}, a_star={"a", "b"})
    assert not v.valid
    assert any("not contained" in s for s in v.violations)


def test_d_union_is_not_the_conservative_excess():
    """The two quantities must not be reported as synonyms."""
    v = check_bounds(a_minus={"a"}, a_plus={"a", "b", "d"},
                     a_star={"a", "b"})
    assert v.d_union == ["b", "d"]            # unresolved
    assert v.conservative_excess == ["d"]     # genuinely over-broad
    assert v.d_union != v.conservative_excess


# --------------------------------------------------------------------------
# corrupting a real record must be caught
# --------------------------------------------------------------------------
def test_a_deliberately_corrupted_result_record_is_rejected():
    """Take a genuine passing run, corrupt it, and prove detection."""
    led = _led()
    try:
        case = _case("f3_always_sometimes_never")
        pol = NumericalPolicy()
        ref = SubsetReference(case, pol, led, per_call_sec=10.0,
                              wall_sec=60.0, stage="test_corruption").run()
        res = Enumeration(case, pol, led, budget_sec=30.0, per_call_sec=10.0,
                          k_star=ref.k_star,
                          k_star_evidence=ref.k_star_evidence).run()
        good = check_bounds(res.a_minus, res.a_plus, ref.union)
        assert good.valid, good.violations

        # corrupt the record exactly as a faulty method would: claim 'd', which
        # the fixture proves participates in no minimum-cardinality support
        record = json.loads(json.dumps(res.to_json()))
        record["a_minus"] = sorted(set(record["a_minus"]) | {"d"})
        bad = check_bounds(record["a_minus"], record["a_plus"], ref.union)
        assert not bad.valid
        assert bad.false_established_members == ["d"]
    finally:
        led.close(note="test_a_deliberately_corrupted_result_record_is_rejected")


def test_a_false_exclusion_is_caught():
    led = _led()
    try:
        case = _case("f1_alternative_combinations")
        pol = NumericalPolicy()
        ref = SubsetReference(case, pol, led, per_call_sec=10.0, wall_sec=120.0,
                              stage="test_false_exclusion").run()
        assert ref.union is not None and "b3" in ref.union
        # a method that wrongly excluded b3 would report it outside A_plus
        bad = check_bounds(a_minus=set(), a_plus=set(ref.union) - {"b3"},
                           a_star=ref.union)
        assert not bad.valid
        assert any("omits" in s for s in bad.violations)
    finally:
        led.close(note="test_a_false_exclusion_is_caught")


# --------------------------------------------------------------------------
# interruption and edge states stay distinct
# --------------------------------------------------------------------------
def test_zero_query_run_returns_a_conservative_unresolved_answer():
    """A method stopped before its first query must claim nothing."""
    led = _led()
    try:
        case = _case("f1_alternative_combinations")
        pol = NumericalPolicy()
        res = Enumeration(case, pol, led, budget_sec=-1.0, per_call_sec=1.0,
                          k_star=4, k_star_evidence="supplied").run()
        assert res.a_minus == frozenset(), "no membership may be claimed"
        assert res.a_plus == frozenset(case.counted), "A_plus must stay broad"
        assert res.terminal_state == "budget"
        assert res.solver_calls == 0
        assert not res.union_closed and not res.family_closed
    finally:
        led.close(note="test_zero_query_run")


def test_an_interrupted_run_earns_no_exclusion_certificate():
    led = _led()
    try:
        case = _case("f1_alternative_combinations")
        pol = NumericalPolicy()
        res = DirectMembership(case, pol, led, budget_sec=-1.0,
                               per_call_sec=1.0, k_star=4,
                               k_star_evidence="supplied").run()
        # nothing was excluded, so A_plus is still all of J
        assert res.a_plus == frozenset(case.counted)
        assert res.terminal_state in ("budget", "unresolved")
        # and the decoy 'd', which IS excludable, was NOT excluded
        assert "d" in res.a_plus
    finally:
        led.close(note="test_an_interrupted_run_earns_no_exclusion")


def test_infeasible_is_distinct_from_empty_support():
    led = _led()
    try:
        pol = NumericalPolicy()
        empty = SubsetReference(_case("f5a_empty_support_is_valid"), pol, led,
                                per_call_sec=10.0, wall_sec=30.0,
                                stage="test_edge_empty").run()
        infeas = SubsetReference(_case("f5b_infeasible_task"), pol, led,
                                 per_call_sec=10.0, wall_sec=30.0,
                                 stage="test_edge_infeasible").run()
        assert empty.feasible_case and empty.k_star == 0 and empty.union == frozenset()
        assert not infeas.feasible_case and infeas.k_star is None
        assert infeas.union is None, "an infeasible case has no union, not an empty one"
        assert empty.union is not None
    finally:
        led.close(note="test_infeasible_is_distinct_from_empty_support")


def test_missing_is_distinct_from_zero():
    """A field that was never measured must not read as a measured zero."""
    led = _led()
    try:
        pol = NumericalPolicy()
        r = SubsetReference(_case("f5b_infeasible_task"), pol, led,
                            per_call_sec=10.0, wall_sec=30.0,
                            stage="test_missing_vs_zero").run().to_json()
        assert r["k_star"] is None            # missing
        assert r["union"] is None             # missing
        assert r["union_size"] is None        # NOT 0
        assert r["family_size"] == 0          # genuinely measured as zero
    finally:
        led.close(note="test_missing_is_distinct_from_zero")


# --------------------------------------------------------------------------
# integer / continuous activity mismatch
# --------------------------------------------------------------------------
def test_set_bits_are_reconciled_against_measured_activity():
    """Every accepted witness reports bits-without-activity explicitly."""
    led = _led()
    try:
        pol = NumericalPolicy()
        out = CardinalityMILP(_case("f4_internal_signed_net"), pol, led,
                              per_call_sec=10.0,
                              stage="test_bit_flux_reconciliation").solve()
        assert out["status"] == "optimal"
        assert out["objective"] == pytest.approx(3.0)
        # the fields exist and are reported whether or not they are empty
        assert "bits_without_activity" in out
        assert "active_without_bit" in out
        assert out["bits_without_activity"] == []
        assert out["active_without_bit"] == []
        assert sorted(out["bits"]) == ["r", "s", "u"]
        # the reversible reaction is counted ONCE and carries genuine net flux
        assert abs(out["witness"]["r"]) > pol.activity_eps
        assert out["witness"]["q"] == pytest.approx(0.0, abs=1e-7)
    finally:
        led.close(note="test_set_bits_are_reconciled_against_measured_activity")


def test_the_reference_reproduces_every_stated_analytic_truth():
    """The stated truth is only meaningful if it is re-derived independently."""
    led = _led()
    try:
        pol = NumericalPolicy()
        for name in ("f2_minimum_vs_inclusion_minimal",
                     "f3_always_sometimes_never",
                     "f4_internal_signed_net"):
            f = BY_NAME[name]
            r = SubsetReference(_case(name), pol, led, per_call_sec=10.0,
                                wall_sec=60.0, stage=f"test_truth:{name}").run()
            assert r.k_star == f.k_star, name
            assert set(r.family) == set(f.family), name
            assert r.union == f.union, name
    finally:
        led.close(note="test_the_reference_reproduces_every_stated_analytic_truth")


# --------------------------------------------------------------------------
# regression: a reduced pool must never be read as a support cardinality
# --------------------------------------------------------------------------
def test_reduced_pool_is_detected_from_the_free_text_summary():
    """backbone.hybrid_* report the reduction only inside a prose string.

    Reading ``|pool| - z*`` without parsing it gave k* = 10 on iJN1462 where the
    exact reference proves k* = 3.
    """
    from census_engine_adapter import _reduced_pool_from_summary
    s = ("EnumerationPreprocessing: 12 reactions → 5 need MILP (58.3% "
         "reduction) | FVA-pre: 0 always_active, 5 always_inactive | "
         "Topology: 5 blocked, 2 subsets")
    assert _reduced_pool_from_summary(s) == 5
    assert _reduced_pool_from_summary(
        "EnumerationPreprocessing: 3 reactions → 3 need MILP (0.0% reduction)"
    ) == 3
    assert _reduced_pool_from_summary(None) is None
    assert _reduced_pool_from_summary("no numbers here") is None


def test_k_star_is_withheld_when_the_pool_was_reduced():
    from dataclasses import dataclass, field as _f
    from census_engine_adapter import _from_backbone

    @dataclass
    class _Fake:
        positive_backbone: set
        negative_backbone: set
        flexible: set
        unknown: set
        z_star: float
        strategy: str = "x"
        n_milp_solves: int = 0
        wall_time_sec: float = 0.0
        proven_complete: bool = True
        extras: dict = _f(default_factory=dict)

    counted = [f"r{i}" for i in range(12)]
    reduced = _Fake({"r0"}, set(), set(), set(), 2.0, extras={
        "preprocessing": "EnumerationPreprocessing: 12 reactions → 5 need "
                         "MILP (58.3% reduction)"})
    out = _from_backbone(reduced, counted, "m", "c", 12)
    assert out.k_star is None
    assert "INTERNALLY REDUCED pool" in out.k_star_evidence

    full = _Fake({"r0"}, set(), set(), set(), 9.0, extras={
        "preprocessing": "EnumerationPreprocessing: 12 reactions → 12 need "
                         "MILP (0.0% reduction)"})
    assert _from_backbone(full, counted, "m", "c", 12).k_star == 3

    sentinel = _Fake({"r0"}, set(), set(), set(), -1.0, extras={})
    s = _from_backbone(sentinel, counted, "m", "c", 12)
    assert s.k_star is None and "SENTINEL" in s.k_star_evidence


def test_solve_trace_does_not_recount_a_previous_run(tmp_path):
    """Trace files are pid-tagged and appended to; a re-run must start clean."""
    from census_engine_adapter import SolveTrace
    import json as _json, os as _os
    t1 = SolveTrace(tmp_path, "arm")
    (t1.dir / "milp_trace_111.jsonl").write_text(
        _json.dumps({"status": "optimal", "wall_sec": 1.0, "is_mip": True}) + "\n")
    assert t1.read()["n_solves"] == 1
    t2 = SolveTrace(tmp_path, "arm")          # a second run of the same arm
    assert t2.read()["n_solves"] == 0, "stale trace records must not be counted"
