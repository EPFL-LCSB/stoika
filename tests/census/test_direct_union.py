"""Regression checks for union certificates and witness validity; no solves."""
import sys
from pathlib import Path
from types import SimpleNamespace
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "census"))
from census_engine_adapter import _from_certified
from census_fixtures import F2, F5_EMPTY, matched_family
from census_reference import Case, NumericalPolicy
from census_union import audit_witness
from stoika.analysis.parsimony.reaction_activity.coverage_proof import zero_unseen_coverage_proven


def test_two_witnesses_cover_union_but_do_not_exhaust_three_member_family():
    # The unlisted support {a,c} is compatible with this returned evidence.
    res = SimpleNamespace(superset={"a", "b", "c"}, certified_absent=set(), undefined=set(),
                          entries=[{"active": {"a", "b"}}, {"active": {"b", "c"}}],
                          z_star=1, proven_complete=True, p_floor=0., n_solutions=2,
                          p_floor_certified=True, converged_by="max_coverage_zero")
    out = _from_certified(res, ["a", "b", "c"], "superset.max_coverage", "counterexample", 3)
    assert out.union_closed and not out.family_closed
    assert not out.native_stats["enumerates_the_family"]


def test_empty_support_is_kept_as_a_witness():
    res = SimpleNamespace(superset=set(), certified_absent={"a"}, undefined=set(),
                          entries=[{"active": set()}], z_star=1, proven_complete=True,
                          p_floor=0., n_solutions=1, p_floor_certified=True, converged_by="done")
    out = _from_certified(res, ["a"], "superset.expansion", "empty", 1)
    assert out.supports == [frozenset()]
    assert out.union_closed and not out.family_closed


@pytest.mark.parametrize("status", ["time_limit_feasible", "optimal", "suboptimal", "numeric", "cutoff"])
def test_zero_gain_without_a_global_bound_never_certifies(status):
    assert not zero_unseen_coverage_proven(status=status, best_bound=None, n_unseen=4, sense="min_inactive")


@pytest.mark.parametrize("bound", [0., 0.4, 0.999])
def test_a_global_integer_bound_can_certify_without_an_optimal_incumbent(bound):
    assert zero_unseen_coverage_proven(status="time_limit", best_bound=bound, n_unseen=4, sense="max_active")
    assert zero_unseen_coverage_proven(status="time_limit_feasible", best_bound=4-bound, n_unseen=4, sense="min_inactive")


@pytest.mark.parametrize("status,bound", [("optimal", 1.), ("optimal", 1.-1e-8),
    ("optimal", float("inf")), ("optimal", float("nan")), ("optimal", -2.),
    ("suboptimal", 0.), ("numeric", 0.), ("cutoff", 0.)])
def test_ambiguous_or_inconsistent_coverage_bound_stays_open(status, bound):
    assert not zero_unseen_coverage_proven(status=status, best_bound=bound, n_unseen=4, sense="max_active")


def case(fx):
    return Case(fx.name, fx.reactions, fx.counted, fx.requirement)


def test_near_minimum_does_not_accept_a_zero_flux_active_bit():
    p = NumericalPolicy(activity_eps=1e-5)
    a = audit_witness(case(F2), p, {"a": 1., "b": 0., "c": 0., "DEMAND": 1.},
                      {"a": 1., "b": 1., "c": 0.}, k_star=1, slack=1)
    assert not a["valid"] and "active bit without activity-floor flux" in a["failures"]


def test_full_witness_audit_checks_background_balance_and_task():
    p = NumericalPolicy(activity_eps=1e-5)
    good = {"a": 0., "b": 1., "c": 1., "DEMAND": 1.}
    activity = {"a": 0., "b": 1., "c": 1.}
    assert audit_witness(case(F2), p, good, activity, k_star=1, slack=1)["valid"]
    assert not audit_witness(case(F2), p, {**good, "DEMAND": 0.}, activity, k_star=1, slack=1)["valid"]
    assert not audit_witness(case(F2), p, {"a": 0.}, activity)["valid"]


def test_valid_empty_support_and_nonmaterialized_truth():
    w = audit_witness(case(F5_EMPTY), NumericalPolicy(activity_eps=1e-5),
                      {"BG": 1., "DEMAND": 1., "a": 0., "b": 0.}, {"a": 0., "b": 0.}, k_star=0)
    assert w["valid"] and w["support"] == []
    fx = matched_family(16, coupled=False, materialize_family=False)
    assert fx.family is None and len(fx.union) == 32 and fx.k_star == 16


def test_near_minimum_reference_reinstates_the_feasible_recycle():
    from run_union_qualification import controls
    cases = list(controls("controls", {"matched_widths": []}))
    fx, truths, k, _ = next(row for row in cases if row[0].case_id == "f4_internal_signed_net")
    assert "q" not in truths[0]["union"] and "q" in truths[1]["union"]
    audit = audit_witness(fx, NumericalPolicy(activity_eps=1e-5),
                         {"u": 1., "r": 2., "q": 1., "s": 1., "DEMAND": 1.},
                         {"u": 1., "r": 1., "q": 1., "s": 1.}, k_star=k, slack=1)
    assert audit["valid"]


def test_an_unreported_counted_reaction_remains_unresolved():
    res = SimpleNamespace(superset={"a"}, certified_absent=set(), undefined=set(),
                          entries=[{"active": {"a"}}], z_star=1, proven_complete=True,
                          p_floor=0., n_solutions=1, p_floor_certified=True, converged_by="done")
    out = _from_certified(res, ["a", "unreported"], "superset.max_coverage", "missing", 2)
    assert out.a_plus == frozenset({"a", "unreported"})
    assert out.unresolved == frozenset({"unreported"}) and not out.union_closed


def test_conflicting_membership_and_absence_evidence_is_rejected():
    res = SimpleNamespace(superset={"a"}, certified_absent={"a"}, undefined=set())
    with pytest.raises(ValueError, match="overlapping evidence"):
        _from_certified(res, ["a"], "superset.max_coverage", "conflict", 1)
