"""A pruned or stopped solve must never become an exclusion certificate.

These cover the repair in ``persistent_scan_worker`` directly: the status
predicate, the certificate rule, the clean re-solve, the legacy escape hatch and
the sense-correct "no cutoff" constant.  They need no metabolic model and no
worker pool -- the re-solve path is exercised against a tiny stub solver whose
behaviour is fully controlled.
"""
from __future__ import annotations

import json
import os

import pytest

from stoika.analysis.persistent_scan_worker import (
    NO_CUTOFF_MAXIMISE,
    PRUNED_OR_STOPPED_STATUSES,
    SCAN_STATE_DUMP_ENV,
    TRUST_PRUNED_STATUS_ENV,
    absence_status_certifies,
    dump_infeasibility_certificate,
    dump_probe_state,
    negative_is_proven,
    negative_verdict,
    state_dump_dir,
)

SUCCESS = ("optimal", "feasible", "suboptimal", "time_limit_feasible",
           "objective_limit")


# ---------------------------------------------------------------------------
# the status predicate
# ---------------------------------------------------------------------------
def test_only_accepted_infeasibility_certifies_absence():
    assert absence_status_certifies("infeasible") is True
    for st in ("cutoff", "infeasible_or_unbounded", "time_limit", "interrupted",
               "node_limit", "solution_limit", "numeric_error", "error",
               "objective_limit", "optimal", "suboptimal", ""):
        assert absence_status_certifies(st) is False, st


def test_cutoff_and_ambiguity_are_listed_as_pruned_or_stopped():
    for st in ("cutoff", "infeasible_or_unbounded", "time_limit", "interrupted"):
        assert st in PRUNED_OR_STOPPED_STATUSES
    assert "infeasible" not in PRUNED_OR_STOPPED_STATUSES
    assert "optimal" not in PRUNED_OR_STOPPED_STATUSES


def test_the_no_cutoff_constant_is_sense_correct_for_maximisation():
    """-1 is a literal objective bound, not a disable sentinel."""
    assert NO_CUTOFF_MAXIMISE == -1e100
    assert NO_CUTOFF_MAXIMISE != -1


# ---------------------------------------------------------------------------
# the certificate rule
# ---------------------------------------------------------------------------
def test_a_valid_bound_below_the_threshold_is_a_certificate():
    ok, ev = negative_is_proven("cutoff", None, best_bound=4.0, T=5.0, tol=1e-6)
    assert ok and "valid_bound" in ev


def test_a_proved_optimum_below_the_threshold_is_a_certificate():
    ok, ev = negative_is_proven("optimal", 4.0, None, T=5.0, tol=1e-6)
    assert ok and "proved_optimal" in ev


def test_a_bare_cutoff_is_not_a_certificate():
    ok, ev = negative_is_proven("cutoff", None, None, T=5.0, tol=1e-6)
    assert not ok and "no certificate" in ev


def test_an_incumbent_at_the_tolerance_edge_is_not_negative():
    """The acceptance boundary is T - tol; a witness there must not be excluded."""
    ok, _ = negative_is_proven("optimal", 5.0 - 1e-9, None, T=5.0, tol=1e-6)
    assert not ok


# ---------------------------------------------------------------------------
# the clean re-solve
# ---------------------------------------------------------------------------
class _Sol:
    def __init__(self, status, obj=None):
        self.status = status
        self.objective_value = obj


class _StubSolver:
    """Records parameters and returns a scripted sequence of solutions."""

    def __init__(self, *scripted, bound=None, raise_on_solve=False):
        self._scripted = list(scripted)
        self.params: dict = {}
        self.n_optimize = 0
        self._bound = bound
        self._raise = raise_on_solve

    def set_parameter(self, name, value):
        self.params[name] = value

    def optimize(self):
        self.n_optimize += 1
        if self._raise:
            raise RuntimeError("solver exploded")
        return self._scripted.pop(0) if self._scripted else _Sol("error")


def _bound_of(stub, sol):
    return stub._bound


def _verdict(stub, status, inc, bb, T=5.0, tol=1e-6, tl=30.0):
    return negative_verdict(stub, status=status, incumbent=inc, best_bound=bb,
                            T=T, tol=tol, time_limit=tl, get_bound=_bound_of,
                            rid="R1", success_statuses=SUCCESS)


def test_a_cutoff_whose_clean_resolve_finds_a_witness_is_not_an_absence():
    """The measured defect: the pruned probe hid a qualifying solution."""
    stub = _StubSolver(_Sol("optimal", 5.0))
    assert _verdict(stub, "cutoff", None, None) == "positive"
    assert stub.n_optimize == 1, "exactly one clean re-solve"
    assert stub.params["Cutoff"] == NO_CUTOFF_MAXIMISE


def test_a_cutoff_whose_clean_resolve_proves_the_optimum_below_T_is_an_absence():
    stub = _StubSolver(_Sol("optimal", 3.0))
    assert _verdict(stub, "cutoff", None, None) == "negative"


def test_a_cutoff_whose_clean_resolve_is_infeasible_is_an_absence():
    stub = _StubSolver(_Sol("infeasible"))
    assert _verdict(stub, "cutoff", None, None) == "negative"


def test_a_cutoff_whose_clean_resolve_times_out_stays_unresolved():
    """An interrupted confirmation never earns an exclusion certificate."""
    stub = _StubSolver(_Sol("time_limit"))
    assert _verdict(stub, "cutoff", None, None) == "undefined"


def test_a_cutoff_whose_clean_resolve_is_ambiguous_stays_unresolved():
    stub = _StubSolver(_Sol("infeasible_or_unbounded"))
    assert _verdict(stub, "cutoff", None, None) == "undefined"


def test_a_raising_resolve_stays_unresolved_and_does_not_crash():
    stub = _StubSolver(raise_on_solve=True)
    assert _verdict(stub, "cutoff", None, None) == "undefined"


def test_a_certificate_short_circuits_the_resolve():
    """A real bound needs no extra solve; the budget is not spent."""
    stub = _StubSolver(_Sol("optimal", 9.0))
    assert _verdict(stub, "cutoff", None, bb=1.0) == "negative"
    assert stub.n_optimize == 0


def test_an_accepted_infeasibility_needs_no_resolve():
    stub = _StubSolver(_Sol("optimal", 9.0))
    assert _verdict(stub, "infeasible", None, None) == "negative"
    assert stub.n_optimize == 0


def test_the_resolve_is_attempted_at_most_once():
    """No repeated re-solving until a preferred answer appears."""
    stub = _StubSolver(_Sol("cutoff"), _Sol("optimal", 5.0))
    assert _verdict(stub, "cutoff", None, None) == "undefined"
    assert stub.n_optimize == 1


def test_the_resolve_respects_the_supplied_time_budget():
    stub = _StubSolver(_Sol("optimal", 5.0))
    _verdict(stub, "cutoff", None, None, tl=7.5)
    assert stub.params["TimeLimit"] == 7.5


# ---------------------------------------------------------------------------
# the legacy escape hatch, so the defect stays reproducible
# ---------------------------------------------------------------------------
def test_the_legacy_flag_restores_the_defect_for_diagnosis(monkeypatch):
    monkeypatch.setenv(TRUST_PRUNED_STATUS_ENV, "1")
    assert absence_status_certifies("cutoff") is True
    stub = _StubSolver(_Sol("optimal", 5.0))
    assert _verdict(stub, "cutoff", None, None) == "negative"
    assert stub.n_optimize == 0, "the legacy path does not re-solve"


def test_the_legacy_flag_is_off_by_default():
    assert os.environ.get(TRUST_PRUNED_STATUS_ENV) in (None, "", "0")
    assert absence_status_certifies("cutoff") is False


# ---------------------------------------------------------------------------
# both senses of the query threshold
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("T,inc,expect", [
    (5.0, 5.0, "positive"),      # exactly at the threshold
    (5.0, 5.000001, "positive"),
    (5.0, 4.9999999, "positive"),  # inside the tolerance band
    (5.0, 4.0, "negative"),
    (0.0, 0.0, "positive"),      # a zero threshold
])
def test_threshold_boundary_is_honoured_by_the_resolve(T, inc, expect):
    stub = _StubSolver(_Sol("optimal", inc))
    assert _verdict(stub, "cutoff", None, None, T=T) == expect


def test_a_zero_objective_feasibility_query_is_decided_by_feasibility():
    """T = 0 with a feasible point: membership, not absence."""
    stub = _StubSolver(_Sol("optimal", 0.0))
    assert _verdict(stub, "cutoff", None, None, T=0.0) == "positive"
    stub2 = _StubSolver(_Sol("infeasible"))
    assert _verdict(stub2, "cutoff", None, None, T=0.0) == "negative"


# ---------------------------------------------------------------------------
# the opt-in probe-state dump
# ---------------------------------------------------------------------------
def test_the_state_dump_is_off_and_silent_by_default(tmp_path, monkeypatch):
    """A diagnostic that is not asked for must write nothing and change nothing."""
    monkeypatch.delenv(SCAN_STATE_DUMP_ENV, raising=False)
    assert state_dump_dir() is None

    stub = _StubSolver(_Sol("infeasible"))
    dump_probe_state(stub, label="scan", pid=1, rid="R1", phase="x")
    dump_infeasibility_certificate(stub, label="scan", pid=1, rid="R1", phase="x")
    assert list(tmp_path.iterdir()) == []
    assert stub.n_optimize == 0
    assert _verdict(stub, "cutoff", None, None) == "negative"


def test_the_state_dump_records_a_line_and_never_raises(tmp_path, monkeypatch):
    """Enabled, it records; a stub with no Gurobi model must not break it."""
    monkeypatch.setenv(SCAN_STATE_DUMP_ENV, str(tmp_path / "dump"))
    assert state_dump_dir() == tmp_path / "dump"

    stub = _StubSolver(_Sol("infeasible"))
    verdict = _verdict(stub, "cutoff", None, None)
    assert verdict == "negative", "the diagnostic must not change the verdict"

    lines = (tmp_path / "dump" / "probe_state_0.jsonl").read_text().splitlines()
    assert len(lines) == 2, "one line before the re-solve, one after"
    before, after = (json.loads(x) for x in lines)
    assert before["phase"] == "clean_resolve_before"
    assert before["rid"] == "R1"
    assert "model_read_error" in before, "a stub has no Gurobi model; recorded"
    assert before["parameters"]["Cutoff"] is None, "unreadable is None, not a guess"
    assert after["phase"] == "clean_resolve_after"
    assert after["status"] == "infeasible"


def test_the_iis_hook_tolerates_a_solver_that_cannot_produce_one(tmp_path,
                                                                monkeypatch):
    monkeypatch.setenv(SCAN_STATE_DUMP_ENV, str(tmp_path / "dump"))
    stub = _StubSolver()
    dump_infeasibility_certificate(stub, label="scan", pid=7, rid="R1",
                                   phase="clean_resolve")
    assert not (tmp_path / "dump" / "iis_7.jsonl").exists()
    assert stub.n_optimize == 0
