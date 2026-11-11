"""The profile guard must catch a mismatched worker before its timing counts.

These build a tiny native model and read parameters back off it. No
optimisation is performed, so they consume no campaign solve budget.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts" / "strata" / "benchmark"))

gp = pytest.importorskip("gurobipy")
import perf_bench as B  # noqa: E402


@pytest.fixture()
def model():
    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)
    env.start()
    m = gp.Model("guard", env=env)
    x = m.addVar(lb=0.0, ub=10.0, name="x")
    m.addConstr(x <= 4.0, name="c0")
    m.setObjective(x, gp.GRB.MAXIMIZE)
    m.update()
    yield m
    m.dispose(); env.dispose()


def test_every_frozen_profile_is_valid_for_the_installed_version(model):
    """A profile naming an unavailable parameter must be declared unavailable."""
    for name in B.PROFILES:
        settings = B.profile_settings(name, seed=0, time_limit_s=30.0)
        unsupported = B.apply_profile(model, settings)
        assert unsupported == [], (
            f"profile {name} cannot be applied on this Gurobi build: "
            f"{unsupported}; it must be declared unavailable, not substituted")
        B.verify(model, settings, where=name)


def test_a_tampered_tolerance_is_detected(model):
    settings = B.profile_settings("N_BASE", seed=0, time_limit_s=30.0)
    B.apply_profile(model, settings)
    B.verify(model, settings, where="clean")
    model.setParam("FeasibilityTol", 1e-4)      # a worker drifts
    model.update()
    with pytest.raises(B.ProfileMismatch, match="FeasibilityTol"):
        B.verify(model, settings, where="tampered")


def test_a_tampered_thread_count_is_detected(model):
    settings = B.profile_settings("N_BASE", seed=0, time_limit_s=30.0)
    B.apply_profile(model, settings)
    model.setParam("Threads", 8)
    model.update()
    with pytest.raises(B.ProfileMismatch, match="Threads"):
        B.verify(model, settings, where="tampered")


def test_a_tampered_search_control_is_detected(model):
    """The pilot's confound was Method and Presolve, so those must be caught."""
    settings = B.profile_settings("N_BASE", seed=0, time_limit_s=30.0)
    B.apply_profile(model, settings)
    for param, bad in (("Method", 0), ("Presolve", 0), ("MIPFocus", 1),
                       ("Seed", 7)):
        model.setParam(param, bad)
        model.update()
        with pytest.raises(B.ProfileMismatch, match=param):
            B.verify(model, settings, where=param)
        model.setParam(param, settings[param])
        model.update()


def test_snapshot_reports_current_against_the_pinned_default(model):
    """getParamInfo index 3 is the MINIMUM; reading it as the default is the
    error that made Gurobi look like it defaults FeasibilityTol to 1e-9."""
    info = model.getParamInfo("FeasibilityTol")
    assert len(info) == 6
    assert info[3] < info[-1], "index 3 must be the minimum, index -1 the default"
    B.apply_profile(model, B.profile_settings("N_BASE", 0, 30.0))
    snap = B.snapshot(model)
    assert snap["current"]["FeasibilityTol"] == pytest.approx(1e-6)
    assert snap["profile_digest"]
    # N_BASE asks for Threads=1, which differs from Gurobi's default of 0
    assert "Threads" in snap["nondefault_vs_pinned_default"]


def test_profiles_differ_only_where_declared():
    base = B.PROFILES["N_BASE"]
    tight = {k: v for k, v in B.PROFILES["N_TIGHT"].items() if base[k] != v}
    assert set(tight) == {"FeasibilityTol", "OptimalityTol", "IntFeasTol",
                          "MIPGap", "MIPGapAbs"}
    search = {k: v for k, v in B.PROFILES["N_SEARCH"].items() if base[k] != v}
    assert set(search) == {"MIPFocus"}, (
        "N_SEARCH must change search focus only, not the accuracy requirement")


def test_audit_allowances_are_frozen_per_profile():
    assert B.AUDIT["N_TIGHT"]["row_abs"] < B.AUDIT["N_BASE"]["row_abs"]
    assert B.AUDIT["N_SEARCH"] == B.AUDIT["N_BASE"]
    for prof in B.PROFILES:
        assert set(B.AUDIT[prof]) == {"row_abs", "row_scale", "int_abs",
                                      "atol", "rtol"}
