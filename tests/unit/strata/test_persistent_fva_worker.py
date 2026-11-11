"""Regression tests for the persistent-model FVA path.

These use the small `e_coli_core` model so that correctness is checked cheaply.
Solver-backed: each test performs real optimisations, and the counts are
reported separately from offline tests.

What they defend, in order of how badly each would hurt if it broke:

* the persistent path returns the SAME endpoints as the per-endpoint path;
* reusing one native model does not let one endpoint inherit a modified problem
  from its predecessor -- bounds, rows and the caller's objective survive;
* the chunk worker is actually reached, and builds one model per chunk rather
  than one per endpoint;
* a failure inside a chunk does not lose the other reactions in it.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))

pytest.importorskip("gurobipy")

CORE = ROOT / "models/e_coli/e_coli_core/model.json"
TOL = 1e-6


@pytest.fixture(scope="module")
def model():
    from stoika.core.thermo_model import ThermoModel
    from stoika.io import load_model_auto_detect
    return ThermoModel(load_model_auto_detect(str(CORE)))


def fva(model, targets, *, persistent, workers=1):
    from stoika.analysis.variability_analysis import (
        flux_variability_analysis)
    return flux_variability_analysis(
        model, reaction_list=targets, fraction_of_optimum=0.0,
        processes=workers, use_fva_preprocessing=False,
        lp_relaxation_only=True, use_persistent_worker=persistent)


@pytest.fixture(scope="module")
def targets(model):
    ids = [r.id for r in model.reactions
           if len(getattr(r, "metabolites", {}) or {}) > 1]
    return sorted(ids)[:6]


def close(a, b):
    return abs(a - b) <= TOL + TOL * max(1.0, abs(a), abs(b))


def test_persistent_matches_per_endpoint(model, targets):
    a = fva(model, targets, persistent=False)
    b = fva(model, targets, persistent=True)
    for rid in targets:
        for col in ("minimum", "maximum"):
            assert close(float(a.loc[rid, col]), float(b.loc[rid, col])), (
                f"{rid} {col}: {a.loc[rid, col]} vs {b.loc[rid, col]}")


def test_serial_and_parallel_agree(model, targets):
    a = fva(model, targets, persistent=True, workers=1)
    b = fva(model, targets, persistent=True, workers=2)
    for rid in targets:
        for col in ("minimum", "maximum"):
            assert close(float(a.loc[rid, col]), float(b.loc[rid, col]))


def test_alternating_targets_and_senses_are_independent(model, targets):
    """Reversing the order must not change any endpoint.

    A warm basis is a legitimate speedup; an endpoint that depends on which
    endpoint preceded it is a correctness bug.
    """
    a = fva(model, targets, persistent=True)
    b = fva(model, list(reversed(targets)), persistent=True)
    for rid in targets:
        for col in ("minimum", "maximum"):
            assert close(float(a.loc[rid, col]), float(b.loc[rid, col]))


def test_repeated_calls_on_the_same_model_are_stable(model, targets):
    a = fva(model, targets, persistent=True)
    b = fva(model, targets, persistent=True)
    for rid in targets:
        for col in ("minimum", "maximum"):
            assert close(float(a.loc[rid, col]), float(b.loc[rid, col]))


def test_caller_bounds_and_objective_survive(model, targets):
    before_bounds = {r.id: (r.lower_bound, r.upper_bound)
                     for r in model.reactions}
    before_obj = dict(model.objective or {})
    fva(model, targets, persistent=True)
    after = {r.id: (r.lower_bound, r.upper_bound) for r in model.reactions}
    assert after == before_bounds, "FVA must not leave bounds modified"
    assert dict(model.objective or {}) == before_obj, \
        "FVA must restore the caller's objective"


def test_chunk_worker_builds_one_model_per_chunk_not_per_endpoint(monkeypatch):
    """The saving depends on model construction being amortised."""
    import gurobipy as gp
    from stoika.solvers import gurobi_fva_worker as W

    reads = {"n": 0}
    real_read = gp.read

    def counting_read(*a, **kw):
        reads["n"] += 1
        return real_read(*a, **kw)

    monkeypatch.setattr(W.gp, "read", counting_read)
    import json
    import tempfile

    from stoika.core.thermo_model import ThermoModel
    from stoika.io import load_model_auto_detect
    from stoika.optim.problem_builder import ProblemBuilder
    from stoika.solvers import GurobiInterface
    from stoika.solvers.config import DEFAULT_MILP_CONFIG

    m = ThermoModel(load_model_auto_detect(str(CORE)))
    ap = ProblemBuilder().build_fba_problem(m)
    s = GurobiInterface(model_name="chunk_test")
    s.build_problem_from_abstract(ap, config=DEFAULT_MILP_CONFIG)
    with tempfile.NamedTemporaryFile(suffix=".lp", delete=False) as fh:
        path = fh.name
    s.write_to_file(path)

    ids = sorted(r.id for r in m.reactions)[:5]
    rows = W._gurobi_persistent_chunk_worker(ids, path, {"OutputFlag": 0})
    assert len(rows) == 5
    assert reads["n"] == 1, (
        f"a chunk of 5 reactions read the model {reads['n']} times; the whole "
        f"point is one model per chunk")
    for rid, bounds, ev in rows:
        assert rid in ids
        assert len(bounds) == 2
        assert "min" in ev and "max" in ev, "per-endpoint evidence is required"
        for sense in ("min", "max"):
            assert "status" in ev[sense] and "iterations" in ev[sense]
        assert "effective_params" in ev, \
            "the worker must read its policy back off the live model"


def test_a_missing_variable_does_not_lose_the_rest_of_the_chunk():
    import tempfile

    from stoika.core.thermo_model import ThermoModel
    from stoika.io import load_model_auto_detect
    from stoika.optim.problem_builder import ProblemBuilder
    from stoika.solvers import GurobiInterface, gurobi_fva_worker as W
    from stoika.solvers.config import DEFAULT_MILP_CONFIG

    m = ThermoModel(load_model_auto_detect(str(CORE)))
    ap = ProblemBuilder().build_fba_problem(m)
    s = GurobiInterface(model_name="chunk_missing")
    s.build_problem_from_abstract(ap, config=DEFAULT_MILP_CONFIG)
    with tempfile.NamedTemporaryFile(suffix=".lp", delete=False) as fh:
        path = fh.name
    s.write_to_file(path)

    good = sorted(r.id for r in m.reactions)[:2]
    rows = W._gurobi_persistent_chunk_worker(
        [good[0], "NO_SUCH_REACTION", good[1]], path, {"OutputFlag": 0})
    by_id = {r[0]: r for r in rows}
    assert len(rows) == 3
    assert by_id["NO_SUCH_REACTION"][2].get("error") == "variable_not_found"
    for rid in good:
        assert by_id[rid][1][0] is not None or by_id[rid][1][1] is not None
