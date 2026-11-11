"""The plain-FBA route must not do thermodynamic work, and must stay exact.

Solver-backed: uses the small `e_coli_core` model so the checks are cheap.

The defect these defend against is subtle and was live: the entry point called
`prepare_thermo_data()` before deciding which problem to build, so requesting
FBA paid for a thermodynamic preparation whose result was then discarded. A
test that only asserted "zero binaries" would not have caught it, because the
emitted problem was already correct -- it was the work leading to it that was
wasted.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
pytest.importorskip("gurobipy")

CORE = ROOT / "models/e_coli/e_coli_core/model.json"


@pytest.fixture()
def model():
    from stoika.core.thermo_model import ThermoModel
    from stoika.io import load_model_auto_detect
    return ThermoModel(load_model_auto_detect(str(CORE)))


@pytest.fixture()
def targets(model):
    return sorted(r.id for r in model.reactions
                  if len(getattr(r, "metabolites", {}) or {}) > 1)[:5]


def fva(model, targets, **kw):
    from stoika.analysis.variability_analysis import (
        flux_variability_analysis)
    kw.setdefault("fraction_of_optimum", 0.0)
    kw.setdefault("processes", 1)
    kw.setdefault("use_fva_preprocessing", False)
    return flux_variability_analysis(model, reaction_list=targets, **kw)


def test_fba_route_never_prepares_thermo_data(model, targets, monkeypatch):
    from stoika.core.thermo_model import ThermoModel
    calls = []
    real = ThermoModel.prepare_thermo_data
    monkeypatch.setattr(ThermoModel, "prepare_thermo_data",
                        lambda self, *a, **k: (calls.append(1),
                                               real(self, *a, **k))[1])
    fva(model, targets, lp_relaxation_only=True)
    assert calls == [], (
        "the plain-FBA route ran thermodynamic preparation; build_fba_problem "
        "does not consume it")


def test_the_tfba_route_still_prepares(model, targets, monkeypatch):
    """The fix must not disable preparation where it IS needed."""
    from stoika.core.thermo_model import ThermoModel
    calls = []
    real = ThermoModel.prepare_thermo_data
    monkeypatch.setattr(ThermoModel, "prepare_thermo_data",
                        lambda self, *a, **k: (calls.append(1),
                                               real(self, *a, **k))[1])
    fva(model, targets, lp_relaxation_only=False)
    assert calls, "the thermodynamic route must still prepare its data"


def test_emitted_fba_problem_is_the_same_with_or_without_preparation(model):
    """If preparation changed the FBA problem, removing it would be a bug."""
    from stoika.optim.problem_builder import ProblemBuilder

    def shape(m):
        ap = ProblemBuilder().build_fba_problem(m)
        return (len(ap.variables), len(ap.constraints),
                sorted({v.type for v in ap.variables}),
                sorted({c.name for c in ap.constraints}))

    before = shape(model)
    model.prepare_thermo_data(
        assume_input_dgf_units=getattr(model, "thermo_db_units", "kj/mol"))
    assert shape(model) == before


def test_fba_problem_emits_only_mass_balance_and_net_definitions(model):
    """Zero binaries is not sufficient; the continuous rows are enumerated."""
    import re
    from stoika.optim.problem_builder import ProblemBuilder
    ap = ProblemBuilder().build_fba_problem(model)
    assert {v.type for v in ap.variables} == {"continuous"}
    fams = {re.match(r"^([A-Za-z]+)_", c.name).group(1)
            if re.match(r"^([A-Za-z]+)_", c.name) else "(bare)"
            for c in ap.constraints}
    assert fams == {"stoich", "NET"}, f"unexpected row families: {fams}"
    n_rxn = len(model.reactions)
    n_met = len(model.metabolites)
    assert len(ap.variables) == 3 * n_rxn
    assert len(ap.constraints) == n_met + n_rxn
    for name in ("GIBBS", "TD_FEAS", "LC_", "DG_", "FU_", "BU_", "NU_"):
        assert not any(c.name.startswith(name) for c in ap.constraints)
        assert not any(v.name.startswith(name) for v in ap.variables)


def test_fba_endpoints_are_unchanged_by_the_routing_fix(model, targets):
    """The fix is a performance change; the numbers must not move."""
    a = fva(model, targets, lp_relaxation_only=True)
    model.prepare_thermo_data(
        assume_input_dgf_units=getattr(model, "thermo_db_units", "kj/mol"))
    b = fva(model, targets, lp_relaxation_only=True)
    for rid in targets:
        for col in ("minimum", "maximum"):
            x, y = float(a.loc[rid, col]), float(b.loc[rid, col])
            assert abs(x - y) <= 1e-6 + 1e-6 * max(1.0, abs(x), abs(y))


def test_requested_order_is_preserved_in_the_result(model, targets):
    df = fva(model, targets, lp_relaxation_only=True)
    assert list(df.index) == list(targets)


def test_caller_bounds_survive_the_fba_route(model, targets):
    before = {r.id: (r.lower_bound, r.upper_bound) for r in model.reactions}
    fva(model, targets, lp_relaxation_only=True)
    after = {r.id: (r.lower_bound, r.upper_bound) for r in model.reactions}
    assert after == before
