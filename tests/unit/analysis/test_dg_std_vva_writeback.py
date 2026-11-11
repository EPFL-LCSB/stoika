"""
Reject DGSTD writeback without changing source uncertainty or native math.

These tests build real abstract thermodynamic problems but never a solver.
The selected intervals would previously overwrite source means and store an
interval halfwidth as sigma, changing the problem after a rebuild.
"""

from copy import deepcopy
from dataclasses import asdict

import numpy as np
import pandas as pd
import pytest

from stoika.analysis.variability_analysis.application import (
    apply_submodel_vva_results,
    apply_variability_results,
)
from stoika.analysis.variability_analysis.core import VariableMapper
from stoika.core import (
    BaseMetabolicModel,
    StoikaMetabolite,
    StoikaReaction,
    ThermoModel,
)
from stoika.optim.problem import AbstractOptimizationProblem
from stoika.optim.problem_builder import ProblemBuilder
from stoika.thermo.cc_basis import ReactionUncertaintyBasis
from stoika.thermo.data import ReactionThermoData


def _model(units: str = "kJ/mol") -> ThermoModel:
    model = ThermoModel(id_or_model="dgstd_writeback")
    a = StoikaMetabolite("A_c", compartment="c")
    b = StoikaMetabolite("B_c", compartment="c")
    model.add_metabolites([a, b])
    for rid in ("independent", "shared"):
        reaction = StoikaReaction(rid, lower_bound=-10.0, upper_bound=10.0)
        reaction.add_metabolites({a: -1.0, b: 1.0})
        model.add_reactions([reaction])
        reaction.thermo = {
            "dG_prime_o_r": 10.0,
            "dG_prime_o_r_unc": 2.0,
            "units": units,
            "is_thermo_calculated": True,
            "source_note": "preserve source estimates",
        }
        model._reaction_thermo[rid] = ReactionThermoData(
            id=rid,
            dg_prime_o_r=10.0,
            dg_prime_o_r_uncertainty=2.0,
            is_calculated=True,
            custom_data={"units": units},
        )
    model._thermo_data_loaded = True
    model._thermo_problem_dirty = False
    model._solver_problem_dirty = False
    return model


def _source_state(model: ThermoModel) -> dict:
    return deepcopy({
        "reactions": {reaction.id: reaction.thermo for reaction in model.reactions},
        "database": model._reaction_thermo,
        "loaded": model._thermo_data_loaded,
        "thermo_dirty": model._thermo_problem_dirty,
        "solver_dirty": model._solver_problem_dirty,
        "ci_factor": model.dg_unc_ci_factor,
        "component_slack": model.cc_component_slack,
    })


def _math(problem: AbstractOptimizationProblem) -> dict:
    return {
        "variables": [asdict(variable) for variable in problem.variables],
        "constraints": [asdict(row) for row in problem.constraints],
        "indicators": [asdict(row) for row in problem.indicator_constraints],
        "objective": asdict(problem.objective),
    }


@pytest.mark.parametrize("units", ["kJ/mol", "kcal/mol"])
@pytest.mark.parametrize(
    ("model_ci", "builder_ci", "effective_ci"),
    [(None, None, 1.96), (2.5, 3.0, 2.5), (None, 3.0, 3.0)],
)
def test_independent_intervals_do_not_overwrite_sigma_or_change_rebuilt_bounds(
    units: str,
    model_ci: float | None,
    builder_ci: float | None,
    effective_ci: float,
) -> None:
    model = _model(units)
    model.dg_unc_ci_factor = model_ci
    builder = ProblemBuilder(dg_unc_ci_factor=builder_ci)
    before = builder.build_tfba_problem(model)
    dgstd = before.variables["DGSTD_independent"]
    assert (dgstd.lb, dgstd.ub) == pytest.approx(
        (10.0 - effective_ci * 2.0, 10.0 + effective_ci * 2.0)
    )
    # Read-only discovery/calculation still has the same DGSTD targets.
    discovered = VariableMapper.discover_variable_names_from_problem(before, "dg_std")
    assert set(discovered) == {
        "DGSTD_independent", "DGSTD_shared",
    }
    frame = pd.DataFrame(
        {"minimum": [9.0], "maximum": [12.0]}, index=["DGSTD_independent"]
    )
    source_before = _source_state(model)
    frame_before = frame.copy(deep=True)

    with pytest.raises(NotImplementedError, match="Standard-Gibbs.*unsupported"):
        apply_variability_results(model, frame, variable_type="dg_std")

    assert _source_state(model) == source_before
    assert _math(builder.build_tfba_problem(model)) == _math(before)
    pd.testing.assert_frame_equal(frame, frame_before)


def test_shared_basis_rhs_and_relaxed_marginal_are_preserved_atomically() -> None:
    model = _model()
    basis = ReactionUncertaintyBasis(
        reaction_ids=["shared"],
        U=np.array([[2.0]]),
        floor_slack=np.zeros(1),
        sigma=np.array([2.0]),
        sigma_raw=np.array([2.0]),
        n_naive=1,
        n_naive_l_c=1,
        rmse_inf_kj=1e5,
        sigma_floor_kj=0.0,
    )
    model.cc_uncertainty_basis = basis
    model.cc_component_slack = {0: 0.5}
    builder = ProblemBuilder()
    before = builder.build_tfba_problem(model)
    row = before.constraints["CC_DGSTD_shared"]
    source_mean = model.reactions.get_by_id("shared").thermo["dG_prime_o_r"]
    assert row.lb == row.ub == source_mean
    assert row.expression == {"DGSTD_shared": 1.0, "Z_CC_0": -2.0}
    dgstd = before.variables["DGSTD_shared"]
    assert (dgstd.lb, dgstd.ub) == pytest.approx((5.08, 14.92))
    frame = pd.DataFrame(
        {"minimum": [9.0, 11.0], "maximum": [12.0, 12.0]},
        # An independent row first must not be partly applied before rejection.
        index=["DGSTD_independent", "DGSTD_shared"],
    )
    source_before = _source_state(model)
    u_before = basis.U.copy()

    with pytest.raises(NotImplementedError, match="shared uncertainty"):
        apply_variability_results(model, frame, variable_type="dg_std")

    assert _source_state(model) == source_before
    assert model.cc_uncertainty_basis is basis
    np.testing.assert_array_equal(basis.U, u_before)
    assert _math(builder.build_tfba_problem(model)) == _math(before)


def test_submodel_mode_cannot_silently_skip_guard_or_reset_preparation_flags() -> None:
    model = _model()
    model._thermo_data_loaded = False
    model._thermo_problem_dirty = True
    frame = pd.DataFrame(
        {"minimum": [0.0], "maximum": [0.0]}, index=["DGSTD_independent"]
    )
    source_before = _source_state(model)

    with pytest.raises(NotImplementedError, match="No model data were changed"):
        apply_submodel_vva_results(model, frame, variable_type="dg_std")

    assert _source_state(model) == source_before


def test_empty_standard_gibbs_results_remain_without_effect() -> None:
    model = _model()
    source_before = _source_state(model)
    stats = apply_variability_results(
        model, pd.DataFrame(columns=["minimum", "maximum"]), variable_type="dg_std"
    )
    assert all(count == 0 for count in stats.values())
    assert _source_state(model) == source_before


def test_standard_gibbs_writeback_still_requires_a_thermo_model() -> None:
    frame = pd.DataFrame(
        {"minimum": [0.0], "maximum": [1.0]}, index=["DGSTD_R"]
    )
    with pytest.raises(ValueError, match="requires ThermoModel"):
        apply_variability_results(
            BaseMetabolicModel("fba"), frame, variable_type="dg_std"
        )
