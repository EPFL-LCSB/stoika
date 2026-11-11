# tests/unit/analysis/test_fva.py
import pandas as pd
import pytest

from stoika.analysis import flux_variability_analysis
from stoika.core import StoikaMetabolite, StoikaReaction, ThermoModel
from stoika.solvers import GUROBI_AVAILABLE, GurobiInterface
from stoika.utils.numerics import EPSILON


@pytest.fixture
def fva_test_model() -> ThermoModel:
    model = ThermoModel("fva_test")
    A = StoikaMetabolite("A_c", compartment="c")
    B = StoikaMetabolite("B_c", compartment="c")
    C = StoikaMetabolite("C_c", compartment="c")
    model.add_metabolites([A, B, C])

    # R1: A -> B (0 <= R1 <= 10)
    R1 = StoikaReaction("R1", lower_bound=0, upper_bound=10)
    R1.add_metabolites({A: -1, B: 1})
    R1.thermo = {
        "is_thermo_calculated": False
    }  # Make it a non-thermo reaction for simplicity

    # R2: B -> C (0 <= R2 <= 10)
    R2 = StoikaReaction("R2", lower_bound=0, upper_bound=10)
    R2.add_metabolites({B: -1, C: 1})
    R2.thermo = {"is_thermo_calculated": False}

    # Exchange for A (uptake). Standard COBRA convention: stoich coeff
    # is -1 so v_EX_A < 0 means uptake. Mass balance on A then reads
    # -v_EX_A - v_R1 = 0 → v_R1 = -v_EX_A, allowing positive flow
    # through R1/R2/DM_C when v_EX_A < 0.
    EX_A = StoikaReaction(
        "EX_A", lower_bound=-10, upper_bound=0
    )
    EX_A.add_metabolites({A: -1})
    EX_A.thermo = {"is_thermo_calculated": False}

    # Demand for C (objective)
    DM_C = StoikaReaction("DM_C", lower_bound=0, upper_bound=1000)
    DM_C.add_metabolites({C: -1})
    DM_C.thermo = {"is_thermo_calculated": False}

    model.add_reactions([R1, R2, EX_A, DM_C])
    model.objective = "DM_C"
    model.objective_direction = "max"

    # Simulate prepared thermo (even if reactions are not thermo-constrained for this simple FBA-like FVA)
    model._thermo_data_loaded = True
    model._thermo_problem_dirty = False

    return model


@pytest.mark.skipif(not GUROBI_AVAILABLE, reason="Gurobi not available")
def test_fva_simple_model(fva_test_model: ThermoModel) -> None:
    fva_df = flux_variability_analysis(
        fva_test_model, solver_interface_prototype=GurobiInterface
    )

    assert isinstance(fva_df, pd.DataFrame)
    assert "minimum" in fva_df.columns
    assert "maximum" in fva_df.columns

    # Expected results for this simple linear pathway with the default
    # fraction_of_optimum=1.0:
    # The true optimum is DM_C = 10, and the fraction-of-optimum constraint
    # forces DM_C >= 10, so DM_C is pinned at 10. The chain
    # {EX_A, R1, R2, DM_C} is fully coupled, so every reaction is fixed at
    # its singleton value: R1 = R2 = DM_C = 10, EX_A = -10.
    assert fva_df.loc["DM_C", "minimum"] == pytest.approx(10, abs=EPSILON)
    assert fva_df.loc["DM_C", "maximum"] == pytest.approx(10, abs=EPSILON)

    assert fva_df.loc["R1", "minimum"] == pytest.approx(10, abs=EPSILON)
    assert fva_df.loc["R1", "maximum"] == pytest.approx(10, abs=EPSILON)

    assert fva_df.loc["EX_A", "minimum"] == pytest.approx(-10, abs=EPSILON)
    assert fva_df.loc["EX_A", "maximum"] == pytest.approx(-10, abs=EPSILON)


@pytest.mark.skipif(not GUROBI_AVAILABLE, reason="Gurobi not available")
def test_fva_with_fraction_of_optimum(fva_test_model: ThermoModel) -> None:
    # Set EX_A to allow more uptake for a clear fraction_of_optimum effect
    fva_test_model.reactions.get_by_id("EX_A").lower_bound = -20

    # First, find the true optimum for DM_C
    # This would be 20 if R1, R2 bounds allow. Here R1,R2 are capped at 10. So max DM_C = 10.
    # If fraction_of_optimum = 0.9, then DM_C must be >= 9.0

    fva_df_frac = flux_variability_analysis(
        fva_test_model,
        fraction_of_optimum=0.9,
        solver_interface_prototype=GurobiInterface,
    )

    # With DM_C >= 9.0:
    # R1 must be >= 9.0. Max R1 is 10. So R1 range [9, 10]
    # R2 must be >= 9.0. Max R2 is 10. So R2 range [9, 10]
    # EX_A must be <= -9.0. Min EX_A is -20 (now). So EX_A range [-20, -9] if R1/R2 not limiting
    # But R1/R2 are limiting, so if R1,R2 are 10, EX_A is -10. If R1,R2 are 9, EX_A is -9.
    # EX_A range should be [-10, -9]

    assert fva_df_frac.loc["DM_C", "minimum"] == pytest.approx(
        9.0, abs=EPSILON
    )  # Due to constraint
    assert fva_df_frac.loc["DM_C", "maximum"] == pytest.approx(10.0, abs=EPSILON)

    assert fva_df_frac.loc["R1", "minimum"] == pytest.approx(9.0, abs=EPSILON)
    assert fva_df_frac.loc["R1", "maximum"] == pytest.approx(10.0, abs=EPSILON)

    assert fva_df_frac.loc["EX_A", "minimum"] == pytest.approx(-10.0, abs=EPSILON)
    assert fva_df_frac.loc["EX_A", "maximum"] == pytest.approx(-9.0, abs=EPSILON)
