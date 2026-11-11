# File: tests/unit/analysis/variability_analysis/test_fva_with_preprocessing.py
"""End-to-end correctness tests for FVA preprocessing.

The preprocessing path must produce envelopes byte-identical (within
solver tolerance) to a full FVA pass on the same model. Two test models
are used:

1. A linear chain — exercises subset folding (representative + propagated
   members) and dead-end blocking.
2. A small two-pathway model — exercises the case where preprocessing
   picks one representative for the chain and a second one for an
   independent reaction, matching what would happen on a real
   metabolic-scale model.
"""
from __future__ import annotations

import pandas as pd
import pytest

from stoika.analysis import flux_variability_analysis
from stoika.core import StoikaMetabolite, StoikaReaction, ThermoModel
from stoika.solvers import GUROBI_AVAILABLE, GurobiInterface


def _branched_model() -> ThermoModel:
    """A → B → C → DM_C, plus a parallel A → D → DM_D side branch.

    Two coupled chains (the AC and the AD chain), each fully coupled
    internally, joined at the upstream metabolite A.

    Reaction IDs deliberately avoid prefixes ``F_``, ``R_``, ``LC_``,
    ``DG_``, ``DGSTD_``, ``FU_``, ``BU_``, ``NU_`` — those collide with
    auto-discovery filters in :class:`VariableMapper` and would be
    silently dropped from the FVA target list.
    """
    model = ThermoModel("branched")
    A = StoikaMetabolite("A_c", compartment="c")
    B = StoikaMetabolite("B_c", compartment="c")
    C = StoikaMetabolite("C_c", compartment="c")
    D = StoikaMetabolite("D_c", compartment="c")
    model.add_metabolites([A, B, C, D])

    EX_A = StoikaReaction("EX_A", lower_bound=-10, upper_bound=0)
    EX_A.add_metabolites({A: -1})
    RxAB = StoikaReaction("RxAB", lower_bound=0, upper_bound=10)
    RxAB.add_metabolites({A: -1, B: 1})
    RxBC = StoikaReaction("RxBC", lower_bound=0, upper_bound=10)
    RxBC.add_metabolites({B: -1, C: 1})
    DM_C = StoikaReaction("DM_C", lower_bound=0, upper_bound=1000)
    DM_C.add_metabolites({C: -1})

    RxAD = StoikaReaction("RxAD", lower_bound=0, upper_bound=10)
    RxAD.add_metabolites({A: -1, D: 1})
    DM_D = StoikaReaction("DM_D", lower_bound=0, upper_bound=1000)
    DM_D.add_metabolites({D: -1})

    for r in (EX_A, RxAB, RxBC, DM_C, RxAD, DM_D):
        r.thermo = {"is_thermo_calculated": False}

    model.add_reactions([EX_A, RxAB, RxBC, DM_C, RxAD, DM_D])
    model.objective = "DM_C"
    model.objective_direction = "max"
    model._thermo_data_loaded = True
    model._thermo_problem_dirty = False
    return model


@pytest.mark.skipif(not GUROBI_AVAILABLE, reason="Gurobi not available")
def test_preprocessing_path_matches_no_preprocessing():
    """FVA with preprocessing == FVA without preprocessing on the same model."""
    model = _branched_model()

    fva_with = flux_variability_analysis(
        model,
        fraction_of_optimum=0.0,
        solver_interface_prototype=GurobiInterface,
        use_fva_preprocessing=True,
        use_minmax_worker=True,
    )
    fva_without = flux_variability_analysis(
        model,
        fraction_of_optimum=0.0,
        solver_interface_prototype=GurobiInterface,
        use_fva_preprocessing=False,
        use_minmax_worker=False,
    )

    # Same reaction set.
    assert set(fva_with.index) == set(fva_without.index)

    # Per-reaction envelopes match within solver tolerance. Comparing
    # absolute deltas (not pytest.approx pairwise) because a few entries
    # may legitimately be zero.
    for rid in fva_with.index:
        for col in ("minimum", "maximum"):
            v_with = fva_with.loc[rid, col]
            v_without = fva_without.loc[rid, col]
            if pd.isna(v_with) or pd.isna(v_without):
                assert pd.isna(v_with) and pd.isna(v_without), (
                    f"Mismatch for {rid}.{col}: with={v_with} without={v_without}"
                )
                continue
            assert abs(v_with - v_without) < 1e-6, (
                f"Envelope mismatch for {rid}.{col}: "
                f"with_preprocessing={v_with}, without_preprocessing={v_without}"
            )


@pytest.mark.skipif(not GUROBI_AVAILABLE, reason="Gurobi not available")
def test_preprocessing_subset_propagation_correctness():
    """Members of a coupled chain inherit the representative's envelope exactly."""
    model = _branched_model()

    fva = flux_variability_analysis(
        model,
        fraction_of_optimum=0.0,
        solver_interface_prototype=GurobiInterface,
        use_fva_preprocessing=True,
        use_minmax_worker=True,
    )

    # The AC chain {EX_A coupled-to RxAB-RxBC-DM_C through A-balance, but
    # A also feeds RxAD, so EX_A is NOT fully coupled to the AC chain
    # alone — it's the SUM v_RxAB + v_RxAD = -v_EX_A. The AC chain itself
    # ({RxAB, RxBC, DM_C}) IS fully coupled, as is the AD chain
    # ({RxAD, DM_D}). Verify the chain envelopes coincide.
    for rid_a, rid_b in [("RxAB", "RxBC"), ("RxBC", "DM_C"), ("RxAD", "DM_D")]:
        a_min = fva.loc[rid_a, "minimum"]
        a_max = fva.loc[rid_a, "maximum"]
        b_min = fva.loc[rid_b, "minimum"]
        b_max = fva.loc[rid_b, "maximum"]
        assert abs(a_min - b_min) < 1e-6, (
            f"Coupled pair {rid_a}/{rid_b} min mismatch: {a_min} vs {b_min}"
        )
        assert abs(a_max - b_max) < 1e-6, (
            f"Coupled pair {rid_a}/{rid_b} max mismatch: {a_max} vs {b_max}"
        )


@pytest.mark.skipif(not GUROBI_AVAILABLE, reason="Gurobi not available")
def test_preprocessing_inferred_dead_end_blocked():
    """A reaction that produces a metabolite with no consumer must have envelope [0, 0]."""
    model = _branched_model()
    # Add a true dead-end: produces a metabolite that nothing else touches.
    Z = StoikaMetabolite("Z_c", compartment="c")
    model.add_metabolites([Z])
    Rxdead = StoikaReaction("Rxdead", lower_bound=0, upper_bound=10)
    Rxdead.add_metabolites({Z: 1})
    Rxdead.thermo = {"is_thermo_calculated": False}
    model.add_reactions([Rxdead])

    fva = flux_variability_analysis(
        model,
        fraction_of_optimum=0.0,
        solver_interface_prototype=GurobiInterface,
        use_fva_preprocessing=True,
        use_minmax_worker=True,
    )
    assert fva.loc["Rxdead", "minimum"] == pytest.approx(0.0, abs=1e-9)
    assert fva.loc["Rxdead", "maximum"] == pytest.approx(0.0, abs=1e-9)


@pytest.mark.skipif(not GUROBI_AVAILABLE, reason="Gurobi not available")
def test_lp_relaxation_only_classification_sound():
    """LP-relaxed FVA returns sign-sound envelopes (outer bounds vs TVA)."""
    model = _branched_model()

    fva_lp = flux_variability_analysis(
        model,
        fraction_of_optimum=0.0,
        solver_interface_prototype=GurobiInterface,
        lp_relaxation_only=True,
    )
    fva_full = flux_variability_analysis(
        model,
        fraction_of_optimum=0.0,
        solver_interface_prototype=GurobiInterface,
        lp_relaxation_only=False,
    )

    for rid in fva_lp.index:
        if rid not in fva_full.index:
            continue
        lp_min = fva_lp.loc[rid, "minimum"]
        lp_max = fva_lp.loc[rid, "maximum"]
        f_min = fva_full.loc[rid, "minimum"]
        f_max = fva_full.loc[rid, "maximum"]
        if any(pd.isna(v) for v in (lp_min, lp_max, f_min, f_max)):
            continue
        # LP envelope must be a (possibly equal) outer bound of the TVA envelope.
        assert lp_min <= f_min + 1e-6, (
            f"{rid}: LP min {lp_min} should be ≤ TVA min {f_min}"
        )
        assert lp_max >= f_max - 1e-6, (
            f"{rid}: LP max {lp_max} should be ≥ TVA max {f_max}"
        )
