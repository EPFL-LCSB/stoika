# tests/unit/solvers/test_config_taxonomy.py
"""Solver-config taxonomy invariants.

(2026-05-28 consolidation) The solver-config landscape is now TWO canonical
configs in ``solvers/config.py``:

- ``DEFAULT_MILP_CONFIG`` — every general / continuous / LP solve (no
  absolute MIP gap).
- ``BINARY_MILP_CONFIG`` — Σ-of-binaries objectives / scans
  (= DEFAULT + MIPGapAbs = 0.99).

These are the only two configs. The earlier proliferation of names
(``RELAXED_MILP_CONFIG``, ``STRICT_LP_CONFIG``, ``FBA_CONFIG``,
``DEFAULT_CONFIG``, ``SCAN_MILP_CONFIG``, ``MIN_MILP_CONFIG``,
``DIME_MILP_CONFIG``) was consolidated away on 2026-05-28; those names no
longer exist anywhere in the codebase.

The fba/tfba ``problem_type`` toggle controls **thermodynamics**, not
integrality; the integrality distinction (TFBA → MILP, FBA → LP) is a
property of the problem BUILDER, not the solver config. The builder tests
below exercise both builders against a minimal model and inspect the
resulting variable types.
"""

from __future__ import annotations

import pytest

from stoika.core import (
    StoikaMetabolite,
    StoikaReaction,
    ThermoModel,
)
from stoika.optim.problem_builder import ProblemBuilder
from stoika.solvers.config import (
    BINARY_MILP_CONFIG,
    DEFAULT_MILP_CONFIG,
    SolverConfig,
)


@pytest.fixture
def minimal_thermo_model() -> ThermoModel:
    """Bare 3-reaction ThermoModel with no thermodynamic data.

    Reactions: R_IN (uptake), R_FWD (cytosolic), R_BI (objective). With
    ``thermo data not loaded``, ``build_tfba_problem`` adds the
    directionality binaries (FU/BU/NU) but skips the ΔG rows.
    """
    model = ThermoModel(
        id_or_model="taxonomy_minimal",
        temperature_k=298.15,
        min_log_concentration=-10.0,
        max_log_concentration=-1.0,
    )
    a = StoikaMetabolite(id_="A_c", compartment="c")
    b = StoikaMetabolite(id_="B_c", compartment="c")
    ext = StoikaMetabolite(id_="EXT_e", compartment="e")
    model.add_metabolites([a, b, ext])

    r_in = StoikaReaction(id_="R_IN", lower_bound=-100.0, upper_bound=100.0)
    r_in.add_metabolites({ext: -1.0, a: 1.0})

    r_fwd = StoikaReaction(id_="R_FWD", lower_bound=-100.0, upper_bound=100.0)
    r_fwd.add_metabolites({a: -1.0, b: 1.0})

    r_bi = StoikaReaction(id_="R_BI", lower_bound=-100.0, upper_bound=100.0)
    r_bi.add_metabolites({b: -1.0})

    model.add_reactions([r_in, r_fwd, r_bi])
    model.compartments = {"c": "cytosol", "e": "extracellular"}
    model._initialize_compartment_thermo_conditions()

    for met in (a, b, ext):
        met.thermo = {"is_major_species_undefined": False}
    for rxn in (r_in, r_fwd, r_bi):
        rxn.thermo = {"is_thermo_calculated": False}

    model._thermo_data_loaded = True
    model._thermo_problem_dirty = False
    model.objective = r_bi
    return model


# ---------------------------------------------------------------------------
# Naming taxonomy: the renamed constants exist and carry the right shape.
# ---------------------------------------------------------------------------


def test_canonical_constants_are_solver_configs() -> None:
    """Both canonical constants resolve to ``SolverConfig`` instances."""
    for name, cfg in (
        ("DEFAULT_MILP_CONFIG", DEFAULT_MILP_CONFIG),
        ("BINARY_MILP_CONFIG", BINARY_MILP_CONFIG),
    ):
        assert isinstance(cfg, SolverConfig), f"{name} must be a SolverConfig"


def test_default_config_is_witness_aware_milp_tier() -> None:
    """DEFAULT_MILP_CONFIG carries the witness-tier strict-MILP shape.

    This is the engine's canonical default — it is reached for by every
    TFBA / DiME / MiN / equation-sampling solve. Numerics must match the
    witness layer (ε = 1e-8 Big-M coupling).
    """
    cfg = DEFAULT_MILP_CONFIG
    assert cfg.milp_integer_feasibility_tolerance == 1e-9
    assert cfg.lp_feasibility_tolerance == 1e-9
    assert cfg.lp_optimality_tolerance == 1e-9
    assert cfg.milp_gap_relative == 1e-6
    # NumericFocus = 1 post-51943aa (was 2 historically, before the witness
    # ε migrated from global to per-probe-only). See the matching comment
    # block in tests/unit/optim/test_matrix_range.py.
    assert cfg.numeric_emphasis_level == 1
    gurobi = cfg.solver_specific_params.get("gurobi", {})
    assert gurobi.get("IntegralityFocus") == 1
    # Presolve 2 -> 0 on 2026-09-14. Presolve=2 was measured returning a WRONG
    # OPTIMUM labelled optimal, with ObjBound equal to the incumbent and MIPGap
    # exactly 0.0, on three unrelated problems: e_coli_core max-sum-NU, the
    # DiME master of another workflow, and the yETFL yeast thermodynamic MILP. Nothing inside
    # a single run distinguishes that from a correct answer. Presolve=0 has its
    # own measured failure -- a false infeasible at affine provider call index
    # 62 -- but that is loud and recoverable, and it lives in the structured
    # dynamic path, which carries its own SolverProfile and never reads this
    # config. See the decision note in solvers/config.py.
    assert gurobi.get("Presolve") == 0


def test_two_canonical_configs_differ_only_in_mipgapabs() -> None:
    """Post 2026-05-28 consolidation there are exactly two canonical configs
    — DEFAULT_MILP_CONFIG (no MIPGapAbs) and BINARY_MILP_CONFIG (= DEFAULT +
    MIPGapAbs=0.99 for Σ-binary scans). There is no longer a distinct 'pure
    LP' config: an LP solve just ignores the (harmless) MILP-tier knobs, and
    the fba/tfba integrality distinction is enforced by the problem BUILDER
    (see test_fba_path_produces_lp), not by a separate config tier.
    """
    # The ONLY field that differs between the two canonical configs: the
    # absolute MIP gap. None on the continuous-objective default (an absolute
    # gap there causes degenerate first-incumbent termination); 0.99 on the
    # Σ-binary config (the classic integer-optimality stop).
    assert DEFAULT_MILP_CONFIG.milp_gap_absolute is None
    assert BINARY_MILP_CONFIG.milp_gap_absolute == 0.99
    # Everything else is shared (BINARY is a deep model_copy of DEFAULT).
    for field in (
        "time_limit_sec",
        "milp_gap_relative",
        "milp_integer_feasibility_tolerance",
        "lp_feasibility_tolerance",
        "lp_optimality_tolerance",
        "numeric_emphasis_level",
    ):
        assert getattr(DEFAULT_MILP_CONFIG, field) == getattr(
            BINARY_MILP_CONFIG, field
        ), f"{field} should match between the two canonical configs"
    assert (
        DEFAULT_MILP_CONFIG.solver_specific_params
        == BINARY_MILP_CONFIG.solver_specific_params
    )
    # LP-relevant tolerances stay tight on the default config.
    assert DEFAULT_MILP_CONFIG.lp_feasibility_tolerance == 1e-9
    assert DEFAULT_MILP_CONFIG.lp_optimality_tolerance == 1e-9


# ---------------------------------------------------------------------------
# Integrality contract: TFBA (default path) → MILP, FBA (opt-in) → LP.
# ---------------------------------------------------------------------------


def test_default_path_produces_milp(minimal_thermo_model: ThermoModel) -> None:
    """``build_tfba_problem`` (the default engine path) emits binaries.

    This test pins the user's diagnosis: every problem the engine solves
    by default has integer/binary variables (directionality binaries,
    plus downstream DiME / witness / integer-cut binaries). The
    appropriate solver config for this path is ``DEFAULT_MILP_CONFIG``.
    """
    builder = ProblemBuilder()
    problem = builder.build_tfba_problem(minimal_thermo_model)

    binary_or_integer_vars = [
        v for v in problem.variables if v.type in {"binary", "integer"}
    ]
    assert binary_or_integer_vars, (
        "The default (TFBA) builder must emit at least one binary/integer "
        "variable — directionality binaries (FU/BU/NU) are part of the "
        "default formulation."
    )
    # Sanity: the directionality binaries are FU_/BU_/NU_-prefixed.
    assert any(v.name.startswith(("FU_", "BU_", "NU_")) for v in binary_or_integer_vars)


def test_fba_path_produces_lp(minimal_thermo_model: ThermoModel) -> None:
    """``build_fba_problem`` (the opt-in LP-only path) emits no binaries.

    The fba opt-in is for callers that genuinely want a pure LP — e.g.
    FVA, simple FBA feasibility checks, dFBA driver inner solves. The
    appropriate solver config for this path is ``DEFAULT_MILP_CONFIG``.
    """
    builder = ProblemBuilder()
    problem = builder.build_fba_problem(minimal_thermo_model)

    binary_or_integer_vars = [
        v for v in problem.variables if v.type in {"binary", "integer"}
    ]
    assert not binary_or_integer_vars, (
        "The opt-in FBA builder must emit only continuous variables. "
        f"Found {len(binary_or_integer_vars)} non-continuous variables: "
        f"{[v.name for v in binary_or_integer_vars[:5]]}"
    )


def test_problem_type_is_thermodynamics_not_integrality() -> None:
    """Documents the fba/tfba semantics in test form.

    The fba/tfba string ``problem_type`` parameter selects the model
    class (BaseMetabolicModel vs ThermoModel) and the builder method
    (build_fba_problem vs build_tfba_problem). It does NOT toggle
    integrality directly — even within build_tfba_problem the engine
    can extend with DiME / witness / integer-cut binaries downstream.
    """
    # Imported here to keep the public contract under test.
    import inspect

    from stoika.analysis.yield_analysis import (
        get_model_objective_value_for_yield,
    )

    sig = inspect.signature(get_model_objective_value_for_yield)
    assert "problem_type" in sig.parameters, (
        "The fba/tfba flag is the `problem_type` keyword on yield-analysis "
        "entry points; do not rename it without updating its callers."
    )
