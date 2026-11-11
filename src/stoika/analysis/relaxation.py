# src/stoika/analysis/relaxation.py
from collections import OrderedDict
import sys
import copy
import logging
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal, Optional

import pandas as pd

from stoika.analysis.yield_analysis import get_model_objective_value_for_yield
from stoika.solvers.config import (
    DEFAULT_MILP_CONFIG,
    SolverConfig,
)
from stoika.thermo.data import ReactionThermoData
from stoika.utils.numerics import BIGM_DG, EPSILON

if TYPE_CHECKING:
    from stoika.core.thermo_model import ThermoModel
    from stoika.optim import (
        AbstractOptimizationProblem,
    )
    from stoika.solvers import Solution, SolverInterface

# Configure logger properly
logger = logging.getLogger(__name__)

# Only add handler if none exists to avoid duplicates
if not logger.handlers:
    handler = logging.StreamHandler(sys.stdout)
    formatter = logging.Formatter("[%(asctime)s] %(name)s - %(levelname)s: %(message)s")
    handler.setFormatter(formatter)
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    # Prevent propagation to parent to avoid NullHandler interference
    logger.propagate = False

ThermoRelaxationApplicationStrategy = Literal[
    "first_solution", "specific_index", "all_relaxations"
]

# --- correlated-basis relaxation: variable and row names ----------------------
#: Per-component widening ``s_k >= 0``, in units of σ.
CC_SLACK_PREFIX = "S_CC_"
#: ``z_k - s_k <= +ci`` and ``-z_k - s_k <= +ci``, i.e. ``|z_k| <= ci + s_k``.
CC_WIDEN_HI_PREFIX = "WIDEN_HI_CC_"
CC_WIDEN_LO_PREFIX = "WIDEN_LO_CC_"
#: ``|DGSTD_j - mu_j| <= ci*sigma_j + Sum_k |U[j,k]| s_k`` — the marginal box,
#: widened by exactly as much as the widened components can move this reaction.
CC_BOX_HI_PREFIX = "CCBOX_HI_"
CC_BOX_LO_PREFIX = "CCBOX_LO_"

# --- relaxation-alternative contract ------------------------------------------
#: Value of the ``relaxation_kind`` key on an alternative produced by the
#: per-reaction path (:func:`find_alternative_constrained_slack_relaxations`).
#: Slack is a widening of one reaction's own Δ_r G'° bracket, in kJ/mol.
RELAXATION_KIND_PER_REACTION = "per_reaction_dgstd_slack"

#: Value of the ``relaxation_kind`` key on an alternative produced by the
#: shared-basis path (``feasibility_checker._apply_correlated_component_
#: relaxation``). Slack is a widening of a shared component deviate, in units
#: of σ, and it moves every reaction whose row of ``U`` touches that component.
RELAXATION_KIND_CORRELATED = "correlated_component_widening"

#: Keys every alternative dict carries, whatever produced it. A consumer must
#: branch on ``relaxation_kind`` before comparing magnitudes across kinds:
#: ``milp_total_actual_slack_sum`` is kJ/mol under
#: :data:`RELAXATION_KIND_PER_REACTION` and σ under
#: :data:`RELAXATION_KIND_CORRELATED`. ``total_slack_kj`` is the one figure that
#: means the same thing under both.
#:
#: The two id spaces are kept apart on purpose. ``relaxed_reaction_ids`` holds
#: reaction ids and never anything else; ``relaxed_component_ids`` holds
#: ``Z_CC_<k>`` component names and is empty on the per-reaction path. The
#: legacy ``relaxed_reaction_ids_z_vars`` key used to hold component names on
#: the correlated path, so a consumer keyed on reaction ids read component
#: names and matched nothing without saying so; it is now an alias of
#: ``relaxed_reaction_ids`` under both kinds.
RELAXATION_ALTERNATIVE_COMMON_KEYS = (
    "relaxation_kind",
    "slack_units",
    "relaxed_reaction_ids",
    "relaxed_component_ids",
    "total_slack_kj",
)


def _solve_canonical_l2_qp(
    problem,
    slack_var_names,
    solver_prototype,
    solver_config: SolverConfig,
):
    """Solve ``min Σ slack_i²`` over ``problem`` — Gurobi + CPLEX QP paths.

    Stage 2.5 needs to canonicalise the slack distribution within the
    fixed Z and fixed reaction set. ``min Σ slack`` (a linear objective)
    is degenerate at the optimum because the slack-feasible polytope
    has flat edges along the slack-sum direction — different LP-simplex
    basic feasible solutions give the same Σ slack but different
    individual slack values, which is exactly the cross-machine drift
    we hit (GLCS1 = 306 on local vs 320 on remote, with HEPT4
    compensating in the opposite direction; total identical).

    ``min Σ slack²`` is *strictly convex*, so its optimum is unique.
    All deterministic QP solvers converge to the same point regardless
    of solver / BLAS / threads / instruction set. This is the principled
    fix for the cross-machine slack-distribution degeneracy.

    Implementation: build the abstract problem via ``solver_prototype``
    as usual (linear placeholder objective is ignored), then directly
    rewrite the underlying solver's objective with ``Σ slack_i² ``.
    Both Gurobi and CPLEX handle the resulting (M)IQP natively — with
    the binaries pinned by lb=ub constraints from the caller, presolve
    fixes them and the rest is a strictly convex QP that solves in
    seconds.

    Gurobi path: ``model.setObjective(QuadExpr(Σ v*v), GRB.MINIMIZE)``.

    CPLEX path: clear the linear objective via
    ``objective.set_linear([(i, 0.0)…])``, then set diagonal Q via
    ``objective.set_quadratic_coefficients(idx, idx, 2.0)`` for each
    slack. CPLEX represents the quadratic objective as
    ``c^T x + (1/2) x^T Q x``, so Q[i,i] = 2.0 yields exactly
    ``x_i²`` per slack — matching Gurobi's convention bit-for-bit.

    For unrecognised solvers, falls back to ``solve_problem``'s linear
    path with a warning — losing cross-machine determinism but keeping
    correctness. Add the third-solver QP wiring here if needed.
    """
    from stoika.analysis.utils import solve_problem

    solver_name = solver_prototype.get_solver_name().lower()
    if solver_name not in ("gurobi", "cplex"):
        logger.warning(
            "Stage 2.5: L2 canonicalisation has Gurobi + CPLEX paths only "
            "(got solver=%s); falling back to linear `min Σ slack` — "
            "cross-machine slack determinism NOT guaranteed for this run.",
            solver_name,
        )
        return solve_problem(
            problem,
            solver_prototype,
            solver_config=solver_config,
        )

    # Build problem on a fresh solver instance so we can swap the objective
    # before optimising. Linear objective set by build_problem_from_abstract
    # is overwritten by the quadratic objective we set immediately after.
    solver = type(solver_prototype)()
    solver.build_problem_from_abstract(problem, config=solver_config)

    if solver_name == "gurobi":
        import gurobipy as gp
        from gurobipy import GRB

        m = solver._solver_problem
        slack_vars = []
        missing = []
        for s_name in slack_var_names:
            v = m.getVarByName(s_name)
            if v is None:
                missing.append(s_name)
                continue
            slack_vars.append(v)

        if missing:
            logger.warning(
                "Stage 2.5 L2 (gurobi): %d slack variable(s) not found in "
                "model (this should not happen; falling back to linear): %s",
                len(missing),
                missing[:5],
            )
            return solver.optimize()
        if not slack_vars:
            return solver.optimize()

        qobj = gp.QuadExpr()
        for v in slack_vars:
            qobj.add(v * v)
        m.setObjective(qobj, GRB.MINIMIZE)
        m.update()
        return solver.optimize()

    # CPLEX path
    if solver_name == "cplex":
        prob = solver._solver_problem
        # Resolve slack indices in the CPLEX model. get_indices accepts
        # str names; raises CplexError on missing names which we catch
        # and report rather than propagating.
        slack_indices = []
        missing = []
        for s_name in slack_var_names:
            try:
                idx = prob.variables.get_indices(s_name)
                slack_indices.append((s_name, idx))
            except Exception:  # CplexError or similar
                missing.append(s_name)

        if missing:
            logger.warning(
                "Stage 2.5 L2 (cplex): %d slack variable(s) not found in "
                "model (falling back to linear): %s",
                len(missing),
                missing[:5],
            )
            return solver.optimize()
        if not slack_indices:
            return solver.optimize()

        # Wipe linear objective on every variable (we only want Σ slack²).
        # Without this the objective would be `linear_placeholder + Σ slack²`
        # which gives a different optimum than pure L2.
        n_vars = prob.variables.get_num()
        prob.objective.set_linear([(i, 0.0) for i in range(n_vars)])

        # Set diagonal Q[i,i] = 2.0 for each slack so that
        # (1/2) Q[i,i] x_i² = x_i² (matching the Gurobi convention).
        for _name, idx in slack_indices:
            prob.objective.set_quadratic_coefficients(idx, idx, 2.0)

        # Ensure minimisation sense.
        prob.objective.set_sense(prob.objective.sense.minimize)
        return solver.optimize()

    # Unreachable (guarded above).
    return solve_problem(problem, solver_prototype, solver_config=solver_config)


def _deterministic_relax_config(
    base: SolverConfig | None = None,
) -> SolverConfig:
    """Return a SolverConfig pinned for cross-machine determinism.

    The thermodynamic-relaxation MILPs (Stage 1 min-slack-sum and the
    Stage 2 alternative-enumeration MILPs) have *degenerate* optima —
    multiple slack distributions with identical total slack and identical
    relaxed-reaction count — and Gurobi's parallel branch-and-bound picks
    different vertices depending on host core count and thread
    allocation. On a 12-core box Stage 2 returns one slack vector; on a
    72-core box it returns another with the same objective value but
    different magnitudes on individual reactions. Those magnitudes
    become flux-bound shifts on the relaxed model, so every downstream
    artefact (feasibility-resolved model, yield-tightened bounds, MIN
    scan Z*, classification) inherits the divergence.

    Two levers are used to collapse this degeneracy:

    1. ``Threads=4 + Seed=42`` (here): pins parallel B&B to a fixed shape
       so a given machine reproduces its own runs bit-exactly, and
       different machines tend to converge on the same vertex (Gurobi
       guarantees same Threads + same Seed → same answer on the same
       machine; across machines the same parameters give the same
       answer with high probability for problems this size). Threads=4
       is chosen because every contemporary box has at least 4 cores
       and the relaxation MILPs are small — single-threaded would be
       overly conservative.

    2. **Stage 2.5 canonical-slack-distribution LP** (in
       ``find_alternative_constrained_slack_relaxations``): after Stage 2
       fixes the relaxed-reaction count and identities, a follow-up LP
       with the binary indicators frozen and ``min Σ slack`` as
       objective picks the *lightest* slack distribution that still
       achieves the Stage 2 outcome. LP simplex is deterministic, so
       this collapses the slack-vector degeneracy at the LP level
       regardless of the Stage 2 vertex. This is the principled fix.

    Together (1) and (2) make the relaxation step reproducible across
    machines for the dominant degeneracy mode. The remaining theoretical
    risk — Stage 2 itself picking different *reaction sets* (same
    minimum count, different which-reactions) on different machines —
    is rare on this problem class and would need a separate lex-ordering
    tiebreaker on reaction identities to fix.
    """
    cfg = (
        base.model_copy(deep=True)
        if base is not None
        else DEFAULT_MILP_CONFIG.model_copy(deep=True)
    )
    if cfg.solver_specific_params is None:
        cfg.solver_specific_params = {}
    gurobi_params = cfg.solver_specific_params.setdefault("gurobi", {})
    gurobi_params.setdefault("Threads", 4)
    gurobi_params.setdefault("Seed", 42)
    return cfg


# --- Reaction Cache (Helper for performance in report/apply functions) ---
_reaction_cache: dict[int, dict[str, Any]] = {}


def _get_reaction_lookup(model: "ThermoModel") -> dict[str, Any]:
    """Get cached reaction lookup dictionary for a model."""
    model_id = id(model)  # Use model's memory id as cache key
    if model_id not in _reaction_cache:
        _reaction_cache[model_id] = {rxn.id: rxn for rxn in model.reactions}
    return _reaction_cache[model_id]


def clear_reaction_cache():
    """Clear the reaction cache to free memory, e.g., between different model analyses."""
    global _reaction_cache
    _reaction_cache.clear()
    logger.debug("Reaction cache cleared.")


# --- End Reaction Cache ---


def _generate_relaxation_report(
    model_with_original_thermo: "ThermoModel",
    slack_solution: "Solution",
    gibbs_slack_variables_map: dict[str, tuple[str, str]],
    relaxation_mode: str,
    direct_mode_uncertainty_handling: str,
) -> pd.DataFrame | None:
    relaxation_changes_data: dict[str, dict[str, Any]] = OrderedDict()
    if not slack_solution.primals:
        logger.warning(
            "_generate_relaxation_report: slack_solution has no primals. Cannot generate report."
        )
        return None

    original_thermo_reactions_lookup = _get_reaction_lookup(model_with_original_thermo)

    for rxn_id, (pos_slack_name, neg_slack_name) in gibbs_slack_variables_map.items():
        pos_slack_val = slack_solution.primals.get(pos_slack_name, 0.0)
        neg_slack_val = slack_solution.primals.get(neg_slack_name, 0.0)

        if pos_slack_val > EPSILON or neg_slack_val > EPSILON:
            try:
                original_rxn_for_thermo = original_thermo_reactions_lookup.get(rxn_id)
                if not original_rxn_for_thermo:
                    logger.warning(
                        f"Reaction {rxn_id} not found in original thermo model for generating report. Skipping."
                    )
                    continue

                report_original_dgr_mean_val = original_rxn_for_thermo.thermo.get(
                    "dG_prime_o_r"
                )
                report_original_dgr_unc_val = original_rxn_for_thermo.thermo.get(
                    "dG_prime_o_r_unc"
                )

                current_original_mean = BIGM_DG
                if (
                    report_original_dgr_mean_val is not None
                    and isinstance(report_original_dgr_mean_val, (int, float))
                    and abs(float(report_original_dgr_mean_val) - BIGM_DG) > EPSILON
                ):
                    current_original_mean = float(report_original_dgr_mean_val)

                current_original_unc = BIGM_DG
                if (
                    report_original_dgr_unc_val is not None
                    and isinstance(report_original_dgr_unc_val, (int, float))
                    and abs(float(report_original_dgr_unc_val) - BIGM_DG) > EPSILON
                ):
                    current_original_unc = abs(float(report_original_dgr_unc_val))

                dgstd_val_from_slack_sol = slack_solution.primals.get(f"DGSTD_{rxn_id}")
                base_dgstd_for_new_mean = (
                    float(dgstd_val_from_slack_sol)
                    if dgstd_val_from_slack_sol is not None
                    else current_original_mean
                )

                new_dgr_mean_relaxed = (
                    base_dgstd_for_new_mean - pos_slack_val + neg_slack_val
                )
                new_dgr_unc_relaxed: float

                if relaxation_mode == "direct":
                    if direct_mode_uncertainty_handling == "keep_orig":
                        new_dgr_unc_relaxed = current_original_unc
                    else:  # "add_slacks_val"
                        new_dgr_unc_relaxed = (
                            current_original_unc + pos_slack_val + neg_slack_val
                        )
                elif relaxation_mode == "bounds":
                    orig_lb_calc = current_original_mean - current_original_unc
                    orig_ub_calc = current_original_mean + current_original_unc
                    new_relaxed_lb = orig_lb_calc - neg_slack_val
                    new_relaxed_ub = orig_ub_calc + pos_slack_val
                    new_dgr_mean_relaxed = (new_relaxed_lb + new_relaxed_ub) / 2.0
                    new_dgr_unc_relaxed = (new_relaxed_ub - new_relaxed_lb) / 2.0
                else:
                    logger.error(
                        f"Unknown relaxation_mode '{relaxation_mode}' for {rxn_id}."
                    )
                    continue

                new_dgr_unc_relaxed = max(0.0, new_dgr_unc_relaxed)

                relaxation_changes_data[rxn_id] = {
                    "dG_prime_o_r_orig_mean": current_original_mean,
                    "unc_orig": current_original_unc,
                    "pos_slack_applied_gibbs": pos_slack_val,
                    "neg_slack_applied_gibbs": neg_slack_val,
                    "dgstd_val_in_slack_sol": (
                        dgstd_val_from_slack_sol
                        if dgstd_val_from_slack_sol is not None
                        else "N/A"
                    ),
                    "dG_prime_o_r_new_mean": new_dgr_mean_relaxed,
                    "unc_new": new_dgr_unc_relaxed,
                    "dgr_change": new_dgr_mean_relaxed - current_original_mean,
                }
            except Exception as e:
                logger.error(
                    f"Error generating report data for {rxn_id}: {e}", exc_info=True
                )

    if relaxation_changes_data:
        df = pd.DataFrame.from_dict(relaxation_changes_data, orient="index")
        report_columns = [
            "dG_prime_o_r_orig_mean",
            "unc_orig",
            "pos_slack_applied_gibbs",
            "neg_slack_applied_gibbs",
            "dgstd_val_in_slack_sol",
            "dG_prime_o_r_new_mean",
            "unc_new",
            "dgr_change",
        ]
        # Ensure all columns exist, adding them with NA if missing
        for col in report_columns:
            if col not in df.columns:
                df[col] = pd.NA
        return df[report_columns]
    return None


def _apply_relaxation_df_to_model(
    thermo_model_to_modify: "ThermoModel",
    relaxation_df: pd.DataFrame,
    model_with_original_thermo: "ThermoModel",  # Unused in current logic, but kept for signature consistency
):
    changed_rxns_count = 0
    reactions_to_update_lookup = _get_reaction_lookup(thermo_model_to_modify)

    for rxn_id_obj, row_data in relaxation_df.iterrows():
        rxn_id = str(rxn_id_obj)
        rxn_to_update = reactions_to_update_lookup.get(rxn_id)

        if not rxn_to_update:
            logger.warning(
                f"Reaction {rxn_id} from relaxation_df not in model_to_modify. Skipping."
            )
            continue

        if not isinstance(rxn_to_update.thermo, dict):  # Ensure .thermo dict exists
            rxn_to_update.thermo = {}

        new_mean = row_data.get("dG_prime_o_r_new_mean")
        new_unc = row_data.get("unc_new")

        if pd.notna(new_mean) and pd.notna(new_unc):
            rxn_to_update.thermo["dG_prime_o_r"] = float(new_mean)
            rxn_to_update.thermo["dG_prime_o_r_unc"] = float(new_unc)
            rxn_to_update.thermo["is_thermo_calculated"] = (
                True  # Mark as intentionally set
            )
            changed_rxns_count += 1

            # Also update the model's internal _reaction_thermo cache
            if rxn_id in thermo_model_to_modify._reaction_thermo:
                thermo_data_obj = thermo_model_to_modify._reaction_thermo[rxn_id]
                thermo_data_obj.dg_prime_o_r = float(new_mean)
                thermo_data_obj.dg_prime_o_r_uncertainty = float(new_unc)
                thermo_data_obj.is_calculated = True
            else:
                thermo_model_to_modify._reaction_thermo[rxn_id] = ReactionThermoData(
                    id=rxn_id,
                    dg_prime_o_r=float(new_mean),
                    dg_prime_o_r_uncertainty=float(new_unc),
                    is_calculated=True,
                    calculation_details="Applied from relaxation solution.",
                )
            # logger.debug(f"Applied relaxation to {rxn_id}: new dG_std={float(new_mean):.2f}±{float(new_unc):.2f}")
        else:
            logger.warning(
                f"Missing new_mean or new_unc for {rxn_id} in relaxation_df. Skipping update."
            )

    if changed_rxns_count > 0:
        thermo_model_to_modify._thermo_problem_dirty = (
            False  # Relaxed values are now the "truth"
        )
        thermo_model_to_modify._solver_problem_dirty = (
            True  # Problem needs rebuild with new thermo
        )
        # Worker 36 (2026-05-20): hard-guard against accidental
        # re-computation. ``_thermo_problem_dirty=False`` alone is not
        # enough — any subsequent ``ThermoModel.add_reactions()`` /
        # ``add_metabolites()`` / ``load_lexicon_and_compartment_data()``
        # call flips it back to True (see thermo_model.py:1044, 1067,
        # 520, 703), which causes the next ``build_tfba_problem`` to
        # call ``prepare_thermo_data()`` and recompute ΔG'°r from
        # scratch — silently wiping every reaction we just relaxed.
        # Setting ``_preserve_thermo_during_build = True`` makes
        # ``build_tfba_problem`` skip the prepare step regardless of
        # the dirty flag (problem_builder.py:207), so the relaxation
        # survives any structural change to the model (e.g., adding a
        # virtual MT-task demand reaction in the MOSAIC MT-lumper).
        # New reactions added after relaxation get no thermo metadata
        # and are treated as ``is_thermo_calculated=False``, which
        # ``build_tfba_problem`` skips for thermo constraints — exactly
        # the right semantic for virtual demand / boundary reactions.
        thermo_model_to_modify._preserve_thermo_during_build = True
        logger.info(
            f"Applied relaxations to {changed_rxns_count} reactions. Model marked for solver rebuild."
        )


def relax_dg_prime_o_r(
    original_thermo_model: "ThermoModel",
    solver_prototype: "SolverInterface",
    reactions_to_ignore: list[str] | None = None,
    set_objective_as_sum_of_slacks: bool = True,
    target_objective_flux: dict[str, float] | None = None,
    inplace_model_modification: bool = False,
    max_slack_value: float | None = None,
    relaxation_mode: str = "direct",
    direct_mode_uncertainty_handling: str = "add_slacks_val",
    solver_config: SolverConfig | None = None,
    output_dir_for_failed_problems: Path | None = None,
) -> tuple[
    "ThermoModel",
    "Solution",
    pd.DataFrame | None,
    Optional["SolverInterface"],
    Optional["AbstractOptimizationProblem"],
    dict[str, tuple[str, str]],
]:
    from stoika.analysis.utils import solve_problem
    from stoika.optim import (
        OptimizationConstraint,
        OptimizationObjective,
        OptimizationVariable,
        ProblemBuilder,
    )
    from stoika.solvers import Solution

    reactions_to_ignore_set = set(reactions_to_ignore) if reactions_to_ignore else set()
    if max_slack_value is None:
        max_slack_value = BIGM_DG * 3

    model_for_original_thermo_values = (
        original_thermo_model.copy()
    )  # For report context
    model_for_slack_problem_structure = original_thermo_model.copy()
    model_for_slack_problem_structure.id = f"{original_thermo_model.id}_relax_struct"
    model_for_slack_problem_structure._thermo_data_loaded = True
    model_for_slack_problem_structure._thermo_problem_dirty = (
        False  # Use current thermo as is
    )

    builder = ProblemBuilder()
    # Pin Threads=1, Seed=42 for cross-machine determinism — the relaxation
    # MILP has degenerate optima and parallel B&B picks different vertices
    # on different core counts. See _deterministic_relax_config docstring.
    active_solver_config = _deterministic_relax_config(solver_config)

    abs_slack_problem = builder.build_tfba_problem(model_for_slack_problem_structure)

    # Widen DG_ variable bounds in the slack problem
    generic_wide_dg_bound = BIGM_DG * 1.50
    for dg_var in abs_slack_problem.variables:
        if dg_var.name.startswith("DG_"):
            dg_var.lb = -generic_wide_dg_bound
            dg_var.ub = generic_wide_dg_bound

    gibbs_slack_variables_map: dict[str, tuple[str, str]] = {}
    objective_slack_terms: dict[str, float] = {}

    new_constraints = []
    new_variables_batch: list[OptimizationVariable] = []
    # Optimization: Cache existing variable names for faster checks
    current_problem_var_names = {v.name for v in abs_slack_problem.variables}

    # Optimization: Pre-fetch reactions for faster thermo checks
    slack_model_reactions_lookup = _get_reaction_lookup(
        model_for_slack_problem_structure
    )

    for constr in abs_slack_problem.constraints:
        if constr.name.startswith("GIBBS_"):
            rxn_id = constr.name[6:]  # len("GIBBS_")
            original_rxn_obj = slack_model_reactions_lookup.get(rxn_id)

            if (
                not original_rxn_obj
                or rxn_id in reactions_to_ignore_set
                or not original_rxn_obj.thermo.get("is_thermo_calculated", False)
            ):
                new_constraints.append(constr)  # Keep original if ignored
                continue

            pos_slack_name = f"POS_SLACK_GIBBS_{rxn_id}"
            neg_slack_name = f"NEG_SLACK_GIBBS_{rxn_id}"
            gibbs_slack_variables_map[rxn_id] = (pos_slack_name, neg_slack_name)

            if pos_slack_name not in current_problem_var_names:
                new_variables_batch.append(
                    OptimizationVariable(
                        name=pos_slack_name, lb=0, ub=max_slack_value, type="continuous"
                    )
                )
                current_problem_var_names.add(pos_slack_name)
            if neg_slack_name not in current_problem_var_names:
                new_variables_batch.append(
                    OptimizationVariable(
                        name=neg_slack_name, lb=0, ub=max_slack_value, type="continuous"
                    )
                )
                current_problem_var_names.add(neg_slack_name)

            relaxed_expr = constr.expression.copy()
            relaxed_expr[pos_slack_name] = 1.0
            relaxed_expr[neg_slack_name] = -1.0
            new_constraints.append(
                OptimizationConstraint(
                    name=constr.name, expression=relaxed_expr, lb=0.0, ub=0.0
                )
            )

            if set_objective_as_sum_of_slacks:
                objective_slack_terms[pos_slack_name] = 1.0
                objective_slack_terms[neg_slack_name] = 1.0
        else:
            new_constraints.append(constr)

    if new_variables_batch:
        abs_slack_problem.variables.extend(new_variables_batch)
    abs_slack_problem.constraints = new_constraints  # Assign rebuilt list

    # Set objective
    if set_objective_as_sum_of_slacks and objective_slack_terms:
        abs_slack_problem.objective = OptimizationObjective(
            expression=objective_slack_terms,
            direction="min",
            name="minimize_thermo_relaxation_slacks",
        )
    elif (
        not target_objective_flux and original_thermo_model._objective_expression_terms
    ):
        abs_slack_problem.objective = OptimizationObjective(
            expression=dict(original_thermo_model._objective_expression_terms.items()),
            direction=original_thermo_model.objective_direction,
            name="original_model_objective_in_relax",
        )
    else:
        abs_slack_problem.objective = OptimizationObjective(
            expression={}, direction="max", name="dummy_objective_in_relax"
        )

    # Add target flux constraints
    if target_objective_flux:
        for obj_rxn_id, min_flux in target_objective_flux.items():
            if obj_rxn_id in original_thermo_model.reactions:  # Ensure reaction exists
                constraint_name_target = f"TARGET_FLUX_{obj_rxn_id}"
                # Remove if exists, then add (handles updates)
                abs_slack_problem.constraints = [
                    c
                    for c in abs_slack_problem.constraints
                    if c.name != constraint_name_target
                ]
                abs_slack_problem.constraints.add(
                    OptimizationConstraint(
                        name=constraint_name_target,
                        expression={obj_rxn_id: 1.0},
                        lb=min_flux,
                    )
                )

    slack_solver = type(solver_prototype)()
    slack_solver.model_name = f"milp_relax_problem_{original_thermo_model.id}"

    solve_output_dir = None
    if output_dir_for_failed_problems:
        solve_output_dir = Path(output_dir_for_failed_problems)  # Already a Path object
        solve_output_dir.mkdir(parents=True, exist_ok=True)

    try:
        slack_solution = solve_problem(
            abs_slack_problem,
            slack_solver,
            solver_config=active_solver_config,
            output_dir_for_failed=solve_output_dir,
        )
    except Exception as e:
        logger.error(f"Error during MILP relaxation solve: {e}", exc_info=True)
        slack_solution = Solution(status="error")
        # NOTE: return a 6-tuple (matching the normal-path return below).
        # Earlier this branch returned a 5-tuple, which broke the in-tree
        # caller `find_alternative_constrained_slack_relaxations` (it
        # destructures into 6 names) and turned an honest "MILP failed"
        # error into a confusing `ValueError: not enough values to unpack`.
        return (
            original_thermo_model,
            slack_solution,
            None,
            slack_solver,
            abs_slack_problem,
            gibbs_slack_variables_map,
        )

    relaxed_model = (
        original_thermo_model
        if inplace_model_modification
        else original_thermo_model.copy()
    )
    if not inplace_model_modification:
        relaxed_model.id = f"{original_thermo_model.id}_relaxed_milp_stage1"

    relaxation_report_df = None
    if (
        slack_solution.status == "optimal"
        and slack_solution.objective_value is not None
    ):
        # ----------------------------------------------------------------
        # Paranoia sanity check: with `min Σ (pos + neg)` as the Stage 1
        # objective, LP duality / KKT guarantees `pos_r · neg_r = 0` per
        # reaction at the vertex optimum. If this ever fires it means
        # the solver is no longer returning a vertex (e.g. someone changed
        # numeric_emphasis_level, switched to barrier without crossover,
        # or relaxed the LP feasibility tolerance), and Stage 2 will
        # likely inherit a degenerate s* that masks the same kind of
        # cancellation pattern that motivated the directional Z_POS/Z_NEG
        # split in `find_alternative_constrained_slack_relaxations`.
        # Pure paranoia — should never fire — but worth catching early.
        if slack_solution.primals:
            cancellation_violations: list[tuple[str, float, float]] = []
            for _rxn_id, (
                _pos_name,
                _neg_name,
            ) in gibbs_slack_variables_map.items():
                _p = float(slack_solution.primals.get(_pos_name, 0.0))
                _n = float(slack_solution.primals.get(_neg_name, 0.0))
                if _p > EPSILON and _n > EPSILON:
                    cancellation_violations.append((_rxn_id, _p, _n))
            if cancellation_violations:
                logger.warning(
                    "Stage 1 KKT violation: %d reaction(s) have BOTH pos and "
                    "neg slacks > EPSILON. LP duality should preclude this — "
                    "investigate solver settings (numeric_emphasis_level, LP "
                    "method, feasibility tolerance) before trusting Stage 2's "
                    "s* budget.",
                    len(cancellation_violations),
                )
                for _rxn_id, _p, _n in cancellation_violations[:5]:
                    logger.warning(
                        "  %s: pos=%.3e, neg=%.3e (net=%.3e, sum=%.3e)",
                        _rxn_id,
                        _p,
                        _n,
                        _p - _n,
                        _p + _n,
                    )
                if len(cancellation_violations) > 5:
                    logger.warning(
                        "  ... and %d more.",
                        len(cancellation_violations) - 5,
                    )
        # ----------------------------------------------------------------

        relaxation_report_df = _generate_relaxation_report(
            model_for_original_thermo_values,  # Pass correct model for report context
            slack_solution,
            gibbs_slack_variables_map,
            relaxation_mode,
            direct_mode_uncertainty_handling,
        )
        if relaxation_report_df is not None and not relaxation_report_df.empty:
            if inplace_model_modification or not inplace_model_modification:
                _apply_relaxation_df_to_model(
                    relaxed_model,
                    relaxation_report_df,
                    model_for_original_thermo_values,
                )
    else:
        logger.error(
            f"MILP Slack problem for Stage 1 not optimal. Status: {slack_solution.status}"
        )

    return (
        relaxed_model,
        slack_solution,
        relaxation_report_df,
        slack_solver,
        abs_slack_problem,
        gibbs_slack_variables_map,
    )


def find_alternative_constrained_slack_relaxations(
    original_thermo_model: "ThermoModel",
    solver_prototype: "SolverInterface",
    target_objective_flux: dict[str, float],
    max_alternatives: int = 5,
    reactions_to_ignore: list[str] | None = None,
    max_slack_value: float | None = None,
    slack_sum_tolerance_absolute: float = 0.1,
    milp_config_first_call: SolverConfig | None = None,
    milp_config_subsequent_calls: SolverConfig | None = None,
    milp_config_stage1_obj_solve: SolverConfig | None = None,
    output_dir_for_failed_problems: Path | None = None,
    relaxation_mode: str = "direct",
    direct_mode_uncertainty_handling: str = "add_slacks_val",
) -> list[dict[str, Any]]:
    from stoika.analysis.utils import solve_problem
    from stoika.optim import (
        AbstractOptimizationProblem,
        OptimizationConstraint,
        OptimizationObjective,
        OptimizationVariable,
        ProblemBuilder,
    )

    reactions_to_ignore_set = set(reactions_to_ignore) if reactions_to_ignore else set()
    if max_slack_value is None:
        max_slack_value = BIGM_DG * 3
    if slack_sum_tolerance_absolute < 0:
        raise ValueError("slack_sum_tolerance_absolute must be non-negative")

    logger.info(
        f"Stage 1 (AltRelax): Solving MILP for minimum sum of dG slacks for {original_thermo_model.id}..."
    )
    stage1_lp_dir = (
        output_dir_for_failed_problems / "stage1_alt_relax"
        if output_dir_for_failed_problems
        else None
    )
    if stage1_lp_dir:
        stage1_lp_dir.mkdir(parents=True, exist_ok=True)
    (
        _,  # Unused model copy
        milp_solution_stage1,
        relaxation_report_df_stage1,  # Unused report from stage 1
        _,  # Unused solver from stage 1
        stage1_abstract_problem_obj,
        stage1_gibbs_slack_map,
    ) = relax_dg_prime_o_r(
        original_thermo_model.copy(),  # Pass a copy to Stage 1 to avoid modification if inplace_model_modification is True in relax_dg_prime_o_r
        solver_prototype,
        reactions_to_ignore=list(reactions_to_ignore_set),
        set_objective_as_sum_of_slacks=True,
        target_objective_flux=target_objective_flux,
        inplace_model_modification=False,  # Stage 1 solve should not modify the model passed to it
        max_slack_value=max_slack_value,
        relaxation_mode=relaxation_mode,
        direct_mode_uncertainty_handling=direct_mode_uncertainty_handling,
        # Pin Threads=1, Seed=42 for cross-machine determinism on the
        # Stage 1 (min slack sum) MILP — the original divergence point.
        solver_config=_deterministic_relax_config(milp_config_stage1_obj_solve),
        output_dir_for_failed_problems=stage1_lp_dir,
    )

    if (
        milp_solution_stage1.status != "optimal"
        or milp_solution_stage1.objective_value is None
    ):
        logger.error(
            f"AltRelax Stage 1 MILP for min slack sum failed. Status: {milp_solution_stage1.status}"
        )
        return []
    min_total_slack_sum_from_milp = milp_solution_stage1.objective_value
    logger.info(
        f"AltRelax Stage 1 MILP: Optimal min total dG slack sum = {min_total_slack_sum_from_milp:.4f}"
    )

    # Extract slack variable names from the stage1_abstract_problem_obj
    gibbs_slack_map = stage1_gibbs_slack_map

    # --- Build the base problem for Stage 2 iterations ---
    builder = ProblemBuilder()
    model_for_stage2_base = (
        original_thermo_model.copy()
    )  # Use original model's thermo data
    model_for_stage2_base.id = f"{original_thermo_model.id}_alt_relax_stage2_base"
    model_for_stage2_base._thermo_data_loaded = True
    model_for_stage2_base._thermo_problem_dirty = (
        False  # Use current thermo as is for DGSTD bounds
    )

    base_problem_stage2 = builder.build_tfba_problem(model_for_stage2_base)

    # Widen DG_ variable bounds in this base problem
    generic_wide_dg_bound = BIGM_DG * 1.50
    for dg_var in base_problem_stage2.variables:
        if dg_var.name.startswith("DG_"):
            dg_var.lb, dg_var.ub = -generic_wide_dg_bound, generic_wide_dg_bound

    # Per slacked reaction we now create TWO binaries — one for the
    # positive-slack direction, one for the negative — plus a per-reaction
    # exclusion constraint Z_POS + Z_NEG ≤ 1. This rules out the
    # cancellation pattern (pos = neg = X) that the previous single-binary
    # `Z_RELAX_r` formulation allowed: with only `Σ (pos + neg) = s*` as
    # the slack-magnitude budget, the optimizer was free to satisfy the
    # budget with cancelling slacks contributing zero net effect to the
    # GIBBS row. Under exclusion, `pos_r + neg_r = |net_r|` per reaction,
    # so the budget constraint encodes Σ |net_r| = s* (which is what
    # Stage 1's s* actually represents).
    z_relax_vars_map: dict[str, tuple[str, str]] = {}  # rxn_id -> (Z_POS, Z_NEG)

    new_vars_for_stage2_base: list[OptimizationVariable] = []
    new_constraints_for_stage2_base: list[OptimizationConstraint] = []

    existing_vars_in_stage2_base = {v.name for v in base_problem_stage2.variables}
    stage2_base_reactions_lookup = _get_reaction_lookup(model_for_stage2_base)

    # Add non-Gibbs constraints first
    for constr in base_problem_stage2.constraints:
        if not constr.name.startswith("GIBBS_"):
            new_constraints_for_stage2_base.append(constr)

    # Process GIBBS constraints: add slacks, Z_RELAX vars, and linking constraints
    for constr in base_problem_stage2.constraints:
        if constr.name.startswith("GIBBS_"):
            rxn_id = constr.name[6:]
            rxn_obj = stage2_base_reactions_lookup.get(rxn_id)

            if (
                not rxn_obj
                or rxn_id in reactions_to_ignore_set
                or not rxn_obj.thermo.get("is_thermo_calculated", False)
            ):
                new_constraints_for_stage2_base.append(
                    constr
                )  # Keep original if not slacked
                continue

            pos_slack_name, neg_slack_name = gibbs_slack_map.get(
                rxn_id, (f"POS_SLACK_GIBBS_{rxn_id}", f"NEG_SLACK_GIBBS_{rxn_id}")
            )
            if pos_slack_name not in existing_vars_in_stage2_base:
                new_vars_for_stage2_base.append(
                    OptimizationVariable(
                        name=pos_slack_name, lb=0, ub=max_slack_value, type="continuous"
                    )
                )
                existing_vars_in_stage2_base.add(pos_slack_name)
            if neg_slack_name not in existing_vars_in_stage2_base:
                new_vars_for_stage2_base.append(
                    OptimizationVariable(
                        name=neg_slack_name, lb=0, ub=max_slack_value, type="continuous"
                    )
                )
                existing_vars_in_stage2_base.add(neg_slack_name)

            z_pos_name = f"Z_POS_{rxn_id}"
            z_neg_name = f"Z_NEG_{rxn_id}"
            z_relax_vars_map[rxn_id] = (z_pos_name, z_neg_name)
            if z_pos_name not in existing_vars_in_stage2_base:
                new_vars_for_stage2_base.append(
                    OptimizationVariable(name=z_pos_name, type="binary")
                )
                existing_vars_in_stage2_base.add(z_pos_name)
            if z_neg_name not in existing_vars_in_stage2_base:
                new_vars_for_stage2_base.append(
                    OptimizationVariable(name=z_neg_name, type="binary")
                )
                existing_vars_in_stage2_base.add(z_neg_name)

            relaxed_expr = constr.expression.copy()
            relaxed_expr[pos_slack_name] = 1.0
            relaxed_expr[neg_slack_name] = -1.0
            new_constraints_for_stage2_base.append(
                OptimizationConstraint(
                    name=constr.name, expression=relaxed_expr, lb=0.0, ub=0.0
                )
            )
            # Directional gating: pos_slack > 0 ⇒ Z_POS = 1, neg_slack > 0 ⇒ Z_NEG = 1.
            new_constraints_for_stage2_base.append(
                OptimizationConstraint(
                    name=f"LINK_Z_POS_{rxn_id}",
                    expression={pos_slack_name: 1.0, z_pos_name: -max_slack_value},
                    ub=0.0,
                )
            )
            new_constraints_for_stage2_base.append(
                OptimizationConstraint(
                    name=f"LINK_Z_NEG_{rxn_id}",
                    expression={neg_slack_name: 1.0, z_neg_name: -max_slack_value},
                    ub=0.0,
                )
            )
            # Exclusion: at most one direction relaxed per reaction. This is
            # what kills the cancellation pattern.
            new_constraints_for_stage2_base.append(
                OptimizationConstraint(
                    name=f"EXCL_Z_{rxn_id}",
                    expression={z_pos_name: 1.0, z_neg_name: 1.0},
                    ub=1.0,
                )
            )

    if new_vars_for_stage2_base:
        base_problem_stage2.variables.extend(new_vars_for_stage2_base)
    base_problem_stage2.constraints = new_constraints_for_stage2_base

    # Add target objective flux constraints to the base_problem_stage2
    for obj_rxn_id, min_flux in target_objective_flux.items():
        if obj_rxn_id in original_thermo_model.reactions:
            base_problem_stage2.constraints.add(
                OptimizationConstraint(
                    name=f"TARGET_FLUX_STAGE2_{obj_rxn_id}",
                    expression={obj_rxn_id: 1.0},
                    lb=min_flux,
                )
            )

    # Add constraint on the sum of actual slacks for Stage 2
    total_slack_sum_expr_stage2: dict[str, float] = {}
    for rxn_id_slacked in gibbs_slack_map:  # Use keys from the map of actual slacks
        pos_s, neg_s = gibbs_slack_map[rxn_id_slacked]
        if pos_s in existing_vars_in_stage2_base:
            total_slack_sum_expr_stage2[pos_s] = 1.0
        if neg_s in existing_vars_in_stage2_base:
            total_slack_sum_expr_stage2[neg_s] = 1.0

    if total_slack_sum_expr_stage2:
        base_problem_stage2.constraints.add(
            OptimizationConstraint(
                name="CONSTRAINT_TOTAL_SLACK_SUM_STAGE2",
                expression=total_slack_sum_expr_stage2,
                ub=min_total_slack_sum_from_milp + slack_sum_tolerance_absolute,
                lb=min_total_slack_sum_from_milp
                - slack_sum_tolerance_absolute,  # Make it a tight band
            )
        )

    # Stage 2 objective: minimize the count of (directional) relaxations.
    # Under EXCL_Z, Z_POS_r + Z_NEG_r ≤ 1, so each relaxed reaction
    # contributes exactly 1 — the sum is the count of relaxed reactions
    # regardless of direction. Same semantic as the original min Σ Z_RELAX
    # but with the cancellation pattern structurally forbidden.
    objective_expr_stage2_iter: dict[str, float] = {}
    for z_pos_name, z_neg_name in z_relax_vars_map.values():
        objective_expr_stage2_iter[z_pos_name] = 1.0
        objective_expr_stage2_iter[z_neg_name] = 1.0
    if not objective_expr_stage2_iter:
        logger.warning(
            "AltRelax Stage 2: No directional Z_POS/Z_NEG variables for "
            "objective. Cannot find alternatives."
        )
        return []

    all_solutions_details: list[dict[str, Any]] = []
    all_integer_cuts: list[OptimizationConstraint] = []
    min_z_relax_count_found: float | None = None

    for iter_idx in range(max_alternatives):
        logger.info(
            f"--- Finding AltRelax Set #{len(all_solutions_details) + 1} (Stage 2 Iteration) ---"
        )

        # CRITICAL: copy indicator_constraints from the base problem too.
        # The base TFBA built by ProblemBuilder puts TD_FEAS_F (FU == 1 ⇒
        # DG <= 0) and TD_FEAS_B (BU == 1 ⇒ DG >= 0) on the
        # `indicator_constraints` list, NOT on the linear `constraints`
        # container. AbstractOptimizationProblem(...)'s constructor only
        # populates `indicator_constraints` if `indicator_constraints_init`
        # is passed; if you forget it, the iteration MILP will be missing
        # all directionality enforcement, so the solver can pick FU=1 with
        # DG ≫ 0 (or BU=1 with DG ≪ 0) — i.e. flow forward through a
        # thermodynamically-forbidden reaction. That makes Stage 2's
        # witnesses *infeasible-by-construction* in the rebuilt TFBA, even
        # though the MILP returns "optimal".
        iter_problem = AbstractOptimizationProblem(
            name=f"alt_relax_stage2_iter_{iter_idx}",
            variables_init=list(base_problem_stage2.variables),
            constraints_init=list(base_problem_stage2.constraints) + all_integer_cuts,
            indicator_constraints_init=list(
                base_problem_stage2.indicator_constraints
            ),
            objective=OptimizationObjective(
                expression=objective_expr_stage2_iter, direction="min"
            ),
        )

        # Pin Threads=4, Seed=42 on every Stage 2 alternative-enumeration
        # iteration — this is THE call site that exposed the local-vs-remote
        # discrepancy (12-core box: GLCS1 slack=309.294; 72-core box: 320.139,
        # same total). _deterministic_relax_config respects caller-supplied
        # configs but still pins Threads/Seed if the caller didn't.
        #
        # NOTE (2026-09-04): this comment previously said Threads=1. The code
        # has always set 4 (`gurobi_params.setdefault("Threads", 4)`), and the
        # function's own docstring says 4 with its rationale. Corrected here
        # because this comment is cited as evidence in docs/strata/.
        if iter_idx == 0:
            current_milp_config = _deterministic_relax_config(
                milp_config_first_call
            )
        else:
            current_milp_config = _deterministic_relax_config(
                milp_config_subsequent_calls
            )
        # ---------------------------------------------------------------------
        # SAFETY FIX: Explicitly deepcopy the solver params dict.
        # Pydantic's model_copy(deep=True) is leaking references to the inner dict.
        # ---------------------------------------------------------------------
        if current_milp_config.solver_specific_params is not None:
            current_milp_config.solver_specific_params = copy.deepcopy(
                current_milp_config.solver_specific_params
            )
        # ---------------------------------------------------------------------
        if iter_idx > 0 and min_z_relax_count_found is not None and current_milp_config:
            solver_name = solver_prototype.get_solver_name().lower()

            # Ensure solver_specific_params is properly initialized as a dict
            if (
                not hasattr(current_milp_config, "solver_specific_params")
                or current_milp_config.solver_specific_params is None
            ):
                current_milp_config.solver_specific_params = {}

            # Ensure it's a proper dict (Pydantic sometimes creates special field objects)
            if not isinstance(current_milp_config.solver_specific_params, dict):
                current_milp_config.solver_specific_params = {}

            # Safe direct assignment instead of setdefault
            if solver_name not in current_milp_config.solver_specific_params:
                current_milp_config.solver_specific_params[solver_name] = {}

            if solver_name == "gurobi":
                current_milp_config.solver_specific_params[solver_name][
                    "BestObjStop"
                ] = min_z_relax_count_found
            elif solver_name == "cplex":
                current_milp_config.solver_specific_params[solver_name][
                    "mip.tolerances.uppercutoff"
                ] = (min_z_relax_count_found + EPSILON)
                current_milp_config.solver_specific_params[solver_name][
                    "mip.limits.solutions"
                ] = 1

        iter_lp_dir = (
            output_dir_for_failed_problems / f"alt_relax_stage2_iter_{iter_idx}"
            if output_dir_for_failed_problems
            else None
        )
        if iter_lp_dir:
            iter_lp_dir.mkdir(parents=True, exist_ok=True)

        solution_milp_iter = solve_problem(
            iter_problem,
            solver_prototype,
            solver_config=current_milp_config,
            output_dir_for_failed=iter_lp_dir,
        )

        if (
            solution_milp_iter.status
            not in [
                "optimal",
                "objective_limit",
                "user_obj_limit",
                "time_limit_feasible",
                "suboptimal",
            ]
            or solution_milp_iter.objective_value is None
        ):
            logger.info(
                f"AltRelax Stage 2: No more solutions found (Status: {solution_milp_iter.status})."
            )
            break

        current_z_sum = solution_milp_iter.objective_value
        if min_z_relax_count_found is None:
            min_z_relax_count_found = current_z_sum
        elif current_z_sum > min_z_relax_count_found + 0.5:  # Found a worse solution
            logger.info(
                f"AltRelax Stage 2: Solution with Z_sum {current_z_sum:.0f} > min {min_z_relax_count_found:.0f}. Stopping."
            )
            break
        elif (
            abs(current_z_sum - min_z_relax_count_found) > 0.5
            and current_z_sum < min_z_relax_count_found
        ):  # New best
            min_z_relax_count_found = current_z_sum
            all_solutions_details, all_integer_cuts = [], []  # Reset
            logger.info(
                f"AltRelax Stage 2: New best Z_sum {min_z_relax_count_found:.0f}. Resetting alternatives."
            )

        if (
            abs(
                current_z_sum
                - (
                    min_z_relax_count_found
                    if min_z_relax_count_found is not None
                    else float("inf")
                )
            )
            < 0.5
        ):
            # Each slacked reaction has Z_POS and Z_NEG. With EXCL_Z at
            # most one is 1; both 0 means the reaction is not relaxed in
            # this alternative. Collect both directions for the integer cut
            # and de-duplicate to reaction IDs for reporting.
            z_vars_active_in_sol = [
                name
                for name, val in (solution_milp_iter.primals or {}).items()
                if (
                    name.startswith("Z_POS_") or name.startswith("Z_NEG_")
                )
                and val > 0.5
            ]

            def _strip_dir_prefix(name: str) -> str:
                if name.startswith("Z_POS_"):
                    return name[len("Z_POS_") :]
                if name.startswith("Z_NEG_"):
                    return name[len("Z_NEG_") :]
                return name

            relaxed_rxn_ids_this_sol = sorted(
                {_strip_dir_prefix(n) for n in z_vars_active_in_sol}
            )

            # ----------------------------------------------------------
            # STAGE 2.5: canonical slack distribution.
            #
            # Stage 2 minimises the COUNT of relaxed reactions (Σ Z_*)
            # and constrains the total slack only loosely
            # (S* − tol ≤ Σ slack ≤ S* + tol). Within those constraints
            # multiple slack vectors are equally optimal — same count,
            # same reaction identities, different magnitudes summing
            # anywhere in the tolerance band. Gurobi's parallel B&B
            # picks one such vertex arbitrarily, leading to the
            # local-vs-remote drift the user observed.
            #
            # Stage 2.5 collapses this degeneracy: with the Z_POS_/
            # Z_NEG_ binaries frozen at Stage 2's values, re-solve
            # with objective = min Σ (pos_slack + neg_slack). LP
            # simplex is deterministic, so the resulting slack vector
            # is the canonical "lightest" distribution that achieves
            # Stage 2's count and identities. This is the missing
            # third stage in the documented "min slack sum → min
            # count → enumerate alternatives" pipeline.
            # ----------------------------------------------------------
            canonical_solution = solution_milp_iter
            if total_slack_sum_expr_stage2:
                z_var_names_all = [
                    v.name
                    for v in base_problem_stage2.variables
                    if v.name.startswith("Z_POS_")
                    or v.name.startswith("Z_NEG_")
                ]
                z_fix_constraints: list[OptimizationConstraint] = []
                for z_name in z_var_names_all:
                    z_val = float((solution_milp_iter.primals or {}).get(z_name, 0.0))
                    z_int = float(round(z_val))
                    z_fix_constraints.append(
                        OptimizationConstraint(
                            name=f"FIX_{z_name}_iter{iter_idx}",
                            expression={z_name: 1.0},
                            lb=z_int,
                            ub=z_int,
                        )
                    )

                canonical_problem = AbstractOptimizationProblem(
                    name=f"alt_relax_stage2_5_iter_{iter_idx}",
                    variables_init=list(base_problem_stage2.variables),
                    constraints_init=(
                        list(base_problem_stage2.constraints)
                        + all_integer_cuts
                        + z_fix_constraints
                    ),
                    indicator_constraints_init=list(
                        base_problem_stage2.indicator_constraints
                    ),
                    objective=OptimizationObjective(
                        expression=total_slack_sum_expr_stage2,
                        direction="min",
                    ),
                )

                canonical_lp_dir = (
                    output_dir_for_failed_problems
                    / f"alt_relax_stage2_5_iter_{iter_idx}"
                    if output_dir_for_failed_problems
                    else None
                )
                if canonical_lp_dir:
                    canonical_lp_dir.mkdir(parents=True, exist_ok=True)

                # L2-norm canonicalisation: strictly convex objective
                # → unique optimum → bit-identical across machines. See
                # _solve_canonical_l2_qp docstring for the full rationale.
                canonical_attempt = _solve_canonical_l2_qp(
                    canonical_problem,
                    slack_var_names=list(total_slack_sum_expr_stage2.keys()),
                    solver_prototype=solver_prototype,
                    solver_config=current_milp_config,
                )

                if (
                    canonical_attempt.status
                    in (
                        "optimal",
                        "feasible",
                        "suboptimal",
                        "time_limit_feasible",
                    )
                    and canonical_attempt.primals is not None
                ):
                    original_total = sum(
                        (solution_milp_iter.primals or {}).get(s, 0.0)
                        for s in total_slack_sum_expr_stage2
                    )
                    canonical_total = sum(
                        canonical_attempt.primals.get(s, 0.0)
                        for s in total_slack_sum_expr_stage2
                    )
                    # L2 norm of slack vector — diagnostic value showing
                    # how "spread" the canonical distribution is. Lower
                    # L2 = more balanced.
                    canonical_l2 = sum(
                        canonical_attempt.primals.get(s, 0.0) ** 2
                        for s in total_slack_sum_expr_stage2
                    ) ** 0.5
                    logger.info(
                        "AltRelax Stage 2.5: L2-canonical slack distribution "
                        "(Σ slack: %.4f → %.4f, Stage 1 S* = %.4f; "
                        "‖slack‖₂ = %.4f).",
                        original_total,
                        canonical_total,
                        min_total_slack_sum_from_milp,
                        canonical_l2,
                    )
                    canonical_solution = canonical_attempt
                else:
                    logger.warning(
                        "AltRelax Stage 2.5: canonical LP failed "
                        "(status=%s); falling back to raw Stage 2 vertex "
                        "(reproducibility across machines NOT guaranteed "
                        "for this iteration).",
                        canonical_attempt.status,
                    )

            report_df = _generate_relaxation_report(
                original_thermo_model,
                canonical_solution,
                gibbs_slack_map,
                relaxation_mode,
                direct_mode_uncertainty_handling,  # Use gibbs_slack_map
            )
            # ... (Verification logic as before, using report_df) ...
            verified_growth = None
            if report_df is not None and not report_df.empty:
                temp_verify_model = original_thermo_model.copy()
                _apply_relaxation_df_to_model(
                    temp_verify_model, report_df, original_thermo_model
                )
                temp_verify_model._thermo_data_loaded = True
                temp_verify_model._thermo_problem_dirty = False
                temp_verify_model._solver_problem_dirty = True
                obj_verify_id = (
                    list(target_objective_flux.keys())[0]
                    if target_objective_flux
                    else None
                )
                if obj_verify_id:
                    temp_verify_model.objective = {obj_verify_id: 1.0}
                    temp_verify_model.objective_direction = "max"
                    verify_conf = (
                        milp_config_stage1_obj_solve
                        if milp_config_stage1_obj_solve
                        else DEFAULT_MILP_CONFIG.model_copy(deep=True)
                    )
                    verified_growth = get_model_objective_value_for_yield(
                        model_to_solve=temp_verify_model,
                        solver_prototype=solver_prototype,
                        problem_type="tfba",
                        objective_id=obj_verify_id,  # Explicitly pass the objective ID
                        objective_direction="max",  # Or whatever direction is appropriate
                        solver_config=verify_conf,  # CORRECTED: Pass as solver_config
                    )

            # Sum from the canonical (Stage 2.5) solution, not the raw Stage 2
            # vertex — this is the bound shift actually written to the relaxed
            # model, so the recorded number has to match it.
            total_actual_slack_sum = (
                sum(
                    canonical_solution.primals.get(s, 0.0)
                    for s in total_slack_sum_expr_stage2
                )
                if canonical_solution.primals and total_slack_sum_expr_stage2
                else None
            )
            relaxed_ids_sorted = sorted(relaxed_rxn_ids_this_sol)
            all_solutions_details.append(
                {
                    # Which relaxation semantics produced this entry. See
                    # RELAXATION_ALTERNATIVE_COMMON_KEYS.
                    "relaxation_kind": RELAXATION_KIND_PER_REACTION,
                    "slack_units": "kJ/mol",
                    "relaxed_reaction_ids": relaxed_ids_sorted,
                    # Empty by construction: this path has no shared basis, so
                    # there are no components to widen.
                    "relaxed_component_ids": [],
                    "total_slack_kj": total_actual_slack_sum,
                    "num_relaxed_reactions_z_vars": current_z_sum,
                    "relaxed_reaction_ids_z_vars": relaxed_ids_sorted,
                    "relaxation_details_df": report_df,
                    "verified_growth_of_relaxed_state": verified_growth,
                    "milp_solution_obj_z_sum": solution_milp_iter.objective_value,
                    "milp_total_actual_slack_sum": total_actual_slack_sum,
                }
            )
            # Per-alternative diagnostic line — bubbles into the live --verbose
            # log so the user can tell at a glance whether each alternative
            # actually makes TFBA feasible.
            verify_str = (
                f"{verified_growth:.4f}"
                if isinstance(verified_growth, (int, float))
                else str(verified_growth)
            )

            # Witness biomass flux value (sanity-check: target_flux >= 0.536
            # MUST be honored by the MILP). If this is < target, the
            # target_flux constraint isn't actually being enforced, which
            # would be a real bug in Stage 2 setup.
            witness_target_flux: float | None = None
            target_min_flux: float | None = None
            if target_objective_flux:
                target_rxn_id = next(iter(target_objective_flux.keys()))
                target_min_flux = float(target_objective_flux[target_rxn_id])
                if solution_milp_iter.primals:
                    witness_target_flux = solution_milp_iter.primals.get(target_rxn_id)

            witness_str = (
                f"{witness_target_flux:.4f}"
                if isinstance(witness_target_flux, (int, float))
                else str(witness_target_flux)
            )
            target_str = (
                f">= {target_min_flux:.4f}"
                if target_min_flux is not None
                else "(no target)"
            )

            logger.info(
                f"AltRelax Stage 2 alt #{len(all_solutions_details)}: "
                f"Z_sum={int(current_z_sum)}, "
                f"|relaxed_rxns|={len(relaxed_rxn_ids_this_sol)}, "
                f"witness_target_flux={witness_str} {target_str}, "
                f"verified_growth={verify_str}"
            )

            # Per-relaxed-reaction breakdown — exactly the data the user
            # needs to diagnose why a single-reaction relaxation isn't
            # making TFBA feasible. Goes to DEBUG so it doesn't drown the
            # log on large alternative counts; surfaces with --verbose +
            # appropriate logger level.
            if report_df is not None and not report_df.empty:
                logger.info(
                    f"  Relaxed reactions in alt #{len(all_solutions_details)}: "
                    f"{relaxed_rxn_ids_this_sol}"
                )
                for rxn_id, row in report_df.iterrows():
                    logger.info(
                        f"    {rxn_id}: "
                        f"orig_mean={float(row['dG_prime_o_r_orig_mean']):+.3f}, "
                        f"orig_unc={float(row['unc_orig']):.3f}, "
                        f"pos_slack={float(row['pos_slack_applied_gibbs']):.3f}, "
                        f"neg_slack={float(row['neg_slack_applied_gibbs']):.3f}, "
                        f"new_mean={float(row['dG_prime_o_r_new_mean']):+.3f}, "
                        f"new_unc={float(row['unc_new']):.3f}"
                    )

            # Sanity check: if the MILP's witness target-flux value is below
            # the constraint LB by more than a generous tolerance, the
            # constraint is NOT being honored — that's a real bug.
            if (
                target_min_flux is not None
                and isinstance(witness_target_flux, (int, float))
                and witness_target_flux < target_min_flux - 1e-3
            ):
                logger.critical(
                    f"  !! WITNESS VIOLATES TARGET_FLUX CONSTRAINT !! "
                    f"alt #{len(all_solutions_details)}: "
                    f"witness biomass = {witness_target_flux:.4f}, "
                    f"required >= {target_min_flux:.4f}. "
                    f"Either the constraint is being silently dropped or "
                    f"the variable name '{next(iter(target_objective_flux.keys()))}' "
                    f"doesn't match the actual MILP variable."
                )
            if not z_vars_active_in_sol and abs(current_z_sum) > EPSILON:
                logger.warning(
                    "AltRelax Stage 2: Z_sum > 0 but no Z_POS/Z_NEG vars "
                    "are 1. Cannot cut. Stopping."
                )
                break
            if not z_vars_active_in_sol and abs(current_z_sum) < EPSILON:
                logger.info(
                    "AltRelax Stage 2: Solution with 0 directional Z vars. "
                    "Only one such solution."
                )
                break
            if z_vars_active_in_sol:
                # Integer cut: forbid the same set of (direction, reaction)
                # picks from being chosen again. Summing all active Z vars
                # and bounding by (count - 1) means at least one of them
                # must flip in subsequent solutions. Note: this allows the
                # same reaction to appear with the OPPOSITE direction in a
                # later alternative (Z_POS vs Z_NEG are distinct vars), so
                # alternatives can revisit a reaction with reversed
                # interpretation if that yields a feasible witness.
                all_integer_cuts.append(
                    OptimizationConstraint(
                        name=f"ALT_RELAX_CUT_S2_{len(all_integer_cuts)}",
                        expression=dict.fromkeys(z_vars_active_in_sol, 1.0),
                        ub=float(len(z_vars_active_in_sol) - 1),
                    )
                )

    # ------------------------------------------------------------------
    # Enumeration summary: how many alternatives are individually viable?
    # If the count of alternatives whose `verified_growth_of_relaxed_state`
    # is None or <= EPSILON equals the total, then NONE of the relaxations
    # actually produces a feasible TFBA — there is a structural mismatch
    # between the relaxation MILP and the rebuilt TFBA. That's the single
    # most common failure mode of "applied successfully then infeasible".
    # ------------------------------------------------------------------
    n_total = len(all_solutions_details)
    n_none = sum(
        1
        for s in all_solutions_details
        if s.get("verified_growth_of_relaxed_state") is None
    )
    n_zero = sum(
        1
        for s in all_solutions_details
        if isinstance(s.get("verified_growth_of_relaxed_state"), (int, float))
        and abs(s["verified_growth_of_relaxed_state"]) < EPSILON
    )
    n_positive = n_total - n_none - n_zero
    logger.info(
        f"AltRelax enumeration summary: {n_total} alternatives. "
        f"verified_growth: positive={n_positive}, zero={n_zero}, "
        f"None/infeasible={n_none}."
    )
    if n_positive == 0 and n_total > 0:
        logger.warning(
            "AltRelax: NONE of the enumerated alternatives produced a "
            "TFBA-feasible relaxed model in single-witness verification. "
            "Applying them via 'all_relaxations' aggregation is unlikely to "
            "yield a feasible model either; consider switching the "
            "application strategy to 'first_solution' or investigating the "
            "DGSTD widening (BIGM_DG * 1.5 in Stage 2 vs BIGM_DG * 10 cap "
            "in the rebuilt TFBA)."
        )

    return all_solutions_details


def apply_relaxation_solution_to_model(
    thermo_model_to_modify: "ThermoModel",
    all_relaxation_alternatives: list[dict[str, Any]],
    strategy: ThermoRelaxationApplicationStrategy,
    model_snapshot_before_relaxation: "ThermoModel",
    specific_index: int = 0,
) -> bool:
    if not all_relaxation_alternatives:
        logger.warning("No relaxation alternatives provided.")
        return False

    df_to_apply: pd.DataFrame | None = None

    if strategy == "first_solution":
        df_to_apply = all_relaxation_alternatives[0].get("relaxation_details_df")
        logger.info("Applying first relaxation solution.")

    elif strategy == "specific_index":
        if 0 <= specific_index < len(all_relaxation_alternatives):
            df_to_apply = all_relaxation_alternatives[specific_index].get(
                "relaxation_details_df"
            )
            logger.info(f"Applying relaxation at index {specific_index}.")
        else:
            logger.error(
                f"Invalid specific_index {specific_index}. Applying first if available."
            )
            df_to_apply = (
                all_relaxation_alternatives[0].get("relaxation_details_df")
                if all_relaxation_alternatives
                else None
            )

    elif strategy == "all_relaxations":
        logger.info("Applying 'all_relaxations' strategy.")
        aggregated_relax_params: dict[str, list[tuple[float, float]]] = {}

        for alt_sol in all_relaxation_alternatives:
            df_current_alt = alt_sol.get("relaxation_details_df")
            if df_current_alt is not None and not df_current_alt.empty:
                for rxn_id, row_data in df_current_alt.iterrows():
                    mean_val = row_data.get("dG_prime_o_r_new_mean")
                    unc_val = row_data.get("unc_new")
                    if pd.notna(mean_val) and pd.notna(unc_val):
                        aggregated_relax_params.setdefault(str(rxn_id), []).append(
                            (float(mean_val), float(unc_val))
                        )

        if not aggregated_relax_params:
            logger.warning("No valid relaxation data for 'all_relaxations'.")
            return False

        combined_df_data: dict[str, dict[str, Any]] = {}
        for rxn_id, mean_unc_list in aggregated_relax_params.items():
            if not mean_unc_list:
                continue

            all_lbs = [m - u for m, u in mean_unc_list]
            all_ubs = [m + u for m, u in mean_unc_list]
            min_overall_lb = min(all_lbs)
            max_overall_ub = max(all_ubs)
            combined_mean = (min_overall_lb + max_overall_ub) / 2.0
            combined_unc = (max_overall_ub - min_overall_lb) / 2.0

            original_mean_report, original_unc_report = BIGM_DG, BIGM_DG
            try:
                orig_rxn_thermo = model_snapshot_before_relaxation.reactions.get_by_id(
                    rxn_id
                ).thermo
                original_mean_report = orig_rxn_thermo.get("dG_prime_o_r", BIGM_DG)
                original_unc_report = orig_rxn_thermo.get("dG_prime_o_r_unc", BIGM_DG)
            except KeyError:
                logger.warning(
                    f"Reaction {rxn_id} not in snapshot for original dG values."
                )

            combined_df_data[rxn_id] = {
                "dG_prime_o_r_orig_mean": original_mean_report,
                "unc_orig": original_unc_report,
                "pos_slack_applied_gibbs": "N/A (combined)",
                "neg_slack_applied_gibbs": "N/A (combined)",
                "dgstd_val_in_slack_sol": "N/A (combined)",
                "dG_prime_o_r_new_mean": combined_mean,
                "unc_new": combined_unc,
                "dgr_change": combined_mean
                - (
                    original_mean_report
                    if original_mean_report != BIGM_DG
                    else combined_mean
                ),
            }

        if combined_df_data:
            df_to_apply = pd.DataFrame.from_dict(combined_df_data, orient="index")
            report_columns = [
                "dG_prime_o_r_orig_mean",
                "unc_orig",
                "pos_slack_applied_gibbs",
                "neg_slack_applied_gibbs",
                "dgstd_val_in_slack_sol",
                "dG_prime_o_r_new_mean",
                "unc_new",
                "dgr_change",
            ]
            for col in report_columns:
                if col not in df_to_apply.columns:
                    df_to_apply[col] = pd.NA
            df_to_apply = df_to_apply[report_columns]
        else:
            logger.warning("After aggregation for 'all_relaxations', no data to apply.")
            return False

    else:
        logger.error(f"Unknown relaxation strategy: {strategy}.")
        return False

    if df_to_apply is not None and not df_to_apply.empty:
        # Apply the relaxations
        _apply_relaxation_df_to_model(
            thermo_model_to_modify, df_to_apply, model_snapshot_before_relaxation
        )

        # CRITICAL: Set the model state to prevent relaxations from being overwritten
        # We've already applied the relaxations, so we don't want prepare_thermo_data()
        # to recalculate and overwrite them
        thermo_model_to_modify._thermo_data_loaded = True
        thermo_model_to_modify._thermo_problem_dirty = (
            False  # Prevent thermo recalculation
        )
        thermo_model_to_modify._solver_problem_dirty = (
            True  # Still need to rebuild solver problem
        )

        logger.info(
            f"Successfully applied thermo relaxation (strategy: {strategy}). "
            f"Model marked as thermo_data_loaded=True, thermo_problem_dirty=False "
            f"to preserve relaxations."
        )
        return True
    logger.warning(f"Chosen strategy '{strategy}' yielded no applicable data.")
    return False


# =============================================================================
# Relaxation under a shared (correlated) ΔG'° uncertainty basis
# =============================================================================
#
# The scalar relaxation above buys feasibility by inflating a per-reaction σ
# (``dG_prime_o_r_unc``) and writing it back onto the reaction. Under a shared
# basis there is no per-reaction σ to inflate: DGSTD_j is tied to the shared
# deviates by ``DGSTD_j = μ_j + Σ_k U[j,k] z_k`` and its width is a consequence,
# not a parameter. Inflating the σ that nothing reads would silently do nothing.
#
# The chosen semantics widen the deviates themselves::
#
#     z_k ∈ [−ci − s_k, +ci + s_k],   s_k ≥ 0,   minimise Σ_k s_k
#
# which stays inside the covariance model: it says "component k of the
# group-contribution estimate is off by more than ci σ", which is a statement
# about the estimate rather than about one reaction.
#
# The accepted cost, stated plainly: **relaxing one reaction relaxes every
# reaction that touches component k.** A widened component is not attributable
# to a single reaction, so the relaxation cannot be reported as "these three
# reactions were relaxed". What is reported instead is which components were
# widened, by how much, and which reactions they reach.
#
# Two rows per component and two per reaction make it linear:
#
#   WIDEN_HI/LO   |z_k| ≤ ci + s_k
#   CCBOX_HI/LO   |DGSTD_j − μ_j| ≤ ci·σ_j + Σ_k |U[j,k]| s_k
#
# The second is needed because the DGSTD column carries its own ±ci·σ box: it is
# the reaction's exact marginal interval and is what keeps the box formulation
# from ever being *wider* than the independent one. Widening it by
# ``Σ_k |U[j,k]| s_k`` is the tightest linear bound on how far the widened
# components can actually move that reaction, and it is exactly ±ci·σ_j again
# when every s_k is 0.
#
# Alternative enumeration (the Stage 2 / Stage 2.5 machinery above) is
# deliberately NOT reproduced here. Its purpose is to offer a modeller a choice
# between equally-minimal *sets of reactions* to relax; a set of shared
# components has no such interpretation, and presenting one would invite exactly
# the per-reaction attribution this formulation cannot support.
#
# MEASURED LIMIT, and it bites. A reaction whose correlated σ is exactly 0 has a
# zero row in U, so no value of z moves it — this relaxation cannot touch it at
# any budget. On iML1515 that is 429 of 1741 thermo-constrained reactions, and
# every one of them is a transport reaction: the chemistry cancels across the
# membrane, leaving Δ_r G'° equal to the membrane-potential term, which this
# engine treats as an exact constant. Feasibility resolution on iML1515 / M9
# fails for exactly that reason (the IIS is COBALT2tpp, cobalt uptake for
# biomass), and it still fails with the membrane-potential sign corrected. The
# fix is not more slack: it is a third shared block for the potential term —
# one column per compartment pair, weight ``F · σ_ΔΨ · transported charge`` —
# which has the same shape as the transform block and preserves the loop law.
# ``unrelaxable_reactions`` below reports the affected set when a relaxation
# comes back infeasible.


def _cc_relaxation_problem(
    model: "ThermoModel",
    target_objective_flux: dict[str, float] | None,
    max_slack_value: float,
):
    """Build the widened TFBA problem and the objective ``min Σ s_k``."""
    from stoika.optim import (
        OptimizationConstraint,
        OptimizationObjective,
        OptimizationVariable,
        ProblemBuilder,
    )
    from stoika.optim.problem_builder import CC_Z_PREFIX

    basis = model.cc_uncertainty_basis
    builder = ProblemBuilder()
    ci_factor = builder._resolve_ci_factor(model)

    structure = model.copy()
    structure.id = f"{model.id}_cc_relax_struct"
    structure._thermo_data_loaded = True
    structure._thermo_problem_dirty = False
    structure._preserve_thermo_during_build = True
    # Build at the FULLY-widened width and then tighten back with rows, rather
    # than building tight and widening columns afterwards. The difference is not
    # cosmetic: the builder derives each DG_ column's bounds and each TD_FEAS
    # big-M from the DGSTD box, and *skips* a TD_FEAS row entirely when the DG
    # bound already implies it. Widening DGSTD after the fact leaves those
    # derived bounds pinned to the unrelaxed width, so the widening cannot
    # reach the GIBBS row and the relaxation returns infeasible — measured, as a
    # 9-constraint IIS on iML1515 / m9_closed. Building wide keeps DG, the
    # big-Ms and the skip decisions mutually consistent; the two row families
    # below then reproduce the unrelaxed feasible set exactly at s = 0.
    structure.cc_component_slack = {k: max_slack_value for k in range(basis.k)}
    problem = builder.build_tfba_problem(structure)

    z_by_name = {v.name: v for v in problem.variables if v.name.startswith(CC_Z_PREFIX)}
    if not z_by_name:
        msg = (
            f"{model.id} has a correlated ΔG'° basis but the built problem has "
            "no shared deviates; nothing to widen."
        )
        raise ThermodynamicRelaxationError(msg)

    objective_terms: dict[str, float] = {}
    for k in range(basis.k):
        z_name = f"{CC_Z_PREFIX}{k}"
        s_name = f"{CC_SLACK_PREFIX}{k}"
        # z_k already carries ±(ci + max_slack) from the wide build; the two
        # rows below tighten it back to ±(ci + s_k).
        problem.variables.add(
            OptimizationVariable(
                name=s_name, lb=0.0, ub=max_slack_value, type="continuous"
            )
        )
        problem.constraints.add(
            OptimizationConstraint(
                name=f"{CC_WIDEN_HI_PREFIX}{k}",
                expression={z_name: 1.0, s_name: -1.0},
                ub=ci_factor,
            )
        )
        problem.constraints.add(
            OptimizationConstraint(
                name=f"{CC_WIDEN_LO_PREFIX}{k}",
                expression={z_name: -1.0, s_name: -1.0},
                ub=ci_factor,
            )
        )
        objective_terms[s_name] = 1.0

    # Tighten each DGSTD column back from the wide build to its own marginal box
    # plus exactly what the widened components can add:
    #     |DGSTD_j - mu_j| <= ci*sigma_j + Sum_k |U[j,k]| s_k
    # The column bounds stay wide; these rows are what binds.
    index = basis.index()
    ci_sigma = ci_factor * basis.sigma
    dgstd_names = {v.name for v in problem.variables if v.name.startswith("DGSTD_")}
    for rxn_id, row in index.items():
        name = f"DGSTD_{rxn_id}"
        if name not in dgstd_names:
            continue
        mu = float(model.reactions.get_by_id(rxn_id).thermo.get("dG_prime_o_r", 0.0))
        half = float(ci_sigma[row])
        hi_expr: dict[str, float] = {name: 1.0}
        lo_expr: dict[str, float] = {name: -1.0}
        u_row = basis.U[row]
        for k in range(basis.k):
            coeff = abs(float(u_row[k]))
            if coeff > 1e-12:
                hi_expr[f"{CC_SLACK_PREFIX}{k}"] = -coeff
                lo_expr[f"{CC_SLACK_PREFIX}{k}"] = -coeff
        problem.constraints.add(
            OptimizationConstraint(
                name=f"{CC_BOX_HI_PREFIX}{rxn_id}", expression=hi_expr, ub=mu + half
            )
        )
        problem.constraints.add(
            OptimizationConstraint(
                name=f"{CC_BOX_LO_PREFIX}{rxn_id}", expression=lo_expr, ub=half - mu
            )
        )

    if target_objective_flux:
        for obj_rxn_id, min_flux in target_objective_flux.items():
            if obj_rxn_id in model.reactions:
                problem.constraints.add(
                    OptimizationConstraint(
                        name=f"TARGET_FLUX_{obj_rxn_id}",
                        expression={obj_rxn_id: 1.0},
                        lb=min_flux,
                    )
                )

    problem.objective = OptimizationObjective(
        expression=objective_terms,
        direction="min",
        name="minimize_cc_component_widening",
    )
    return problem, ci_factor


class ThermodynamicRelaxationError(RuntimeError):
    """The correlated relaxation could not be posed or solved."""


def unrelaxable_reactions(basis) -> list[str]:
    """Reactions no component widening can move: those with a zero row in ``U``.

    Their correlated σ is exactly 0 — every Component-Contribution direction,
    residual column and transform column cancelled — so ``DGSTD_j`` is pinned to
    ``mu_j`` for every value of ``z``. That is a faithful statement of what the
    covariance model knows, and it is also the hard limit of this relaxation: a
    reaction here can only be relaxed by putting whatever *does* set its
    Δ_r G'° (in practice the membrane-potential term) inside the uncertainty
    model.
    """
    import numpy as np

    if basis is None or basis.n_reactions == 0:
        return []
    zero_rows = np.flatnonzero(np.asarray(basis.sigma) <= 1e-12)
    return [basis.reaction_ids[i] for i in zero_rows]


def relax_cc_component_bounds(
    model: "ThermoModel",
    solver_prototype: "SolverInterface",
    target_objective_flux: dict[str, float] | None = None,
    *,
    max_slack_value: float | None = None,
    solver_config: SolverConfig | None = None,
    output_dir_for_failed_problems: Path | None = None,
) -> dict[str, Any]:
    """``min Σ s_k`` subject to ``|z_k| ≤ ci + s_k`` and TFBA feasibility.

    Returns a report dict; ``component_slack`` is what
    :func:`apply_cc_component_relaxation_to_model` applies. The model is not
    modified here.
    """
    from stoika.analysis.utils import solve_problem
    from stoika.optim.problem_builder import CC_Z_PREFIX

    basis = getattr(model, "cc_uncertainty_basis", None)
    if basis is None or basis.k == 0:
        msg = (
            f"{model.id} carries no shared ΔG'° uncertainty basis; use "
            "relax_dg_prime_o_r for the scalar path."
        )
        raise ThermodynamicRelaxationError(msg)

    # A component deviate is standardised, so a widening of 5 means "five σ
    # beyond the 1.96σ envelope". Anything past that is not a relaxation, it is
    # an admission that the estimate is unusable. It also caps how wide the
    # relaxation problem is built, so it costs big-M conditioning to raise.
    if max_slack_value is None:
        max_slack_value = 5.0

    problem, ci_factor = _cc_relaxation_problem(
        model, target_objective_flux, float(max_slack_value)
    )

    out_dir = None
    if output_dir_for_failed_problems:
        out_dir = Path(output_dir_for_failed_problems)
        out_dir.mkdir(parents=True, exist_ok=True)

    solver = type(solver_prototype)()
    solver.model_name = f"cc_component_relax_{model.id}"
    solution = solve_problem(
        problem,
        solver,
        solver_config=_deterministic_relax_config(solver_config),
        output_dir_for_failed=out_dir,
    )

    report: dict[str, Any] = {
        "status": solution.status,
        "objective_value": solution.objective_value,
        "ci_factor": ci_factor,
        "k": basis.k,
        "max_slack_value": float(max_slack_value),
        "component_slack": {},
        "component_reach": {},
        "n_reactions_reached": 0,
        "total_widening_kj": 0.0,
    }
    if solution.status not in (
        "optimal",
        "suboptimal",
        "time_limit_feasible",
        "objective_limit",
        "user_obj_limit",
    ) or not solution.primals:
        logger.error(
            "Correlated ΔG'° relaxation did not solve (status=%s).", solution.status
        )
        stuck = unrelaxable_reactions(basis)
        report["unrelaxable_reactions"] = stuck
        report["n_unrelaxable_reactions"] = len(stuck)
        if stuck:
            logger.error(
                "Widening the shared components cannot move %d of %d "
                "thermo-constrained reactions at all: their correlated σ is "
                "exactly 0, so their row of U is the zero vector and no value "
                "of z changes their Δ_r G'°. These are reactions whose "
                "chemistry cancels — typically one species crossing a membrane "
                "— leaving Δ_r G'° equal to the membrane-potential term, which "
                "this engine treats as exact. Examples: %s. If the "
                "infeasibility involves one of them, no amount of slack inside "
                "the covariance model can resolve it: the membrane-potential "
                "term has to enter the uncertainty model instead.",
                len(stuck),
                basis.n_reactions,
                ", ".join(stuck[:8]),
            )
        return report

    slack = {}
    for k in range(basis.k):
        val = float(solution.primals.get(f"{CC_SLACK_PREFIX}{k}", 0.0))
        if val > EPSILON:
            slack[k] = val
    report["component_slack"] = slack
    if not slack:
        logger.info(
            "Correlated ΔG'° relaxation: no component needed widening — the "
            "model was already feasible at the target flux."
        )
        return report

    # Which reactions a widened component reaches, and by how much each one's
    # bracket grows. This is the honest reporting unit: the relaxation is
    # coupled and cannot be attributed to a single reaction.
    import numpy as np

    reach: dict[str, list[str]] = {}
    widening = np.zeros(basis.n_reactions, dtype=float)
    for k, s_k in slack.items():
        col = np.abs(basis.U[:, k])
        widening += col * s_k
        touched = [
            basis.reaction_ids[i] for i in np.flatnonzero(col > 1e-9)
        ]
        reach[f"{CC_Z_PREFIX}{k}"] = touched
    report["component_reach"] = {k: len(v) for k, v in reach.items()}
    report["reactions_reached"] = sorted({r for v in reach.values() for r in v})
    report["n_reactions_reached"] = len(report["reactions_reached"])
    report["total_widening_kj"] = float(widening.sum())
    report["max_widening_kj"] = float(widening.max())
    logger.info(
        "Correlated ΔG'° relaxation: %d of %d components widened, Σ s_k = "
        "%.4f σ, reaching %d reactions for a total bracket widening of "
        "%.2f kJ/mol (max %.2f on one reaction).",
        len(slack),
        basis.k,
        sum(slack.values()),
        report["n_reactions_reached"],
        report["total_widening_kj"],
        report["max_widening_kj"],
    )
    return report


def apply_cc_component_relaxation_to_model(
    model: "ThermoModel", report: dict[str, Any]
) -> bool:
    """Persist ``component_slack`` onto the model so the next build widens ``z``.

    Nothing per-reaction is written. That is the point: under a shared basis the
    reaction's σ is not a parameter, so there is nothing per-reaction to change,
    and writing one would be the silent-no-effect bug this replaces.
    """
    slack = report.get("component_slack") or {}
    if not slack:
        return False
    model.cc_component_slack = {int(k): float(v) for k, v in slack.items()}
    model._thermo_data_loaded = True
    model._thermo_problem_dirty = False
    model._preserve_thermo_during_build = True
    model._solver_problem_dirty = True
    logger.info(
        "Applied correlated ΔG'° relaxation: %d shared components widened.",
        len(model.cc_component_slack),
    )
    return True
