# src/stoika/analysis/medium_augmentation.py

"""
Biological Significance of Exchange Consideration Modes:

1. ALL_EXCHANGES (default):
   - Traditional approach considering both uptake and secretion capabilities
   - Optimal when you want to find minimal sets of exchange reactions that can be
     active in either direction to support growth
   - Biologically relevant for general medium design where direction flexibility is desired

2. UPTAKES_ONLY:
   - Focus exclusively on nutrient uptake capabilities
   - Identifies minimal sets of nutrients that must be available for uptake to support growth
   - Biologically relevant for:
     * Studying nutritional requirements and auxotrophy
     * Designing minimal growth media
     * Understanding metabolic dependencies and substrate utilization
     * Industrial bioprocesses where substrate costs are critical

3. SECRETIONS_ONLY:
   - Focus exclusively on metabolite secretion/efflux capabilities
   - Identifies minimal sets of products that must be secreted to support growth
   - Biologically relevant for:
     * Studying metabolic bottlenecks and toxic accumulation
     * Designing bioprocesses for product formation
     * Understanding overflow metabolism and byproduct formation
     * Metabolic engineering for production optimization

Key Implementation Details:

- Binary variables created per consideration mode:
  * ALL_EXCHANGES: Y_ACTIVE_{rxn_id} linked to both forward and reverse flux variables
  * UPTAKES_ONLY: Y_UPTAKE_{rxn_id} linked only to reverse flux variables
  * SECRETIONS_ONLY: Y_SECRETION_{rxn_id} linked only to forward flux variables

- Constraints ensure binary activation when corresponding flux direction is used:
  * Forward flux (secretion): flux_fwd ≤ M × Y_binary
  * Reverse flux (uptake): flux_rev ≤ M × Y_binary

- Objective minimizes sum of binary variables, finding smallest sets in each mode
"""

from enum import Enum
import logging
import math
from pathlib import Path
import re
import sys
from typing import TYPE_CHECKING, Any, Literal

# Keep only very basic or TYPE_CHECKING imports at the top level
from stoika.solvers.config import (  # This is likely safe as it's mostly data classes
    DEFAULT_MILP_CONFIG,
    SolverConfig,
)
from stoika.utils.numerics import BIGM, EPSILON

if TYPE_CHECKING:
    from stoika.core.thermo_model import ThermoModel

    # For type hints in signatures if not using string literals
    from stoika.solvers import SolverInterface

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

MediumApplicationStrategy = Literal["first_solution", "union_of_needs"]


class ExchangeAugmentationMode(Enum):
    """Modes for considering exchange reactions in medium augmentation."""

    ALL_EXCHANGES = (
        "all_exchanges"  # Consider both forward and reverse (current behavior)
    )
    UPTAKES_ONLY = "uptakes_only"  # Consider only reverse (uptake) directions
    SECRETIONS_ONLY = "secretions_only"  # Consider only forward (secretion) directions


def find_alternative_minimal_medium_sets(
    thermo_model_base_state: "ThermoModel",
    biomass_rxn_id: str,
    experimental_growth_rate: float,
    candidate_reactions: set[str],
    default_uptake_bound: float,
    default_secretion_bound: float,
    solver_prototype: "SolverInterface",
    milp_config_first_call: SolverConfig | None,
    milp_config_subsequent_calls: SolverConfig | None,
    max_alternatives: int,
    output_dir_for_failed_lp: Path,
    exchange_augmentation_mode: ExchangeAugmentationMode = ExchangeAugmentationMode.ALL_EXCHANGES,
    max_yield_target: bool | None = False,
    yield_denominator_reaction_set: str | None = None,
) -> list[list[dict[str, Any]]]:
    """
    Find alternative minimal medium sets with configurable exchange consideration.

    Args:
        thermo_model_base_state: Base thermodynamic model
        biomass_rxn_id: Biomass reaction identifier
        experimental_growth_rate: Target growth rate to achieve
        candidate_reactions: Set of candidate exchange reactions to consider
        default_uptake_bound: Default uptake bound for opened reactions
        default_secretion_bound: Default secretion bound for opened reactions
        solver_prototype: Solver interface for optimization
        milp_config_first_call: MILP solver config for first optimization
        milp_config_subsequent_calls: MILP solver config for subsequent calls
        max_alternatives: Maximum number of alternatives to find
        output_dir_for_failed_lp: Directory to save failed LP files
        exchange_augmentation_mode: Mode for considering exchange reaction directions

    Returns:
        List of alternative medium augmentation solutions

    """
    from stoika.analysis.utils import solve_problem
    from stoika.optim import (
        AbstractOptimizationProblem,
        OptimizationConstraint,
        OptimizationObjective,
        OptimizationVariable,
        ProblemBuilder,
    )

    logger.info(
        f"Finding up to {max_alternatives} alternative minimal medium augmentations for growth >= {experimental_growth_rate:.4f}..."
    )

    # --- Base Problem Setup --- (Same as before)
    temp_model_for_milp_base = thermo_model_base_state.copy()
    # ... (set wide bounds for candidates in temp_model_for_milp_base) ...
    for rxn_id_candidate in candidate_reactions:
        if rxn_id_candidate in temp_model_for_milp_base.reactions:
            rxn_obj = temp_model_for_milp_base.reactions.get_by_id(rxn_id_candidate)
            rxn_obj.lower_bound = default_uptake_bound
            rxn_obj.upper_bound = default_secretion_bound
    temp_model_for_milp_base._solver_problem_dirty = True
    temp_model_for_milp_base.objective = {biomass_rxn_id: 1.0}
    temp_model_for_milp_base.objective_direction = "max"

    builder = ProblemBuilder()
    base_milp_problem_structure: AbstractOptimizationProblem = (
        builder.build_fba_problem(temp_model_for_milp_base)
    )
    base_milp_problem_structure.constraints.add(  # MODIFIED: .append to .add
        OptimizationConstraint(
            name="MIN_EXPERIMENTAL_GROWTH_MILP_ALT",
            expression={biomass_rxn_id: 1.0},
            lb=experimental_growth_rate - EPSILON,
        )
    )
    y_active_vars_for_objective: list[str] = []
    y_active_to_rxn_id_map: dict[str, str] = {}

    for rxn_id in candidate_reactions:
        if rxn_id not in temp_model_for_milp_base.reactions:
            continue

        original_rxn_obj = temp_model_for_milp_base.reactions.get_by_id(rxn_id)
        f_var_name, r_var_name = (
            original_rxn_obj.forward_variable_name,
            original_rxn_obj.reverse_variable_name,
        )

        f_var_obj = next(
            (v for v in base_milp_problem_structure.variables if v.name == f_var_name),
            None,
        )
        r_var_obj = next(
            (v for v in base_milp_problem_structure.variables if v.name == r_var_name),
            None,
        )

        if not f_var_obj or not r_var_obj:
            continue

        safe_id = re.sub(r"[^a-zA-Z0-9_]", "_", rxn_id)

        # Create binary variables and constraints based on consideration mode
        if exchange_augmentation_mode == ExchangeAugmentationMode.ALL_EXCHANGES:
            # Original behavior: consider both directions with single binary variable
            y_active_var_name = f"Y_ACTIVE_{safe_id}"
            y_active_to_rxn_id_map[y_active_var_name] = rxn_id
            y_active_vars_for_objective.append(y_active_var_name)

            if not any(
                v.name == y_active_var_name
                for v in base_milp_problem_structure.variables
            ):
                base_milp_problem_structure.variables.add(
                    OptimizationVariable(name=y_active_var_name, type="binary")
                )

            # Link both forward and reverse to the single binary variable
            m_fwd = f_var_obj.ub if abs(f_var_obj.ub) > EPSILON else BIGM
            m_rev = r_var_obj.ub if abs(r_var_obj.ub) > EPSILON else BIGM

            base_milp_problem_structure.constraints.add(
                OptimizationConstraint(
                    name=f"LINK_ACTIVE_FWD_{safe_id}",
                    expression={f_var_name: 1.0, y_active_var_name: -m_fwd},
                    ub=0.0,
                )
            )
            base_milp_problem_structure.constraints.add(
                OptimizationConstraint(
                    name=f"LINK_ACTIVE_REV_{safe_id}",
                    expression={r_var_name: 1.0, y_active_var_name: -m_rev},
                    ub=0.0,
                )
            )

        elif exchange_augmentation_mode == ExchangeAugmentationMode.UPTAKES_ONLY:
            # Consider only reverse direction (uptake)
            y_uptake_var_name = f"Y_UPTAKE_{safe_id}"
            y_active_to_rxn_id_map[y_uptake_var_name] = f"{rxn_id}"
            y_active_vars_for_objective.append(y_uptake_var_name)

            if not any(
                v.name == y_uptake_var_name
                for v in base_milp_problem_structure.variables
            ):
                base_milp_problem_structure.variables.add(
                    OptimizationVariable(name=y_uptake_var_name, type="binary")
                )

            # Link only reverse direction to binary variable
            m_rev = r_var_obj.ub if abs(r_var_obj.ub) > EPSILON else BIGM

            base_milp_problem_structure.constraints.add(
                OptimizationConstraint(
                    name=f"LINK_UPTAKE_{safe_id}",
                    expression={r_var_name: 1.0, y_uptake_var_name: -m_rev},
                    ub=0.0,
                )
            )

        elif exchange_augmentation_mode == ExchangeAugmentationMode.SECRETIONS_ONLY:
            # Consider only forward direction (secretion)
            y_secretion_var_name = f"Y_SECRETION_{safe_id}"
            y_active_to_rxn_id_map[y_secretion_var_name] = f"{rxn_id}"
            y_active_vars_for_objective.append(y_secretion_var_name)

            if not any(
                v.name == y_secretion_var_name
                for v in base_milp_problem_structure.variables
            ):
                base_milp_problem_structure.variables.add(
                    OptimizationVariable(name=y_secretion_var_name, type="binary")
                )

            # Link only forward direction to binary variable
            m_fwd = f_var_obj.ub if abs(f_var_obj.ub) > EPSILON else BIGM

            base_milp_problem_structure.constraints.add(
                OptimizationConstraint(
                    name=f"LINK_SECRETION_{safe_id}",
                    expression={f_var_name: 1.0, y_secretion_var_name: -m_fwd},
                    ub=0.0,
                )
            )

    if not y_active_vars_for_objective:
        return []

    # --- End Base Problem Setup ---

    # >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    # NEW: Optional yield-denominator tightening step for low-yield regime
    # When max_yield_target is True, find the most-negative feasible sum of the
    # specified exchange(s), then round it "slightly less" toward zero, and
    # impose it as an additional constraint for the subsequent enumeration.
    # <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

    if max_yield_target:
        if not yield_denominator_reaction_set:
            logger.warning(
                "max_yield_target=True but yield_denominator_reaction_set is None/empty. "
                "Skipping yield tightening."
            )
        else:
            # --- Robust normalization: accept str or iterable of ids ---
            if isinstance(yield_denominator_reaction_set, str):
                raw_tokens = re.split(r"[,\s]+", yield_denominator_reaction_set.strip())
                denom_rxn_ids = [t for t in raw_tokens if t]
            elif isinstance(yield_denominator_reaction_set, (list, tuple, set)):
                denom_rxn_ids = [
                    str(x) for x in yield_denominator_reaction_set if str(x)
                ]
            else:
                logger.warning(
                    f"Unsupported type for yield_denominator_reaction_set: "
                    f"{type(yield_denominator_reaction_set)}. Skipping yield tightening."
                )
                denom_rxn_ids = []

            # Keep only reactions present in the model; deduplicate but keep order
            seen = set()
            denom_rxn_ids = [
                r
                for r in denom_rxn_ids
                if (r in temp_model_for_milp_base.reactions)
                and (not (r in seen or seen.add(r)))
            ]

            if not denom_rxn_ids:
                logger.warning(
                    "No valid reactions found in yield_denominator_reaction_set. "
                    "Skipping yield tightening."
                )
            else:
                # Build an LP to minimize the sum of *net* fluxes of the denominator set.
                # (Uptakes are negative; minimizing the sum maximizes total uptake magnitude.)
                denom_min_obj = OptimizationObjective(
                    expression=dict.fromkeys(denom_rxn_ids, 1.0),
                    direction="min",
                    name="min_sum_yield_denominator",
                )

                denom_problem = AbstractOptimizationProblem(
                    name="yield_denominator_min_problem",
                    variables_init=list(base_milp_problem_structure.variables),
                    constraints_init=list(base_milp_problem_structure.constraints),
                    objective=denom_min_obj,
                )

                denom_solution = solve_problem(
                    denom_problem,
                    solver_prototype,
                    solver_config=(
                        milp_config_first_call
                        if milp_config_first_call
                        else DEFAULT_MILP_CONFIG.model_copy(deep=True)
                    ),
                    output_dir_for_failed=(
                        output_dir_for_failed_lp / "yield_denom_min"
                    ),
                )

                if (
                    denom_solution.status
                    not in [
                        "optimal",
                        "objective_limit",
                        "user_obj_limit",
                        "time_limit_feasible",
                        "suboptimal",
                    ]
                    or denom_solution.objective_value is None
                ):
                    logger.warning(
                        f"Yield-denominator minimization infeasible or failed "
                        f"(Status: {denom_solution.status}). Skipping yield tightening."
                    )
                else:
                    # Objective value is the minimal (most negative) sum
                    v_min_sum = float(denom_solution.objective_value)

                    # Round "slightly less" toward zero to keep feasibility robust.
                    # For negative v_min_sum, move it up (less negative) by rounding toward zero
                    # and adding a tiny positive buffer.
                    def round_toward_zero_with_buffer(
                        x: float, decimals: int = 3, buf: float = 1e-6
                    ) -> float:
                        factor = 10**decimals
                        if x < 0:
                            return math.ceil(x * factor) / factor + buf
                        return math.floor(x * factor) / factor - buf

                    v_cap = round_toward_zero_with_buffer(
                        v_min_sum, decimals=3, buf=1e-6
                    )

                    # Impose the cap as an *upper bound* on the sum of the denominator reactions:
                    # sum_j v_j <= v_cap   (remember v_cap is negative or near zero)
                    base_milp_problem_structure.constraints.add(
                        OptimizationConstraint(
                            name="MAX_YIELD_DENOM_CAP",
                            expression=dict.fromkeys(denom_rxn_ids, 1.0),
                            ub=v_cap,
                        )
                    )
                    logger.info(
                        f"Applied low-yield cap on denominator reactions: "
                        f"sum(v[{denom_rxn_ids}]) <= {v_cap:.6f} "
                        f"(raw min={v_min_sum:.6f})."
                    )

    # --- Continue with enumeration as before ---

    all_found_alternative_sets: list[list[dict[str, Any]]] = []
    all_integer_cuts: list[OptimizationConstraint] = []
    min_reactions_count_found: float | None = None

    for iter_idx in range(max_alternatives):
        logger.info(
            f"--- Finding Alternative Augmentation Set #{len(all_found_alternative_sets) + 1} ---"
        )

        iter_problem_objective = OptimizationObjective(
            expression=dict.fromkeys(y_active_vars_for_objective, 1.0),
            direction="min",
            name=f"minimize_active_iter_{iter_idx}",
        )
        iter_problem = AbstractOptimizationProblem(
            name=f"alt_medium_aug_iter{iter_idx}",
            variables_init=list(base_milp_problem_structure.variables),
            constraints_init=list(base_milp_problem_structure.constraints)
            + all_integer_cuts,
            objective=iter_problem_objective,
        )

        current_milp_config: SolverConfig
        if iter_idx == 0:
            current_milp_config = (
                milp_config_first_call
                if milp_config_first_call
                else DEFAULT_MILP_CONFIG.model_copy(deep=True)
            )
            # For the first call, we want the true optimum, so no BestObjStop or SolutionLimit.
        else:  # Subsequent calls
            current_milp_config = (
                milp_config_subsequent_calls
                if milp_config_subsequent_calls
                else DEFAULT_MILP_CONFIG.model_copy(deep=True)
            )
            # Ensure subsequent calls are configured for speed and finding same-level optima
            current_milp_config.time_limit_sec = min(
                current_milp_config.time_limit_sec or 300, 120
            )  # Example: shorter time limit

            if min_reactions_count_found is not None:
                solver_name_check = solver_prototype.get_solver_name().lower()
                # Ensure solver_specific_params exists and is a dict for the solver
                if (
                    solver_name_check not in current_milp_config.solver_specific_params
                    or not isinstance(
                        current_milp_config.solver_specific_params.get(
                            solver_name_check
                        ),
                        dict,
                    )
                ):
                    current_milp_config.solver_specific_params[solver_name_check] = {}

                if solver_name_check == "gurobi":
                    # Stop if obj <= min_reactions_count_found (for minimization)
                    # This helps find solutions with the same optimal value quickly.
                    current_milp_config.solver_specific_params[solver_name_check][
                        "BestObjStop"
                    ] = min_reactions_count_found + EPSILON
                    current_milp_config.solver_specific_params[
                        solver_name_check
                    ].setdefault("MIPFocus", 1)  # Focus on feasibility
                    # SolutionLimit=1 is implicitly handled by breaking after one good solution and adding a cut.
                    # If we wanted Gurobi to pool multiple alternatives for this objective, we'd adjust Pool parameters.
                elif solver_name_check == "cplex":
                    # For minimization, we want solutions with objective = min_reactions_count_found
                    # Lower cutoff: don't explore solutions with objective > min_reactions_count_found
                    current_milp_config.solver_specific_params[solver_name_check][
                        "mip.tolerances.lowercutoff"
                    ] = min_reactions_count_found - EPSILON
                    # Upper cutoff: don't explore solutions with objective < min_reactions_count_found (this is strict)
                    current_milp_config.solver_specific_params[solver_name_check][
                        "mip.tolerances.uppercutoff"
                    ] = min_reactions_count_found + EPSILON
                    # mip.limits.solutions = 1 can be used if we want to stop after the first alternative matching the criteria.
                    current_milp_config.solver_specific_params[
                        solver_name_check
                    ].setdefault("mip.emphasis.mip", 1)  # Feasibility

        solution = solve_problem(
            iter_problem,
            solver_prototype,
            solver_config=current_milp_config,
            output_dir_for_failed=(output_dir_for_failed_lp / f"alt_iter_{iter_idx}"),
        )

        if (
            solution.status
            not in [
                "optimal",
                "objective_limit",
                "user_obj_limit",
                "time_limit_feasible",
                "suboptimal",
            ]
            or solution.objective_value is None
        ):
            logger.info(
                f"No more feasible/optimal augmentation solutions found (Status: {solution.status})."
            )
            break

        current_obj_val = solution.objective_value

        if min_reactions_count_found is None:  # First feasible solution
            min_reactions_count_found = current_obj_val
            logger.info(
                f"First minimal augmentation set found with {min_reactions_count_found:.0f} active reactions."
            )
        elif current_obj_val > min_reactions_count_found + 0.5:
            logger.info(
                f"Found solution with {current_obj_val:.0f} active reactions, "
                f"worse than current minimum ({min_reactions_count_found:.0f}). Stopping."
            )
            break
        elif (
            abs(current_obj_val - min_reactions_count_found) > 0.5
            and current_obj_val < min_reactions_count_found
        ):
            logger.info(
                f"Found new, better augmentation set with {current_obj_val:.0f} (was {min_reactions_count_found:.0f}). Resetting."
            )
            min_reactions_count_found = current_obj_val
            all_found_alternative_sets = []
            all_integer_cuts = []

        # Process and store this valid solution (if it matches min_reactions_count_found)
        if (
            abs(
                current_obj_val
                - (
                    min_reactions_count_found
                    if min_reactions_count_found is not None
                    else float("inf")
                )
            )
            < EPSILON
        ):
            current_solution_active_reactions_info: list[dict[str, Any]] = []
            s_one_y_active_vars_for_cut: list[str] = []
            if solution.primals:
                for y_var_name in y_active_vars_for_objective:
                    val = solution.primals.get(y_var_name, 0.0)
                    if val > 0.5:
                        s_one_y_active_vars_for_cut.append(y_var_name)
                        original_rxn_id = y_active_to_rxn_id_map.get(y_var_name)
                        if original_rxn_id:
                            net_flux = solution.primals.get(original_rxn_id, 0.0)
                            f_flux_name_lookup = (
                                temp_model_for_milp_base.reactions.get_by_id(
                                    original_rxn_id
                                ).forward_variable_name
                            )
                            r_flux_name_lookup = (
                                temp_model_for_milp_base.reactions.get_by_id(
                                    original_rxn_id
                                ).reverse_variable_name
                            )
                            f_flux = solution.primals.get(f_flux_name_lookup, 0.0)
                            r_flux = solution.primals.get(r_flux_name_lookup, 0.0)
                            current_solution_active_reactions_info.append(
                                {
                                    "rxn_id": original_rxn_id,
                                    "net_flux": net_flux,
                                    "fwd_flux": f_flux,
                                    "rev_flux": r_flux,
                                }
                            )

            if (
                not current_solution_active_reactions_info
                and abs(current_obj_val) < EPSILON
            ):
                logger.info(
                    "Found feasible solution with 0 candidate reactions active."
                )
            elif (
                not current_solution_active_reactions_info and current_obj_val > EPSILON
            ):
                logger.warning(
                    "MILP objective > 0 but no Y_ACTIVE vars are 1. Inconsistent solution. Skipping cut."
                )
                if not s_one_y_active_vars_for_cut:
                    break  # Can't proceed if no vars for cut

            all_found_alternative_sets.append(current_solution_active_reactions_info)
            active_rxn_ids_str = [
                r["rxn_id"] for r in current_solution_active_reactions_info
            ]
            logger.info(
                f"Found Alternative Augmentation Set #{len(all_found_alternative_sets)}: "
                f"{len(current_solution_active_reactions_info)} reactions active ({active_rxn_ids_str}) "
                f"with MILP obj value: {current_obj_val:.0f}"
            )

            if not s_one_y_active_vars_for_cut and abs(current_obj_val) > EPSILON:
                logger.warning(
                    "No Y_ACTIVE vars are 1 to form integer cut, but objective > 0. Stopping."
                )
                break
            if not s_one_y_active_vars_for_cut and abs(current_obj_val) < EPSILON:
                logger.info(
                    "Solution with 0 active Y_OPEN variables found. This is the only such solution of this type."
                )
                break

            # Standard integer cut (No-good cut / solution exclusion cut)
            # Sum_{j in S1} Y_j <= |S1| - 1  (where S1 are Y_j=1 in current solution)
            cut_expr: dict[str, float] = dict.fromkeys(s_one_y_active_vars_for_cut, 1.0)
            cut_rhs = float(len(s_one_y_active_vars_for_cut) - 1)

            all_integer_cuts.append(
                OptimizationConstraint(
                    name=f"AUG_ALT_CUT_{len(all_integer_cuts)}",
                    expression=cut_expr,
                    ub=cut_rhs,
                )
            )
            logger.debug(
                f"Added integer cut (Sum Y_active_in_S1 <= {cut_rhs}): {s_one_y_active_vars_for_cut}"
            )
        else:
            # This solution was worse than the best found so far, and BestObjStop/Cutoffs didn't prevent it.
            # This might happen if the solver finds a feasible solution quickly that meets an older BestObjStop
            # before current integer cuts fully restrict it to only better or equal solutions.
            # The check `elif current_obj_val > min_reactions_count_found + EPSILON:` should handle this.
            logger.debug(
                f"Solution objective {current_obj_val:.0f} did not match current minimum {min_reactions_count_found:.0f}. Not storing or cutting."
            )

    return all_found_alternative_sets


def apply_medium_augmentation_from_alternatives(
    thermo_model_to_augment: "ThermoModel",
    candidate_reactions: set[str],
    alternative_augmentations: list[list[dict[str, Any]]],
    application_strategy: MediumApplicationStrategy,
    default_uptake_bound: float,
    default_secretion_bound: float,
    exchange_augmentation_mode: ExchangeAugmentationMode = ExchangeAugmentationMode.ALL_EXCHANGES,  # <--- NEW ARGUMENT
):
    """
    Applies a chosen augmentation strategy to the thermo_model based on found alternatives.
    Modifies thermo_model_to_augment IN-PLACE.
    """
    if not alternative_augmentations:
        logger.info("No augmentation alternatives provided. Model not modified.")
        return

    logger.info(
        f"Resetting bounds of {len(candidate_reactions)} candidate reactions "
        f"according to mode '{exchange_augmentation_mode.value}' "
        f"before applying strategy: {application_strategy}."
    )

    # --- 1. Intelligent Reset based on Mode ---
    for rxn_id_candidate in candidate_reactions:
        if rxn_id_candidate in thermo_model_to_augment.reactions:
            rxn_obj = thermo_model_to_augment.reactions.get_by_id(rxn_id_candidate)

            # If ALL_EXCHANGES: Close everything (standard behavior)
            if exchange_augmentation_mode == ExchangeAugmentationMode.ALL_EXCHANGES:
                rxn_obj.lower_bound = 0.0
                rxn_obj.upper_bound = 0.0

            # If UPTAKES_ONLY: Only close the uptake (LB), leave secretion (UB) alone
            elif exchange_augmentation_mode == ExchangeAugmentationMode.UPTAKES_ONLY:
                rxn_obj.lower_bound = 0.0

            # If SECRETIONS_ONLY: Only close the secretion (UB), leave uptake (LB) alone
            elif exchange_augmentation_mode == ExchangeAugmentationMode.SECRETIONS_ONLY:
                rxn_obj.upper_bound = 0.0

    # This dictionary will store the final bounds to be applied for each reaction
    # Key: rxn_id, Value: {"lb": float, "ub": float}
    final_bounds_to_apply: dict[str, dict[str, float]] = {}

    if application_strategy == "first_solution":
        if alternative_augmentations:
            first_solution_active_rxns = alternative_augmentations[0]
            for active_info in first_solution_active_rxns:
                rxn_id = active_info["rxn_id"]
                net_flux = active_info["net_flux"]

                current_lb, current_ub = 0.0, 0.0
                if net_flux < -EPSILON:  # Needs uptake
                    current_lb = default_uptake_bound
                    current_ub = 0.0
                elif net_flux > EPSILON:  # Needs secretion
                    current_lb = 0.0
                    current_ub = default_secretion_bound
                else:
                    current_lb = default_uptake_bound
                    current_ub = default_secretion_bound
                final_bounds_to_apply[rxn_id] = {"lb": current_lb, "ub": current_ub}
            logger.info(
                f"Applying 'first_solution'. {len(final_bounds_to_apply)} reactions will have their bounds set."
            )
        else:
            logger.warning("'first_solution' strategy chosen, but no solutions found.")

    elif application_strategy == "union_of_needs":
        rxn_needs: dict[str, dict[str, bool]] = {}

        for sol_set in alternative_augmentations:
            for active_info in sol_set:
                rxn_id = active_info["rxn_id"]
                net_flux = active_info["net_flux"]

                if rxn_id not in rxn_needs:
                    rxn_needs[rxn_id] = {
                        "needs_uptake": False,
                        "needs_secretion": False,
                        "active_near_zero": False,
                    }

                if net_flux < -EPSILON:
                    rxn_needs[rxn_id]["needs_uptake"] = True
                elif net_flux > EPSILON:
                    rxn_needs[rxn_id]["needs_secretion"] = True
                else:
                    rxn_needs[rxn_id]["active_near_zero"] = True

        for rxn_id, needs in rxn_needs.items():
            lb, ub = 0.0, 0.0
            if needs["needs_uptake"] and needs["needs_secretion"]:
                lb = default_uptake_bound
                ub = default_secretion_bound
            elif needs["needs_uptake"]:
                lb = default_uptake_bound
                ub = 0.0
            elif needs["needs_secretion"]:
                lb = 0.0
                ub = default_secretion_bound
            elif needs["active_near_zero"]:
                lb = default_uptake_bound
                ub = default_secretion_bound

            final_bounds_to_apply[rxn_id] = {"lb": lb, "ub": ub}
        logger.info(
            f"Applying 'union_of_needs'. {len(final_bounds_to_apply)} reactions will have their bounds set."
        )
    else:
        logger.error(f"Unknown application_strategy: {application_strategy}.")
        return

    # --- 2. Intelligent Apply based on Mode ---
    for rxn_id, bounds_dict in final_bounds_to_apply.items():
        if rxn_id in thermo_model_to_augment.reactions:
            rxn_obj = thermo_model_to_augment.reactions.get_by_id(rxn_id)

            # Apply bounds according to mode
            if exchange_augmentation_mode == ExchangeAugmentationMode.ALL_EXCHANGES:
                rxn_obj.lower_bound = bounds_dict["lb"]
                rxn_obj.upper_bound = bounds_dict["ub"]

            elif exchange_augmentation_mode == ExchangeAugmentationMode.UPTAKES_ONLY:
                # Only apply the calculated Lower Bound. Keep Upper Bound as is.
                rxn_obj.lower_bound = bounds_dict["lb"]

            elif exchange_augmentation_mode == ExchangeAugmentationMode.SECRETIONS_ONLY:
                # Only apply the calculated Upper Bound. Keep Lower Bound as is.
                rxn_obj.upper_bound = bounds_dict["ub"]

            logger.info(
                f"Final bounds for {rxn_id}: [{rxn_obj.lower_bound:.3g}, {rxn_obj.upper_bound:.3g}] "
                f"(Strategy: {application_strategy}, Mode: {exchange_augmentation_mode.value})"
            )

    if final_bounds_to_apply:
        thermo_model_to_augment._solver_problem_dirty = True
