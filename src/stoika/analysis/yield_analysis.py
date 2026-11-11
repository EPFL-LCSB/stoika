# src/stoika/analysis/yield_analysis.py
"""
Functions related to yield calculations and constraining models based on yield.
"""

import logging
from typing import TYPE_CHECKING, Optional, List

# Import non-core modules directly
# REMOVE: from stoika.solvers import SolverInterface
from stoika.solvers.config import (  # This is generally safe
    DEFAULT_MILP_CONFIG,
    SolverConfig,
)
from stoika.utils.numerics import EPSILON

if TYPE_CHECKING:
    # For static type analysis only
    from stoika.core.base_metabolic_model import BaseMetabolicModel
    from stoika.optim import AbstractOptimizationProblem, OptimizationConstraint

    # Add SolverInterface here for type hinting in signatures
    from stoika.solvers import SolverInterface

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


def get_model_objective_value_for_yield(
    model_to_solve: "BaseMetabolicModel",
    solver_prototype: "SolverInterface",  # Use string literal or TYPE_CHECKING import
    problem_type: str = "fba",
    objective_id: Optional[str] = None,
    objective_direction: str = "max",
    solver_config: Optional[SolverConfig] = None,
) -> Optional[float]:
    """Helper to solve a model and get its objective value."""
    from stoika.core.base_metabolic_model import BaseMetabolicModel
    from stoika.core.thermo_model import ThermoModel
    from stoika.optim import ProblemBuilder, AbstractOptimizationProblem

    active_solver_config = solver_config
    if active_solver_config is None:
        # ``problem_type`` toggles thermodynamics, not integrality. The
        # default biomass-objective evaluation built here has no DiME /
        # witness binaries, so the LP-tier DEFAULT_MILP_CONFIG is correct for the
        # FBA branch and the lenient DEFAULT_MILP_CONFIG is fine for the
        # TFBA branch (whose builder may add directionality binaries).
        prefer_milp_fallback = problem_type == "tfba"
        active_solver_config = (
            DEFAULT_MILP_CONFIG if prefer_milp_fallback else DEFAULT_MILP_CONFIG
        )

    builder = ProblemBuilder()
    original_obj_expr = model_to_solve.objective
    original_obj_dir = model_to_solve.objective_direction

    if objective_id:
        model_to_solve.objective = objective_id
        model_to_solve.objective_direction = objective_direction

    opt_problem: AbstractOptimizationProblem
    if problem_type == "fba":
        if not isinstance(model_to_solve, (BaseMetabolicModel, ThermoModel)):
            logger.error("FBA requires a BaseMetabolicModel or ThermoModel.")
            if objective_id:
                model_to_solve.objective = original_obj_expr
                model_to_solve.objective_direction = original_obj_dir
            return None
        opt_problem = builder.build_fba_problem(model_to_solve)
    elif problem_type == "tfba":
        if not isinstance(model_to_solve, ThermoModel):
            logger.error("TFBA requires a ThermoModel.")
            if objective_id:
                model_to_solve.objective = original_obj_expr
                model_to_solve.objective_direction = original_obj_dir
            return None
        if (
            model_to_solve._thermo_problem_dirty
            or not model_to_solve._thermo_data_loaded
        ):
            logger.warning(
                f"ThermoModel {model_to_solve.id} thermo data not prepared/dirty. Preparing now."
            )
            thermo_db_units = getattr(model_to_solve, "thermo_db_units", "kj/mol")
            model_to_solve.prepare_thermo_data(assume_input_dgf_units=thermo_db_units)
        opt_problem = builder.build_tfba_problem(model_to_solve)
    else:
        logger.error(
            f"Unknown problem_type for get_model_objective_value: {problem_type}"
        )
        if objective_id:
            model_to_solve.objective = original_obj_expr
            model_to_solve.objective_direction = original_obj_dir
        return None

    if objective_id:
        model_to_solve.objective = original_obj_expr
        model_to_solve.objective_direction = original_obj_dir

    solver = type(solver_prototype)()
    solver.build_problem_from_abstract(opt_problem, config=active_solver_config)
    solution = solver.optimize()

    if solution.status == "optimal" and solution.objective_value is not None:
        return solution.objective_value
    logger.warning(
        f"{problem_type.upper()} solve for objective check failed. Status: {solution.status}, Obj: {solution.objective_value}"
    )
    return None


def generate_yield_constraints(
    model: "BaseMetabolicModel",
    solver_prototype: "SolverInterface",  # Use string literal or TYPE_CHECKING import
    biomass_reaction_id: str,
    substrate_reaction_id: str,
    substrate_uptake_rate: float,
    target_yield_fraction: float,
    yield_variability_percent: float = 1.0,
    problem_type: str = "tfba",
    solver_config_for_max_biomass: Optional[SolverConfig] = None,
) -> tuple[Optional[List["OptimizationConstraint"]], Optional[float]]:
    """
    Calculates the maximum biomass yield on a given substrate and generates
    constraints to fix the model's yield to a target fraction of this maximum.
    """
    from stoika.optim import OptimizationConstraint

    if not (0 < target_yield_fraction <= 1.0):
        msg = "target_yield_fraction must be between 0 (exclusive) and 1.0 (inclusive)."
        raise ValueError(msg)
    if yield_variability_percent < 0:
        msg = "yield_variability_percent must be non-negative."
        raise ValueError(msg)
    if substrate_uptake_rate >= 0:
        logger.warning(
            f"Substrate uptake rate {substrate_uptake_rate} for {substrate_reaction_id} is non-negative. "
            "Ensure this is intended. Yield calculations assume uptake (negative flux)."
        )

    try:
        substrate_rxn = model.reactions.get_by_id(substrate_reaction_id)
        original_sub_lb = substrate_rxn.lower_bound
        original_sub_ub = substrate_rxn.upper_bound
    except KeyError:
        logger.exception(
            f"Substrate reaction '{substrate_reaction_id}' not found in model."
        )
        return None, None

    substrate_rxn.lower_bound = substrate_uptake_rate
    substrate_rxn.upper_bound = substrate_uptake_rate
    model._solver_problem_dirty = True

    logger.info(
        f"Calculating max biomass for yield with {substrate_reaction_id} fixed at {substrate_uptake_rate}."
    )
    max_biomass_flux = get_model_objective_value_for_yield(
        model_to_solve=model,
        solver_prototype=solver_prototype,
        problem_type=problem_type,
        objective_id=biomass_reaction_id,
        objective_direction="max",
        solver_config=solver_config_for_max_biomass,
    )

    substrate_rxn.lower_bound = original_sub_lb
    substrate_rxn.upper_bound = original_sub_ub
    model._solver_problem_dirty = True

    if max_biomass_flux is None or max_biomass_flux < EPSILON:
        logger.error(
            f"Could not determine max biomass for yield calculation (value: {max_biomass_flux}) or it's non-positive. "
            f"Ensure the model is feasible for growth with substrate uptake fixed at {substrate_uptake_rate}."
        )
        return None, None

    if abs(substrate_uptake_rate) < EPSILON:
        logger.error("Substrate uptake rate is zero, cannot calculate yield.")
        return None, None

    max_yield = max_biomass_flux / abs(substrate_uptake_rate)
    logger.info(
        f"Max biomass flux: {max_biomass_flux:.4f}, Max yield on {substrate_reaction_id}: {max_yield:.4f}"
    )

    actual_target_yield_center = target_yield_fraction * max_yield
    yield_window_absolute_half_width = (yield_variability_percent / 100.0) * max_yield

    min_abs_yield = actual_target_yield_center - yield_window_absolute_half_width
    max_abs_yield = actual_target_yield_center + yield_window_absolute_half_width

    min_abs_yield = max(EPSILON / 1000, min_abs_yield)
    if min_abs_yield >= max_abs_yield - (EPSILON / 1000):
        logger.warning(
            f"Yield window too narrow or inverted (min_abs_yield={min_abs_yield}, max_abs_yield={max_abs_yield}). Widening slightly."
        )
        max_abs_yield = min_abs_yield + (EPSILON / 500)

    logger.info(
        f"Targeting yield fraction: {target_yield_fraction * 100:.1f}%, "
        f"Actual target yield center: {actual_target_yield_center:.4f}. "
        f"Variability: +/-{yield_variability_percent:.2f}% (abs window: {yield_window_absolute_half_width:.4f}). "
        f"Resulting yield range (absolute): [{min_abs_yield:.4f}, {max_abs_yield:.4f}]"
    )

    yield_constraints: List[OptimizationConstraint] = [
        OptimizationConstraint(
            name="yield_lower_bound_constr",
            expression={
                biomass_reaction_id: 1.0,
                substrate_reaction_id: min_abs_yield,
            },
            lb=0.0,
        ),
        OptimizationConstraint(
            name="yield_upper_bound_constr",
            expression={
                biomass_reaction_id: 1.0,
                substrate_reaction_id: max_abs_yield,
            },
            ub=0.0,
        ),
    ]
    logger.info("Yield constraints formulated.")
    return yield_constraints, max_yield
