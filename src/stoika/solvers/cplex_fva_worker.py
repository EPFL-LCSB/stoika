# src/stoika/solvers/cplex_fva_worker.py
import logging
from typing import Any

try:
    import cplex  # type: ignore

    CPLEX_WORKER_AVAILABLE = True
except ImportError:
    CPLEX_WORKER_AVAILABLE = False
    cplex = None  # type: ignore

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


DEFAULT_FVA_SOLVER_PARAMS_CPLEX: dict[str, Any] = {
    "simplex.tolerances.optimality": 1e-9,  # Example, adjust as needed
    "simplex.tolerances.feasibility": 1e-9,
    # "preprocessing.presolve": 0, # 0=off, 1=on (default)
    # "threads": 1, # Let CPLEX decide or set to 1 for worker
}


def _cplex_fva_worker_task(
    reaction_id_to_optimize: str,
    direction: str,  # "min" or "max"
    model_filepath: str,  # LP or MPS
    solver_params: dict[str, Any] | None = None,
) -> float | None:
    if not CPLEX_WORKER_AVAILABLE:
        logger.error("[FVA Worker] CPLEX not available in this worker process.")
        return None

    current_solver_params = DEFAULT_FVA_SOLVER_PARAMS_CPLEX.copy()
    if solver_params:
        current_solver_params.update(solver_params)

    try:
        prob = cplex.Cplex()  # type: ignore
        prob.set_log_stream(None)
        prob.set_error_stream(None)
        prob.set_warning_stream(None)
        prob.set_results_stream(None)

        for param_name, param_value in current_solver_params.items():
            try:
                # CPLEX parameters are nested, e.g., "simplex.tolerances.optimality"
                param_path = param_name.split(".")
                param_obj = prob.parameters
                for p_item in param_path[:-1]:
                    param_obj = getattr(param_obj, p_item)
                getattr(param_obj, param_path[-1]).set(param_value)
            except (cplex.exceptions.CplexError, AttributeError):  # type: ignore
                logger.warning(
                    f"[FVA Worker] Could not set CPLEX parameter {param_name}={param_value}."
                )

        prob.read(model_filepath)

        # CPLEX variable names might be different if not explicitly named "R_AB" etc.
        # Assuming they are named by reaction_id as per our convention.
        # If LP file uses generic names (x1, x2), mapping is needed.
        # Let's assume variables are named correctly in the LP/MPS file.
        try:
            obj_var_idx = prob.variables.get_indices(reaction_id_to_optimize)
        except cplex.exceptions.CplexError:  # type: ignore
            logger.exception(
                f"[FVA Worker] Variable '{reaction_id_to_optimize}' not found in CPLEX model "
                f"read from {model_filepath}"
            )
            return None

        # Clear existing objective coefficients
        num_vars = prob.variables.get_num()
        prob.objective.set_linear([(i, 0.0) for i in range(num_vars)])

        prob.objective.set_linear(obj_var_idx, 1.0)
        if direction == "max":
            prob.objective.set_sense(prob.objective.sense.maximize)
        else:
            prob.objective.set_sense(prob.objective.sense.minimize)

        prob.solve()
        status = prob.solution.get_status()
        status_string = prob.solution.get_status_string()  # For logging

        # CPLEX Statuses indicating a usable solution for FVA (for MILPs)
        # 1: optimal (for LP, but can appear if problem relaxed to LP)
        # 101: MIP optimal
        # 102: MIP optimal within tolerance
        # 107: MIP time limit, feasible solution found
        # 105: MIP aborted, feasible solution found
        # For FVA, any feasible solution that gives an objective value is usually acceptable.
        # If you need strictly proven optimal for min/max, then only 1, 101, 102.

        # Let's be more inclusive for FVA, as long as an objective value is available.
        # Check if a solution exists first
        if prob.solution.get_solution_type() != prob.solution.type.none:
            # Check specific statuses that are generally good for FVA
            if (
                status
                in [
                    prob.solution.status.optimal,  # LP optimal
                    prob.solution.status.MIP_optimal,  # MIP optimal
                    prob.solution.status.MIP_time_limit_feasible,  # Feasible solution found before time limit
                    prob.solution.status.MIP_abort_feasible,  # Feasible solution found before abort
                    prob.solution.status.optimal_tolerance,  # LP optimal within tolerance
                    # Potentially add cplex.callbacks.SolutionStatus.optimal_solution (1)
                    # and cplex.callbacks.SolutionStatus.feasible_solution (2) if needed,
                    # though prob.solution.status should cover these.
                ]
            ):
                return prob.solution.get_objective_value()
            if (
                status
                in [  # Cases where it's solved but not to optimality, but might still have a value
                    prob.solution.status.MIP_feasible,  # Generic feasible for MIP
                ]
                and prob.solution.is_primal_feasible()
            ):  # Double check if primal feasible
                # For FVA, if it's just feasible, the objective value is still a valid bound.
                logger.debug(
                    f"[FVA Worker] CPLEX for {reaction_id_to_optimize} ({direction}) "
                    f"found a feasible (but not proven optimal) solution. Status: {status_string} ({status}). Using objective value."
                )
                return prob.solution.get_objective_value()

            # Log other non-successful but non-error statuses
            logger.warning(
                f"[FVA Worker] CPLEX optimization for {reaction_id_to_optimize} ({direction}) "
                f"finished with non-optimal/non-error status: {status_string} ({status}). "
                f"Model file: {model_filepath}"
            )
            return None  # Treat other non-optimal as None for FVA

        # If no solution type, it means solve failed to produce one (e.g. infeasible/unbounded before values are populated)
        if status in [
            prob.solution.status.infeasible,
            prob.solution.status.unbounded,
            prob.solution.status.infeasible_or_unbounded,
            prob.solution.status.MIP_infeasible,
            prob.solution.status.MIP_unbounded,
            prob.solution.status.MIP_infeasible_or_unbounded,
        ]:
            logger.debug(
                f"[FVA Worker] CPLEX problem for {reaction_id_to_optimize} ({direction}) "
                f"is {status_string} ({status}). Model file: {model_filepath}"
            )
            return None  # Infeasible or Unbounded for this specific FVA subproblem
        # Other statuses where no solution value would be meaningful
        logger.warning(
            f"[FVA Worker] CPLEX optimization for {reaction_id_to_optimize} ({direction}) "
            f"did not find a usable solution. Status: {status_string} ({status}). "
            f"Model file: {model_filepath}"
        )
        return None
    except Exception as e:
        logger.error(
            f"[FVA Worker] CPLEX worker error for {reaction_id_to_optimize}({direction}): {e}",
            exc_info=True,
        )
        return None


def _cplex_minmax_fva_worker_task(
    reaction_id_to_optimize: str,
    model_filepath: str,
    solver_params: dict[str, Any] | None = None,
) -> tuple[float | None, float | None]:
    """Solve ``min v_i`` AND ``max v_i`` in a single CPLEX worker process.

    Mirrors the Gurobi minmax worker. CPLEX's primal/dual simplex
    automatically warms-starts from the previous basis when only the
    objective sense changes, so the second solve is typically much faster
    than the first.
    """
    if not CPLEX_WORKER_AVAILABLE:
        logger.error("[minmax FVA Worker] CPLEX not available in this worker process.")
        return None, None

    current_solver_params = DEFAULT_FVA_SOLVER_PARAMS_CPLEX.copy()
    if solver_params:
        current_solver_params.update(solver_params)

    try:
        prob = cplex.Cplex()  # type: ignore
        prob.set_log_stream(None)
        prob.set_error_stream(None)
        prob.set_warning_stream(None)
        prob.set_results_stream(None)

        for param_name, param_value in current_solver_params.items():
            try:
                param_path = param_name.split(".")
                param_obj = prob.parameters
                for p_item in param_path[:-1]:
                    param_obj = getattr(param_obj, p_item)
                getattr(param_obj, param_path[-1]).set(param_value)
            except (cplex.exceptions.CplexError, AttributeError):  # type: ignore
                logger.warning(
                    f"[minmax FVA Worker] Could not set CPLEX parameter "
                    f"{param_name}={param_value}."
                )

        prob.read(model_filepath)
        try:
            obj_var_idx = prob.variables.get_indices(reaction_id_to_optimize)
        except cplex.exceptions.CplexError:  # type: ignore
            logger.exception(
                f"[minmax FVA Worker] Variable '{reaction_id_to_optimize}' "
                f"not found in CPLEX model"
            )
            return None, None

        num_vars = prob.variables.get_num()
        prob.objective.set_linear([(i, 0.0) for i in range(num_vars)])
        prob.objective.set_linear(obj_var_idx, 1.0)

        def _solve_one(direction: str) -> float | None:
            if direction == "max":
                prob.objective.set_sense(prob.objective.sense.maximize)
            else:
                prob.objective.set_sense(prob.objective.sense.minimize)
            prob.solve()
            status = prob.solution.get_status()
            if prob.solution.get_solution_type() != prob.solution.type.none:
                if status in (
                    prob.solution.status.optimal,
                    prob.solution.status.MIP_optimal,
                    prob.solution.status.MIP_time_limit_feasible,
                    prob.solution.status.MIP_abort_feasible,
                    prob.solution.status.optimal_tolerance,
                ):
                    return prob.solution.get_objective_value()
                if (
                    status == prob.solution.status.MIP_feasible
                    and prob.solution.is_primal_feasible()
                ):
                    return prob.solution.get_objective_value()
            return None

        max_val = _solve_one("max")
        min_val = _solve_one("min")
        return min_val, max_val
    except Exception as e:
        logger.error(
            f"[minmax FVA Worker] CPLEX error for {reaction_id_to_optimize}: {e}",
            exc_info=True,
        )
        return None, None

    except cplex.exceptions.CplexError as e:  # type: ignore
        logger.error(
            f"[FVA Worker] CPLEX error optimizing {reaction_id_to_optimize} ({direction}): {e}. "
            f"Model file: {model_filepath}",
            exc_info=True,
        )
        return None
    except Exception as e:
        logger.error(
            f"[FVA Worker] Unexpected error optimizing {reaction_id_to_optimize} ({direction}) "
            f"with CPLEX: {e}. Model file: {model_filepath}",
            exc_info=True,
        )
        return None
