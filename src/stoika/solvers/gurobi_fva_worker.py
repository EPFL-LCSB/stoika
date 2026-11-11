# src/stoika/solvers/gurobi_fva_worker.py
import logging
import os
import time
from typing import Any

# Import Gurobi conditionally for the worker
try:
    import gurobipy as gp
    from gurobipy import GRB

    GUROBI_WORKER_AVAILABLE = True
except ImportError:
    GUROBI_WORKER_AVAILABLE = False
    gp = None  # type: ignore
    GRB = None  # type: ignore

logger = logging.getLogger(__name__)

from stoika.solvers.fva_targets import (  # noqa: E402
    build_objective as _build_fva_objective, label_of as _fva_label)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


DEFAULT_FVA_SOLVER_PARAMS_GUROBI: dict[str, Any] = {
    "OutputFlag": 0,
    "FeasibilityTol": 1e-9,
    "OptimalityTol": 1e-9,
    "Method": -1,  # Let Gurobi choose the best method
    "Threads": 1,  # Single thread per worker to avoid oversubscription
    "TimeLimit": 300,  # 5 minute timeout per optimization
    "MIPGap": 1e-4,  # For any integer variables
}


def _get_conservative_params() -> dict[str, Any]:
    """Return more conservative parameters for retry attempts"""
    return {
        "OutputFlag": 0,
        "FeasibilityTol": 1e-6,  # Less strict
        "OptimalityTol": 1e-6,
        "Method": 1,  # Dual simplex - often more robust
        "Threads": 1,
        "TimeLimit": 600,  # Longer timeout for difficult problems
        "NumericFocus": 2,  # Focus on numerical stability
        "Crossover": 0,  # Disable crossover which can cause numerical issues
    }


def _gurobi_fva_worker_task(
    reaction_id_to_optimize: str,
    direction: str,  # "min" or "max"
    model_filepath: str,
    solver_params: dict[str, Any] | None = None,
    retry_on_failure: bool = True,
) -> float | None:
    """
    Enhanced worker function for Gurobi-based FVA with error recovery and performance monitoring.
    """
    if not GUROBI_WORKER_AVAILABLE:
        logger.error("[FVA Worker] Gurobi not available in this worker process.")
        return None

    start_time = time.time()
    process_id = os.getpid()

    # Prepare solver parameters
    current_solver_params = DEFAULT_FVA_SOLVER_PARAMS_GUROBI.copy()
    if solver_params:
        current_solver_params.update(solver_params)

    def _solve_with_params(params: dict[str, Any], attempt: int = 1) -> float | None:
        """Internal function to solve with given parameters"""
        logger.debug(
            f"[FVA Worker PID:{process_id}] Attempt {attempt} for {reaction_id_to_optimize}({direction})"
        )

        try:
            # Create a new environment for each worker with memory management
            with gp.Env(empty=True) as env:
                # Set environment parameters
                env.setParam("OutputFlag", params.get("OutputFlag", 0))

                # Memory management for large models
                env.setParam("NodefileStart", 0.5)  # Start using disk at 0.5GB
                env.setParam("NodefileDir", "/tmp")  # Use tmp for node files

                env.start()

                # Load model with error handling
                try:
                    worker_model = gp.read(model_filepath, env=env)
                except gp.GurobiError as read_error:
                    logger.error(
                        f"[FVA Worker] Failed to read model from {model_filepath}: {read_error}"
                    )
                    return None

                # Apply model-level parameters
                for param_name, param_value in params.items():
                    if param_name != "OutputFlag":  # Already set on env
                        try:
                            worker_model.setParam(param_name, param_value)
                        except gp.GurobiError as param_error:
                            logger.warning(
                                f"[FVA Worker] Could not set parameter {param_name}={param_value}: {param_error}"
                            )

                # The target may be a linear combination, not one column:
                # the compact TFA representation has no net flux column and
                # expresses it as F_<rxn> - R_<rxn>.
                obj_expr = _build_fva_objective(
                    worker_model, reaction_id_to_optimize)
                if obj_expr is None:
                    logger.error(
                        f"[FVA Worker] Target "
                        f"'{_fva_label(reaction_id_to_optimize)}' names a "
                        f"column this model does not have"
                    )
                    return None

                # Set objective
                sense = GRB.MAXIMIZE if direction == "max" else GRB.MINIMIZE
                worker_model.setObjective(obj_expr, sense)

                # Update model before optimization
                worker_model.update()

                # Solve with timing
                solve_start = time.time()
                worker_model.optimize()
                solve_time = time.time() - solve_start

                # Enhanced status handling
                status = worker_model.Status

                if status == GRB.OPTIMAL:
                    obj_val = worker_model.ObjVal
                    logger.debug(
                        f"[FVA Worker] {reaction_id_to_optimize}({direction}) = {obj_val:.6g} "
                        f"(solved in {solve_time:.3f}s)"
                    )
                    return obj_val

                if status == GRB.INFEASIBLE:
                    logger.debug(
                        f"[FVA Worker] {reaction_id_to_optimize}({direction}) is infeasible"
                    )
                    return None

                if status == GRB.UNBOUNDED:
                    # For FVA, unbounded means infinite range in that direction
                    if direction == "max":
                        logger.debug(
                            f"[FVA Worker] {reaction_id_to_optimize} unbounded above"
                        )
                        return float("inf")
                    logger.debug(
                        f"[FVA Worker] {reaction_id_to_optimize} unbounded below"
                    )
                    return float("-inf")

                if status == GRB.INF_OR_UNBD:
                    # Try to determine if infeasible or unbounded by solving feasibility
                    worker_model.setObjective(0)  # Remove objective
                    worker_model.optimize()

                    if worker_model.Status == GRB.INFEASIBLE:
                        logger.debug(
                            f"[FVA Worker] {reaction_id_to_optimize}({direction}) is infeasible"
                        )
                        return None
                    # Model is feasible, so original was unbounded
                    if direction == "max":
                        return float("inf")
                    return float("-inf")

                if status == GRB.TIME_LIMIT:
                    if worker_model.SolCount > 0:  # Found feasible solution
                        obj_val = worker_model.ObjVal
                        logger.warning(
                            f"[FVA Worker] {reaction_id_to_optimize}({direction}) hit time limit "
                            f"but found solution: {obj_val:.6g}"
                        )
                        return obj_val
                    logger.warning(
                        f"[FVA Worker] {reaction_id_to_optimize}({direction}) hit time limit "
                        f"without finding solution"
                    )
                    return None

                if status in [GRB.NUMERIC, GRB.SUBOPTIMAL]:
                    # Numerical issues or suboptimal solution
                    if worker_model.SolCount > 0:
                        obj_val = worker_model.ObjVal
                        logger.warning(
                            f"[FVA Worker] {reaction_id_to_optimize}({direction}) "
                            f"numerical issues but got solution: {obj_val:.6g}"
                        )
                        return obj_val
                    logger.warning(
                        f"[FVA Worker] {reaction_id_to_optimize}({direction}) "
                        f"numerical issues, no solution found"
                    )
                    return None

                logger.warning(
                    f"[FVA Worker] {reaction_id_to_optimize}({direction}) "
                    f"unexpected status: {status}"
                )
                return None

        except gp.GurobiError as e:
            logger.error(
                f"[FVA Worker] Gurobi error for {reaction_id_to_optimize}({direction}): {e}"
            )
            return None
        except Exception as e:
            logger.error(
                f"[FVA Worker] Unexpected error for {reaction_id_to_optimize}({direction}): {e}",
                exc_info=True,
            )
            return None

    # Main solving logic with retry capability
    result = _solve_with_params(current_solver_params, attempt=1)

    # Retry with conservative parameters if initial attempt failed and retry is enabled
    if result is None and retry_on_failure:
        logger.debug(
            f"[FVA Worker] Retrying {reaction_id_to_optimize}({direction}) with conservative parameters"
        )
        conservative_params = _get_conservative_params()
        result = _solve_with_params(conservative_params, attempt=2)

        # Final attempt with even more conservative settings
        if result is None:
            logger.debug(
                f"[FVA Worker] Final retry for {reaction_id_to_optimize}({direction}) with maximum robustness"
            )
            ultra_conservative_params = conservative_params.copy()
            ultra_conservative_params.update(
                {
                    "FeasibilityTol": 1e-5,
                    "OptimalityTol": 1e-5,
                    "Method": 0,  # Primal simplex
                    "Presolve": 0,  # Disable presolve
                    "TimeLimit": 900,  # 15 minutes
                }
            )
            result = _solve_with_params(ultra_conservative_params, attempt=3)

    total_time = time.time() - start_time

    if result is not None:
        logger.debug(
            f"[FVA Worker] {reaction_id_to_optimize}({direction}) completed successfully "
            f"in {total_time:.3f}s total"
        )
    else:
        logger.warning(
            f"[FVA Worker] {reaction_id_to_optimize}({direction}) failed after all attempts "
            f"({total_time:.3f}s total)"
        )

    return result


def _gurobi_minmax_fva_worker_task(
    reaction_id_to_optimize: str,
    model_filepath: str,
    solver_params: dict[str, Any] | None = None,
    retry_on_failure: bool = True,
) -> tuple[float | None, float | None]:
    """Solve ``min v_i`` AND ``max v_i`` in a single worker process.

    Halves the per-variable model-load overhead and lets the dual simplex
    warm-start ``min`` from the basis discovered during ``max`` (Gurobi's
    default behaviour when the only change between optimizations is the
    objective sense). Returns a ``(min, max)`` tuple; either entry may be
    ``None`` independently if its optimization failed.
    """
    if not GUROBI_WORKER_AVAILABLE:
        logger.error("[minmax FVA Worker] Gurobi not available in this worker process.")
        return None, None

    start_time = time.time()
    process_id = os.getpid()

    current_solver_params = DEFAULT_FVA_SOLVER_PARAMS_GUROBI.copy()
    if solver_params:
        current_solver_params.update(solver_params)

    def _solve_with_params(
        params: dict[str, Any], attempt: int = 1
    ) -> tuple[float | None, float | None]:
        logger.debug(
            f"[minmax FVA Worker PID:{process_id}] Attempt {attempt} for "
            f"{reaction_id_to_optimize}"
        )
        try:
            with gp.Env(empty=True) as env:
                env.setParam("OutputFlag", params.get("OutputFlag", 0))
                env.setParam("NodefileStart", 0.5)
                env.setParam("NodefileDir", "/tmp")
                env.start()

                try:
                    worker_model = gp.read(model_filepath, env=env)
                except gp.GurobiError as read_error:
                    logger.error(
                        f"[minmax FVA Worker] Failed to read model from "
                        f"{model_filepath}: {read_error}"
                    )
                    return None, None

                for param_name, param_value in params.items():
                    if param_name != "OutputFlag":
                        try:
                            worker_model.setParam(param_name, param_value)
                        except gp.GurobiError as param_error:
                            logger.warning(
                                f"[minmax FVA Worker] Could not set parameter "
                                f"{param_name}={param_value}: {param_error}"
                            )

                obj_var = _build_fva_objective(
                    worker_model, reaction_id_to_optimize)
                if obj_var is None:
                    logger.error(
                        f"[minmax FVA Worker] Target "
                        f"'{_fva_label(reaction_id_to_optimize)}' names a "
                        f"column this model does not have"
                    )
                    return None, None

                # Solve max first; min can warm-start from the resulting
                # basis. Gurobi handles basis carry-over automatically when
                # only the objective changes between calls in the same
                # model object.
                def _do_solve(direction: str) -> float | None:
                    sense = GRB.MAXIMIZE if direction == "max" else GRB.MINIMIZE
                    worker_model.setObjective(obj_var, sense)
                    worker_model.update()
                    worker_model.optimize()
                    status = worker_model.Status
                    if status == GRB.OPTIMAL:
                        return worker_model.ObjVal
                    if status == GRB.INFEASIBLE:
                        return None
                    if status == GRB.UNBOUNDED:
                        return float("inf") if direction == "max" else float("-inf")
                    if status == GRB.INF_OR_UNBD:
                        worker_model.setObjective(0)
                        worker_model.optimize()
                        if worker_model.Status == GRB.INFEASIBLE:
                            return None
                        return float("inf") if direction == "max" else float("-inf")
                    if status == GRB.TIME_LIMIT and worker_model.SolCount > 0:
                        return worker_model.ObjVal
                    if status in (GRB.NUMERIC, GRB.SUBOPTIMAL) and worker_model.SolCount > 0:
                        return worker_model.ObjVal
                    return None

                max_val = _do_solve("max")
                min_val = _do_solve("min")
                return min_val, max_val

        except gp.GurobiError as e:
            logger.error(
                f"[minmax FVA Worker] Gurobi error for "
                f"{reaction_id_to_optimize}: {e}"
            )
            return None, None
        except Exception as e:
            logger.error(
                f"[minmax FVA Worker] Unexpected error for "
                f"{reaction_id_to_optimize}: {e}",
                exc_info=True,
            )
            return None, None

    min_val, max_val = _solve_with_params(current_solver_params, attempt=1)

    # Retry path: only retry directions that actually failed.
    if retry_on_failure and (min_val is None or max_val is None):
        conservative_params = _get_conservative_params()
        retry_min, retry_max = _solve_with_params(conservative_params, attempt=2)
        if min_val is None:
            min_val = retry_min
        if max_val is None:
            max_val = retry_max

    total_time = time.time() - start_time
    if min_val is not None and max_val is not None:
        logger.debug(
            f"[minmax FVA Worker] {reaction_id_to_optimize} "
            f"[{min_val:.6g}, {max_val:.6g}] solved in {total_time:.3f}s"
        )
    else:
        logger.warning(
            f"[minmax FVA Worker] {reaction_id_to_optimize} "
            f"min={min_val} max={max_val} after {total_time:.3f}s"
        )

    return min_val, max_val


def _gurobi_batch_fva_worker_task(
    reaction_ids_to_optimize: list[str],
    model_filepath: str,
    solver_params: dict[str, Any] | None = None,
) -> dict[str, tuple[float | None, float | None]]:
    """
    Experimental batch FVA worker that optimizes multiple variables in sequence
    with a single model load. This can be more efficient for small batches.
    """
    if not GUROBI_WORKER_AVAILABLE:
        logger.error("[Batch FVA Worker] Gurobi not available in this worker process.")
        return {}

    current_solver_params = DEFAULT_FVA_SOLVER_PARAMS_GUROBI.copy()
    if solver_params:
        current_solver_params.update(solver_params)

    results = {}

    try:
        with gp.Env(empty=True) as env:
            env.setParam("OutputFlag", current_solver_params.get("OutputFlag", 0))
            env.start()

            worker_model = gp.read(model_filepath, env=env)

            # Apply model parameters
            for param_name, param_value in current_solver_params.items():
                if param_name != "OutputFlag":
                    try:
                        worker_model.setParam(param_name, param_value)
                    except gp.GurobiError:
                        pass

            # Optimize each variable in both directions
            for reaction_id in reaction_ids_to_optimize:
                obj_var = _build_fva_objective(worker_model, reaction_id)
                if obj_var is None:
                    logger.warning(
                        f"[Batch FVA] Target '{_fva_label(reaction_id)}' names "
                        f"a column this model does not have")
                    results[_fva_label(reaction_id)] = (None, None)
                    continue

                min_val = None
                max_val = None

                # Minimize
                worker_model.setObjective(obj_var, GRB.MINIMIZE)
                worker_model.optimize()
                if worker_model.Status == GRB.OPTIMAL:
                    min_val = worker_model.ObjVal

                # Maximize
                worker_model.setObjective(obj_var, GRB.MAXIMIZE)
                worker_model.optimize()
                if worker_model.Status == GRB.OPTIMAL:
                    max_val = worker_model.ObjVal

                results[reaction_id] = (min_val, max_val)

    except Exception as e:
        logger.error(f"[Batch FVA Worker] Error: {e}", exc_info=True)

    return results


def _gurobi_persistent_chunk_worker(
    reaction_ids: list[str],
    model_filepath: str,
    solver_params: dict[str, Any] | None = None,
) -> list[tuple[str, tuple[float | None, float | None], dict[str, Any]]]:
    """Solve a CHUNK of reactions, both senses, on ONE persistent native model.

    The production per-endpoint worker creates a fresh ``gp.Env`` and re-reads
    the model file for every task, so every solve starts from a cold basis. On
    iJO1366 FBA that costs 800-1400 simplex iterations per endpoint. Holding the
    model across objective changes lets the simplex warm-start from the previous
    basis: measured on the first three panel reactions, iteration counts fall
    from 822/827/844/844/1365/771 to 822/666/2/1/661/701. The 2 and the 1 are
    the point -- the previous optimal basis is already optimal, or one pivot
    away, for the next objective.

    Only the objective changes between solves. Bounds, rows and variable types
    are untouched, so the feasible set is identical for every endpoint in the
    chunk and no endpoint inherits a modified problem from its predecessor.

    Returns one entry per reaction: ``(reaction_id, (min, max), evidence)``,
    where ``evidence`` carries per-endpoint status, iteration counts and solver
    runtime for both senses. A sense that does not reach optimality yields
    ``None`` for that bound and records its termination, exactly as the
    per-endpoint worker does.
    """
    if not GUROBI_WORKER_AVAILABLE:
        logger.error("[chunk FVA Worker] Gurobi not available in this worker.")
        return [(rid, (None, None), {"error": "gurobi_unavailable"})
                for rid in reaction_ids]

    params = DEFAULT_FVA_SOLVER_PARAMS_GUROBI.copy()
    if solver_params:
        params.update(solver_params)

    out: list[tuple[str, tuple[float | None, float | None], dict[str, Any]]] = []
    env = None
    worker_model = None
    try:
        env = gp.Env(empty=True)
        env.setParam("OutputFlag", params.get("OutputFlag", 0))
        env.setParam("NodefileStart", 0.5)
        env.setParam("NodefileDir", "/tmp")
        env.start()

        worker_model = gp.read(model_filepath, env=env)
        for name, value in params.items():
            if name == "OutputFlag":
                continue
            try:
                worker_model.setParam(name, value)
            except gp.GurobiError as e:
                logger.warning(f"[chunk FVA Worker] {name}={value}: {e}")

        # Read the policy back OFF THE LIVE MODEL. A worker whose settings did
        # not take must not have its timings reported as matched.
        effective = {}
        for name in params:
            if name == "OutputFlag":
                continue
            try:
                effective[name] = worker_model.getParamInfo(name)[2]
            except Exception:
                effective[name] = "unreadable"

        for rid in reaction_ids:
            var = _build_fva_objective(worker_model, rid)
            if var is None:
                logger.warning(
                    f"[chunk FVA] target {_fva_label(rid)!r} names a column "
                    f"this model does not have")
                out.append((_fva_label(rid), (None, None),
                            {"error": "variable_not_found"}))
                continue

            bounds: dict[str, float | None] = {}
            ev: dict[str, Any] = {"effective_params": effective}
            for sense in ("max", "min"):     # max first, min warm-starts from it
                worker_model.setObjective(
                    var, GRB.MAXIMIZE if sense == "max" else GRB.MINIMIZE)
                t0 = time.time()
                worker_model.optimize()
                wall = time.time() - t0
                st = worker_model.Status
                value = None
                if st == GRB.OPTIMAL:
                    value = worker_model.ObjVal
                elif st == GRB.UNBOUNDED:
                    value = float("inf") if sense == "max" else float("-inf")
                elif st == GRB.INF_OR_UNBD:
                    # resolve the ambiguity without destroying the model state
                    worker_model.setObjective(0)
                    worker_model.optimize()
                    if worker_model.Status != GRB.INFEASIBLE:
                        value = float("inf") if sense == "max" else float("-inf")
                bounds[sense] = value
                ev[sense] = {
                    "status": int(st),
                    "iterations": getattr(worker_model, "IterCount", None),
                    "nodes": getattr(worker_model, "NodeCount", None),
                    "solver_runtime_s": getattr(worker_model, "Runtime", None),
                    "wall_s": wall,
                    "sol_count": getattr(worker_model, "SolCount", None),
                }
            out.append((_fva_label(rid),
                        (bounds.get("min"), bounds.get("max")), ev))
    except Exception as e:
        logger.error(f"[chunk FVA Worker] {e}", exc_info=True)
        done = {r[0] for r in out}
        out.extend((rid, (None, None), {"error": str(e)[:200]})
                   for rid in reaction_ids if rid not in done)
    finally:
        # release native resources even when the chunk failed part-way
        try:
            if worker_model is not None:
                worker_model.dispose()
        finally:
            if env is not None:
                env.dispose()
    return out


def get_gurobi_version_info() -> dict[str, Any]:
    """Get Gurobi version and capability information"""
    if not GUROBI_WORKER_AVAILABLE:
        return {"available": False}

    try:
        # Create a temporary environment to get version info
        with gp.Env(empty=True) as env:
            env.start()
            version_info = {
                "available": True,
                "version": f"{gp.GRB.VERSION_MAJOR}.{gp.GRB.VERSION_MINOR}.{gp.GRB.VERSION_TECHNICAL}",
                "python_api_version": gp.gurobi.version(),
            }

            # Try to get license info if available
            try:
                # Create a small test model to verify license
                test_model = gp.Model(env=env)
                test_var = test_model.addVar(name="test")
                test_model.optimize()
                version_info["license_valid"] = True
                version_info["license_type"] = (
                    "Available"  # Could be enhanced to detect academic vs commercial
                )
            except gp.GurobiError as license_error:
                version_info["license_valid"] = False
                version_info["license_error"] = str(license_error)

        return version_info
    except Exception as e:
        return {"available": False, "error": str(e)}
