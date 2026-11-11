# File: src/stoika/analysis/variability_analysis.py
"""
Unified Variability Analysis (VVA) module for thermodynamic models.

This module provides comprehensive variability analysis for different types of variables:
- Fluxes (net reaction rates) - traditional FVA
- Log concentrations (lc_*)
- Actual Gibbs energies (dg_actual_*)
- Standard Gibbs energies (dgstd_*)
- Thermodynamic potentials
- Any other model variables

Key Features:
- Smart variable discovery from optimization problems
- Comprehensive caching system
- Adaptive resource management
- Progress tracking and cancellation support
"""

from collections.abc import Callable
import concurrent.futures
import logging
import os
import sys
import tempfile
from threading import Event
import time
from typing import (
    TYPE_CHECKING,
    Any,
    Optional,
    Union,
)

import pandas as pd

from stoika.solvers.config import (
    DEFAULT_MILP_CONFIG,
    SolverConfig,
)
from stoika.solvers.cplex_fva_worker import (
    CPLEX_WORKER_AVAILABLE,
    _cplex_fva_worker_task,
    _cplex_minmax_fva_worker_task,
)
from stoika.solvers.gurobi_fva_worker import (
    GUROBI_WORKER_AVAILABLE,
    _gurobi_fva_worker_task,
    _gurobi_minmax_fva_worker_task,
    _gurobi_persistent_chunk_worker,
)
from stoika.utils.exceptions import ModelError, SolverError

from .caching import VVACache
from .sessions import ResourceMonitor
from .utils import (
    VariableTarget,
    VariableType,
    calculate_optimal_processes,
    choose_optimal_model_format,
    get_model_complexity_metrics,
)


def _spawn_executor(*args, **kwargs):
    """ProcessPoolExecutor with an EXPLICIT spawn context.

    variability analysis (FVA): these workers build their own Gurobi environment. Inheriting a
    FORKED one (fork clones the parent's live Gurobi environment) deadlocks and
    then segfaults; workers use spawn, never fork. `ProcessPoolExecutor` defaults to spawn on macOS and to fork on
    Linux, so the context is passed rather than assumed -- measured on this
    machine as ForkContext before this change.
    """
    from stoika.utils.spawn_pool import spawn_executor

    kwargs.setdefault("purpose", 'variability analysis (FVA)')
    if args and "max_workers" not in kwargs:
        kwargs["max_workers"] = args[0]
        args = args[1:]
    return spawn_executor(*args, **kwargs)


if TYPE_CHECKING:
    from stoika.core.metabolite import StoikaMetabolite
    from stoika.core.reaction import StoikaReaction
    from stoika.core.thermo_model import ThermoModel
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


class VariableMapper:
    """Maps different variable types to their actual variable names in the model"""

    @staticmethod
    def get_variable_names(
        thermo_model: "ThermoModel",
        variable_type: VariableType,
        targets: list[VariableTarget] | None = None,
    ) -> list[str]:
        """
        Get actual variable names for the specified variable type and targets.

        Args:
            thermo_model: The thermodynamic model
            variable_type: Type of variables to analyze
            targets: Specific reactions/metabolites to analyze (None = all)

        Returns:
            List of variable names as they appear in the optimization problem

        """
        if variable_type == "flux":
            return VariableMapper._get_flux_variables(thermo_model, targets)
        if variable_type == "log_concentration":
            return VariableMapper._get_log_concentration_variables(
                thermo_model, targets
            )
        if variable_type == "dg_actual":
            return VariableMapper._get_dg_actual_variables(thermo_model, targets)
        if variable_type == "dg_std":
            return VariableMapper._get_dg_std_variables(thermo_model, targets)
        if variable_type == "custom":
            # For custom variables, targets should be variable names directly
            if targets is None:
                raise ValueError(
                    "Custom variable type requires explicit target variable names"
                )
            return [str(target) for target in targets]
        raise ValueError(f"Unknown variable type: {variable_type}")

    #: Column-name prefixes that are *not* fluxes. The flux sweep is a negative
    #: filter -- a reaction's column is named after the reaction, so anything
    #: that is not one of these is treated as a flux.
    #:
    #: ``Z_CC_`` / ``G_CC_`` / ``W_CC_`` are the correlated ΔG′° block
    #: (``optim.problem_builder.CC_*_PREFIX``) and were missing until
    #: 2026-08-11, so every one of them was swept as a flux: 249 extra solver
    #: calls on ``e_coli_core``, 2749 on the E. coli instance of another workflow. They are
    #: also the *only* columns whose envelope is knowable in advance -- each
    #: ``Z_CC_k`` returns exactly its own ``±(ci_factor + slack_k)`` bound,
    #: because a ``z_k = ±ci`` excursion moves ``DGSTD_j`` by ``ci·U[j,k]``
    #: while that column's own box is ``±ci·σ_j = ±ci·‖U_j‖ ≥ ±ci·|U[j,k]|``.
    #: The inequality is structural (measured tight, ratio exactly 1.000000 on
    #: ``e_coli_core``); only the thermodynamic-feasibility rows further down
    #: could bind, and on the measured instances they never did.
    NON_FLUX_VARIABLE_PREFIXES = (
        "LC_",
        "DG_",
        "DGSTD_",
        "FU_",
        "BU_",
        "NU_",
        "F_",
        "R_",
        "Z_CC_",
        "G_CC_",
        "W_CC_",
    )

    @staticmethod
    def discover_variable_names_from_problem(
        abstract_problem,
        variable_type: VariableType,
        target_ids: list[str] | None = None,
    ) -> list[str]:
        """
        Discover actual variable names from the optimization problem by pattern matching.
        This is more robust than assuming naming conventions.
        """
        all_var_names = [var.name for var in abstract_problem.variables]
        found_vars = []

        if variable_type == "flux":
            # Flux variables are typically just the reaction IDs
            if target_ids is None:
                # Return all variables that are likely flux variables (not prefixed)
                found_vars = [
                    var_name
                    for var_name in all_var_names
                    if not var_name.startswith(
                        VariableMapper.NON_FLUX_VARIABLE_PREFIXES
                    )
                ]
            else:
                found_vars = [
                    var_name for var_name in all_var_names if var_name in target_ids
                ]

        elif variable_type == "log_concentration":
            # Look for LC_ prefixed variables
            lc_pattern_vars = [
                var_name for var_name in all_var_names if var_name.startswith("LC_")
            ]

            if target_ids is None:
                found_vars = lc_pattern_vars
            else:
                # Match specific metabolite IDs
                found_vars = [
                    var_name
                    for var_name in lc_pattern_vars
                    if any(
                        var_name.endswith(f"_{target_id}")
                        or var_name == f"LC_{target_id}"
                        for target_id in target_ids
                    )
                ]

        elif variable_type == "dg_actual":
            # Look for DG_ prefixed variables (but not DGSTD_)
            dg_pattern_vars = [
                var_name
                for var_name in all_var_names
                if var_name.startswith("DG_") and not var_name.startswith("DGSTD_")
            ]

            if target_ids is None:
                found_vars = dg_pattern_vars
            else:
                # Match specific reaction IDs
                found_vars = [
                    var_name
                    for var_name in dg_pattern_vars
                    if any(
                        var_name.endswith(f"_{target_id}")
                        or var_name == f"DG_{target_id}"
                        for target_id in target_ids
                    )
                ]

        elif variable_type == "dg_std":
            # Look for DGSTD_ prefixed variables
            dgstd_pattern_vars = [
                var_name for var_name in all_var_names if var_name.startswith("DGSTD_")
            ]

            if target_ids is None:
                found_vars = dgstd_pattern_vars
            else:
                # Match specific reaction IDs
                found_vars = [
                    var_name
                    for var_name in dgstd_pattern_vars
                    if any(
                        var_name.endswith(f"_{target_id}")
                        or var_name == f"DGSTD_{target_id}"
                        for target_id in target_ids
                    )
                ]

        return found_vars

    @staticmethod
    def _get_flux_variables(
        thermo_model: "ThermoModel", targets: list[VariableTarget] | None
    ) -> list[str]:
        """Get flux variable names (reaction IDs)"""
        if targets is None:
            return [rxn.id for rxn in thermo_model.reactions]

        flux_vars = []
        for target in targets:
            if isinstance(target, str):
                flux_vars.append(target)
            else:  # StoikaReaction
                flux_vars.append(target.id)

        # Validate that all reactions exist
        model_reaction_ids = {rxn.id for rxn in thermo_model.reactions}
        missing = [var for var in flux_vars if var not in model_reaction_ids]
        if missing:
            raise ModelError(f"Reactions not found in model: {missing}")

        return flux_vars

    @staticmethod
    def _get_log_concentration_variables(
        thermo_model: "ThermoModel", targets: list[VariableTarget] | None
    ) -> list[str]:
        """Get log concentration variable names (LC_metabolite_id)"""
        if targets is None:
            metabolites_to_analyze = thermo_model.metabolites
        else:
            metabolites_to_analyze = []
            for target in targets:
                if isinstance(target, str):
                    met = thermo_model.metabolites.get_by_id(target)
                    metabolites_to_analyze.append(met)
                else:  # StoikaMetabolite
                    metabolites_to_analyze.append(target)

        # Generate log concentration variable names
        lc_vars = []
        for met in metabolites_to_analyze:
            lc_var_name = f"LC_{met.id}"
            lc_vars.append(lc_var_name)

        return lc_vars

    @staticmethod
    def _get_dg_actual_variables(
        thermo_model: "ThermoModel", targets: list[VariableTarget] | None
    ) -> list[str]:
        """Get actual Gibbs energy variable names (DG_reaction_id)"""
        if targets is None:
            reactions_to_analyze = thermo_model.reactions
        else:
            reactions_to_analyze = []
            for target in targets:
                if isinstance(target, str):
                    rxn = thermo_model.reactions.get_by_id(target)
                    reactions_to_analyze.append(rxn)
                else:  # StoikaReaction
                    reactions_to_analyze.append(target)

        # Generate dG actual variable names
        dg_vars = []
        for rxn in reactions_to_analyze:
            # Only include reactions that have thermodynamic calculations
            if (
                not rxn.is_exchange
                and hasattr(rxn, "thermo")
                and rxn.thermo.get("is_thermo_calculated", False)
            ):
                dg_var_name = f"DG_{rxn.id}"
                dg_vars.append(dg_var_name)

        return dg_vars

    @staticmethod
    def _get_dg_std_variables(
        thermo_model: "ThermoModel", targets: list[VariableTarget] | None
    ) -> list[str]:
        """Get standard Gibbs energy variable names (DGSTD_reaction_id)"""
        if targets is None:
            reactions_to_analyze = thermo_model.reactions
        else:
            reactions_to_analyze = []
            for target in targets:
                if isinstance(target, str):
                    rxn = thermo_model.reactions.get_by_id(target)
                    reactions_to_analyze.append(rxn)
                else:  # StoikaReaction
                    reactions_to_analyze.append(target)

        # Generate dG standard variable names
        dgstd_vars = []
        for rxn in reactions_to_analyze:
            # Only include reactions that have thermodynamic calculations
            if (
                not rxn.is_exchange
                and hasattr(rxn, "thermo")
                and rxn.thermo.get("is_thermo_calculated", False)
            ):
                dgstd_var_name = f"DGSTD_{rxn.id}"
                dgstd_vars.append(dgstd_var_name)

        return dgstd_vars


def _variability_analysis_worker(
    variable_id_to_optimize: str,
    direction: str,
    model_filepath: str,
    solver_name: str,
    solver_params: dict | None = None,
) -> tuple[str, str, "float | None | tuple[float | None, float | None]", float]:
    """Enhanced worker dispatcher that returns timing information.

    ``direction`` may be:
    - ``"min"`` / ``"max"``: classic single-direction worker; result is a scalar.
    - ``"minmax"``: solve both directions in one process (basis-shared dual
      simplex restart). Result is a ``(min, max)`` tuple. The orchestrator
      stream handler unpacks this into both slots.
    """
    start_time = time.time()
    solver_name_lower = solver_name.lower()
    result: "float | None | tuple[float | None, float | None]" = None

    # A CHUNK task carries a list of variable ids and is solved on ONE
    # persistent native model, so the simplex warm-starts from the previous
    # basis across objective changes instead of re-reading the file per
    # endpoint. `variable_id_to_optimize` is then a "\x1f"-joined id list.
    if direction == "chunk":
        ids = variable_id_to_optimize.split("\x1f")
        if solver_name_lower != "gurobi":
            logger.error(
                "Persistent chunk execution is implemented for Gurobi only; "
                "solver %r falls back to per-endpoint tasks upstream.",
                solver_name)
            return variable_id_to_optimize, "chunk", [], time.time() - start_time
        try:
            rows = _gurobi_persistent_chunk_worker(
                ids, model_filepath, solver_params)
        except Exception as e:
            logger.error(f"Chunk worker failed for {len(ids)} variables: {e}")
            rows = [(i, (None, None), {"error": str(e)[:200]}) for i in ids]
        return variable_id_to_optimize, "chunk", rows, time.time() - start_time

    try:
        if solver_name_lower == "gurobi":
            if not GUROBI_WORKER_AVAILABLE:
                logger.error(
                    f"Gurobi worker not available for variable {variable_id_to_optimize}"
                )
                return (
                    variable_id_to_optimize,
                    direction,
                    None if direction != "minmax" else (None, None),
                    time.time() - start_time,
                )
            if direction == "minmax":
                result = _gurobi_minmax_fva_worker_task(
                    variable_id_to_optimize, model_filepath, solver_params
                )
            else:
                result = _gurobi_fva_worker_task(
                    variable_id_to_optimize, direction, model_filepath, solver_params
                )
        elif solver_name_lower == "cplex":
            if not CPLEX_WORKER_AVAILABLE:
                logger.error(
                    f"CPLEX worker not available for variable {variable_id_to_optimize}"
                )
                return (
                    variable_id_to_optimize,
                    direction,
                    None if direction != "minmax" else (None, None),
                    time.time() - start_time,
                )
            if direction == "minmax":
                result = _cplex_minmax_fva_worker_task(
                    variable_id_to_optimize, model_filepath, solver_params
                )
            else:
                result = _cplex_fva_worker_task(
                    variable_id_to_optimize, direction, model_filepath, solver_params
                )
        else:
            logger.error(f"Unsupported solver '{solver_name}' for variability analysis")
            raise ValueError(f"Unsupported solver: {solver_name}")
    except Exception as e:
        logger.error(
            f"Worker task failed for {variable_id_to_optimize}({direction}): {e}"
        )
        result = None if direction != "minmax" else (None, None)

    elapsed_time = time.time() - start_time

    # Log slow tasks for performance monitoring. Include the resolved
    # objective value so the operator can spot pathological returns
    # (None on timeout, ±inf, or unexpectedly tight bounds) without
    # waiting for the per-variable summary.
    _result_str = f"{result:.4g}" if isinstance(result, (int, float)) else str(result)
    if elapsed_time > 10.0:
        logger.warning(
            f"Slow VVA task: {variable_id_to_optimize}({direction})="
            f"{_result_str} took {elapsed_time:.1f}s"
        )
    elif elapsed_time > 1.0:
        logger.debug(
            f"VVA task {variable_id_to_optimize}({direction})="
            f"{_result_str} took {elapsed_time:.3f}s"
        )

    return variable_id_to_optimize, direction, result, elapsed_time


def _stream_vva_results(
    tasks: list[tuple],
    num_processes: int,
    progress_callback: Callable | None = None,
    cancellation_event: Event | None = None,
) -> dict[str, list[float | None]]:
    """Process VVA results as they complete with progress tracking and resource monitoring"""
    results = {}
    completed_tasks = 0
    failed_tasks = 0
    first_failure: BaseException | None = None
    total_tasks = len(tasks)
    start_time = time.time()

    # Initialize resource monitoring
    resource_monitor = ResourceMonitor()
    current_processes = num_processes

    logger.info(f"Starting {total_tasks} VVA tasks with {num_processes} processes")
    logger.info(
        f"System memory: {resource_monitor.get_available_memory_gb():.1f}GB available, "
        f"limit: {resource_monitor.memory_limit_gb:.1f}GB"
    )

    with _spawn_executor(
        max_workers=current_processes
    ) as executor:
        # Submit all tasks
        future_to_task = {
            executor.submit(_variability_analysis_worker, *task): task for task in tasks
        }

        # Track timing statistics
        task_times = []
        last_progress_log = 0

        # Per-variable completion tracker: a variable is fully scanned
        # once BOTH "min" and "max" tasks have returned (independent of
        # whether the result is a value or None from a timeout). When
        # the second direction lands, we emit a single summary line so
        # the operator can audit each reaction's [min, max] envelope
        # in real time and spot anomalies (None bounds, ±inf, sign
        # flips at sub-tolerance, etc.).
        completed_directions: dict[str, set[str]] = {}
        # per-endpoint solver evidence returned by persistent chunk tasks
        chunk_evidence: dict[str, dict] = {}

        # Process results as they complete
        for future in concurrent.futures.as_completed(future_to_task):
            if cancellation_event and cancellation_event.is_set():
                logger.info("VVA cancelled by user")
                executor.shutdown(wait=False, cancel_futures=True)
                break

            try:
                var_id, direction, result, elapsed_time = future.result()
                task_times.append(elapsed_time)

                # Initialize result structure if needed
                if var_id not in results:
                    results[var_id] = [None, None]

                # Store result (min=0, max=1). The "minmax" direction
                # is a single task that returns both bounds at once, so
                # we unpack it into both slots and mark both completed.
                if direction == "chunk":
                    # one task carried several variables; unpack them all and
                    # drop the placeholder entry created for the joined key
                    results.pop(var_id, None)
                    for _rid, _bounds, _ev in (result or []):
                        results.setdefault(_rid, [None, None])
                        results[_rid][0] = _bounds[0]
                        results[_rid][1] = _bounds[1]
                        completed_directions.setdefault(_rid, set()).update(
                            {"min", "max"})
                        chunk_evidence[_rid] = _ev
                    var_id = None
                elif direction == "minmax":
                    if isinstance(result, tuple) and len(result) == 2:
                        results[var_id][0] = result[0]
                        results[var_id][1] = result[1]
                    else:
                        results[var_id] = [None, None]
                    completed_directions.setdefault(var_id, set()).update(
                        {"min", "max"}
                    )
                else:
                    results[var_id][0 if direction == "min" else 1] = result
                    completed_directions.setdefault(var_id, set()).add(direction)

                # When both directions are present, log the full envelope.
                if var_id is not None and \
                        completed_directions[var_id] >= {"min", "max"}:
                    _min_v, _max_v = results[var_id]

                    def _fmt(v):
                        return f"{v:.4g}" if isinstance(v, (int, float)) else str(v)

                    if isinstance(_min_v, (int, float)) and isinstance(
                        _max_v, (int, float)
                    ):
                        _range = _max_v - _min_v
                        logger.info(
                            "[VVA] %s: [%s, %s] (range=%s)",
                            var_id, _fmt(_min_v), _fmt(_max_v), _fmt(_range),
                        )
                    else:
                        # At least one direction failed — call it out
                        # at WARNING so it's not buried in the stream.
                        logger.warning(
                            "[VVA] %s: [%s, %s] (one or both directions "
                            "returned None — likely TimeLimit hit; "
                            "downstream will see ±inf / model default bound)",
                            var_id, _fmt(_min_v), _fmt(_max_v),
                        )

                completed_tasks += 1

                # Progress callback
                if progress_callback:
                    progress_callback(completed_tasks / total_tasks)

                # Periodic progress logging with performance metrics
                progress_percent = (completed_tasks / total_tasks) * 100
                if progress_percent - last_progress_log >= 10:  # Log every 10%
                    elapsed_time_total = time.time() - start_time
                    if task_times:
                        avg_task_time = sum(task_times) / len(task_times)
                        eta_seconds = (
                            avg_task_time
                            * (total_tasks - completed_tasks)
                            / current_processes
                        )
                        eta_minutes = eta_seconds / 60

                        logger.info(
                            f"VVA progress: {completed_tasks}/{total_tasks} ({progress_percent:.0f}%) | "
                            f"Elapsed: {elapsed_time_total / 60:.1f}min | "
                            f"Avg task: {avg_task_time:.1f}s | "
                            f"ETA: {eta_minutes:.1f}min | "
                            f"Memory: {resource_monitor.get_memory_usage_gb():.1f}GB"
                        )
                    last_progress_log = progress_percent

                # Resource monitoring (check every 100 tasks)
                if completed_tasks % 100 == 0:
                    new_processes = resource_monitor.should_reduce_processes(
                        current_processes
                    )
                    if new_processes != current_processes:
                        current_processes = new_processes

            except Exception as e:
                # A task that never ran is NOT a completed task. Counting it
                # as one is how a run in which every worker died at spawn
                # still reported "2334/2334 tasks" and returned a full-shape
                # frame of NaN: the caller fills every missing variable with
                # [None, None], so total worker loss is indistinguishable
                # from a model whose every reaction is unbounded-free.
                failed_tasks += 1
                if first_failure is None:
                    first_failure = e
                logger.error(f"Failed to process VVA result: {e}")

    # Final summary
    total_time = time.time() - start_time
    succeeded = total_tasks - failed_tasks
    if failed_tasks:
        logger.error(
            "[VVA] %d/%d tasks FAILED and produced no envelope; the affected "
            "variables will read [None, None]. First failure: %r",
            failed_tasks, total_tasks, first_failure,
        )
    if failed_tasks == total_tasks and total_tasks:
        # Nothing was measured. Returning {} here lets the caller present an
        # all-NaN frame as a finished analysis, which is worse than failing.
        raise RuntimeError(
            f"every one of the {total_tasks} VVA tasks failed, so no envelope "
            f"was computed; refusing to return an empty result that would be "
            f"read as a finished analysis. First failure: {first_failure!r}"
        ) from first_failure
    if task_times:
        avg_task_time = sum(task_times) / len(task_times)
        logger.info(
            f"VVA completed: {completed_tasks}/{total_tasks} tasks in {total_time / 60:.1f}min | "
            f"Succeeded: {succeeded}/{total_tasks} ({100 * succeeded / total_tasks:.1f}%) | "
            f"Avg task time: {avg_task_time:.1f}s"
        )

    return results


def _perform_variability_analysis_on_variables(
    thermo_model: "ThermoModel",
    variable_ids_to_optimize: list[str],
    variable_type: VariableType = "flux",
    fraction_of_optimum: float = 1.0,
    processes: int | None = None,
    solver_interface_prototype: "SolverInterface | None" = None,
    solver_config: SolverConfig | None = None,
    progress_callback: Callable | None = None,
    cancellation_event: Event | None = None,
    enable_cache: bool = False,
    use_fva_preprocessing: bool = True,
    use_minmax_worker: bool = True,
    use_persistent_worker: bool = True,
    lp_relaxation_only: bool = False,
    tfba_representation: str = "explicit_net",
    **vva_worker_kwargs: Any,
) -> pd.DataFrame:
    """Enhanced Variability Analysis.

    Parameters
    ----------
    use_fva_preprocessing : bool, default True
        For ``variable_type='flux'`` only: run topology + bound-propagation
        preprocessing to infer envelopes for blocked / fixed-flux reactions
        and to fold enzyme-subset members into a single representative.
        Members' envelopes are recovered analytically from the
        representative's after solving. Sound for any subset of the
        steady-state cone, including TFBA. No effect for non-flux variable
        types.
    use_minmax_worker : bool, default True
        Submit one ``"minmax"`` task per representative instead of two
        separate ``"min"``/``"max"`` tasks. Halves the model-load
        overhead and lets the simplex warm-start across the two
        directions. Set to False to fall back to the legacy two-task
        scheme.
    lp_relaxation_only : bool, default False
        Build the LP-relaxed problem (``ProblemBuilder.build_fba_problem``)
        instead of the full TFBA MILP. The LP feasible set is a *superset*
        of the TFBA-feasible set, so the resulting envelope is an outer
        bound for the true TVA envelope. Use this when you only need
        directionality / classification (forward-only, reverse-only,
        blocked) — the SIGN of the envelope is sound, but the magnitude
        may be looser than what the full TVA pass would return. Typical
        speedup vs. MILP-FVA on iML1515 is 3–10× depending on solver.
    """
    from stoika.optim import OptimizationConstraint, ProblemBuilder
    from stoika.solvers import CPLEX_AVAILABLE, GUROBI_AVAILABLE, SolverInterface
    from stoika.solvers.cplex_interface import CplexInterface
    from stoika.solvers.gurobi_interface import GurobiInterface

    from .preprocessing import (
        FVAPreprocessingResult,
        expand_subset_envelopes,
        preprocess_for_fva,
    )

    start_time = time.time()
    logger.info(
        f"Starting Enhanced Variable Variability Analysis for model '{thermo_model.id}' "
        f"on {len(variable_ids_to_optimize)} {variable_type} variables "
        f"(fraction_of_optimum: {fraction_of_optimum})"
    )

    # Validate inputs
    if not variable_ids_to_optimize:
        logger.warning("No variables selected for VVA. Returning empty DataFrame.")
        return pd.DataFrame(columns=["minimum", "maximum"])

    # Get model complexity metrics
    model_complexity = get_model_complexity_metrics(thermo_model)
    logger.info(f"Model complexity: {model_complexity}")

    # Setup solver configuration
    active_solver_config = (
        solver_config
        if solver_config is not None
        else DEFAULT_MILP_CONFIG.model_copy(deep=True)
    )

    # Initialize caching if enabled
    cache = VVACache(enable_cache=enable_cache)
    cached_results = {}

    if enable_cache:
        cache_key = cache._create_cache_key(
            thermo_model, variable_type, variable_ids_to_optimize, fraction_of_optimum
        )
        cached_results = cache.get_cached_results(cache_key, variable_ids_to_optimize)

    # Determine which variables still need computation
    remaining_variables = [
        vid for vid in variable_ids_to_optimize if vid not in cached_results
    ]

    if not remaining_variables:
        logger.info("All results found in cache! No computation needed.")
        return pd.DataFrame.from_dict(
            cached_results, orient="index", columns=["minimum", "maximum"]
        )

    logger.info(
        f"Computing VVA for {len(remaining_variables)} variables ({len(cached_results)} cached)"
    )

    # Determine solver
    vva_solver: SolverInterface
    if solver_interface_prototype is None:
        if GUROBI_AVAILABLE:
            vva_solver = GurobiInterface()
            logger.info("Using Gurobi solver for VVA")
        elif CPLEX_AVAILABLE:
            vva_solver = CplexInterface()
            logger.info("Using CPLEX solver for VVA")
        else:
            raise ModelError("No suitable solver (Gurobi or CPLEX) found for VVA")
    elif isinstance(solver_interface_prototype, SolverInterface):
        vva_solver = solver_interface_prototype
    else:
        vva_solver = solver_interface_prototype()

    # Build base problem. Default: full TFBA (thermo + binaries → MILP).
    # When ``lp_relaxation_only`` is requested for flux VVA, build the
    # plain FBA problem instead — same variable names but no thermo
    # constraints and no binaries, giving a pure LP with a feasible set
    # that strictly contains the TFBA-feasible set.
    builder = ProblemBuilder()

    try:
        # Decide WHICH problem will be built before deciding whether thermo
        # preparation is needed. Preparation used to run unconditionally, so the
        # plain-FBA route paid for a thermodynamic preparation whose output
        # build_fba_problem never reads -- it consumes only stoichiometry and
        # flux bounds. That is wasted work on the FBA path, not a relaxation of
        # a thermodynamic problem.
        _use_lp_relax = lp_relaxation_only and variable_type == "flux"

        if _use_lp_relax:
            logger.info(
                "Plain-FBA route: skipping thermodynamic preparation, which "
                "build_fba_problem does not consume."
            )
        elif thermo_model._thermo_problem_dirty or not thermo_model._thermo_data_loaded:
            logger.info("Preparing thermo data while preserving existing calculations")
            thermo_model.prepare_thermo_data(
                assume_input_dgf_units=getattr(
                    thermo_model, "thermo_db_units", "kj/mol"
                )
            )

        if _use_lp_relax:
            logger.info(
                "Building the plain FBA problem (S v = 0, flux bounds, net-flux "
                "definitions; no Gibbs, no log-concentration, no directionality "
                "binaries). Against a THERMODYNAMIC envelope this is an outer "
                "bound -- sign is sound, magnitude may be loose -- but as an FBA "
                "problem in its own right it is exact. The parameter name "
                "`lp_relaxation_only` is historical: nothing is relaxed, the FBA "
                "problem is built directly."
            )
            # One signed column per reaction, not three. The default
            # ``explicit_net`` carries forward, reverse AND net columns plus a
            # row defining the third from the first two -- 3N columns and N
            # extra rows. That split exists so thermodynamic coupling has
            # non-negative variables to attach to; a flux variability analysis
            # has no thermodynamics and simply pushes a net flux up and down, so
            # it was paying for a split it never used. On iJO1366 this is 2,583
            # columns and 1,805 rows instead of 7,749 and 4,388 -- smaller than
            # the 2N form COBRApy solves, rather than half again as large. The
            # signed column is named for the reaction, which is the name the
            # worker already looks up.
            abstract_problem = builder.build_fba_problem(
                thermo_model, representation="signed_net")
        else:
            logger.info("Building TFBA problem with thermodynamic preservation...")
            abstract_problem = builder.build_tfba_problem(
                thermo_model, representation=tfba_representation)
        logger.info(
            f"Built problem with {len(abstract_problem.variables)} variables "
            f"and {len(abstract_problem.constraints)} constraints"
        )

        # Apply fraction_of_optimum constraint if needed
        if 0.0 < fraction_of_optimum <= 1.0:
            logger.info(
                f"Applying fraction_of_optimum constraint: {fraction_of_optimum * 100}%"
            )

            # Create temporary solver to determine optimal objective value
            temp_solver_for_zopt: SolverInterface
            if isinstance(vva_solver, GurobiInterface):
                temp_solver_for_zopt = GurobiInterface()
            elif isinstance(vva_solver, CplexInterface):
                temp_solver_for_zopt = CplexInterface()
            else:
                raise ModelError(
                    f"Unsupported solver type for Z_opt calculation: {type(vva_solver)}"
                )

            temp_solver_for_zopt.build_problem_from_abstract(
                abstract_problem, config=active_solver_config
            )
            initial_solution = temp_solver_for_zopt.optimize()

            if (
                initial_solution.status != "optimal"
                or initial_solution.objective_value is None
            ):
                raise SolverError(
                    f"Cannot apply fraction_of_optimum for VVA: Initial optimization failed "
                    f"(status: '{initial_solution.status}')",
                    solver_name=temp_solver_for_zopt.get_solver_name(),
                    solver_status=initial_solution.status,
                )

            z_opt = initial_solution.objective_value
            obj_expr_terms = abstract_problem.objective.expression
            obj_direction = abstract_problem.objective.direction

            if obj_expr_terms:
                # Handle single-variable objectives efficiently
                if len(obj_expr_terms) == 1:
                    var_name, coefficient = next(iter(obj_expr_terms.items()))

                    # Find the objective variable in the abstract problem
                    objective_var = None
                    for var in abstract_problem.variables:
                        if var.name == var_name:
                            objective_var = var
                            break

                    if objective_var is not None:
                        # Calculate the required bound
                        required_value = fraction_of_optimum * z_opt

                        if obj_direction == "max":
                            if coefficient > 0:
                                new_lb = required_value / coefficient
                                objective_var.lb = max(objective_var.lb, new_lb)
                                logger.info(
                                    f"Modified {var_name} lower bound to {new_lb:.4g}"
                                )
                            elif coefficient < 0:
                                new_ub = required_value / coefficient
                                objective_var.ub = min(objective_var.ub, new_ub)
                                logger.info(
                                    f"Modified {var_name} upper bound to {new_ub:.4g}"
                                )
                        elif coefficient > 0:
                            new_ub = required_value / coefficient
                            objective_var.ub = min(objective_var.ub, new_ub)
                            logger.info(
                                f"Modified {var_name} upper bound to {new_ub:.4g}"
                            )
                        elif coefficient < 0:
                            new_lb = required_value / coefficient
                            objective_var.lb = max(objective_var.lb, new_lb)
                            logger.info(
                                f"Modified {var_name} lower bound to {new_lb:.4g}"
                            )
                    else:
                        logger.warning(
                            f"Objective variable {var_name} not found in abstract problem variables"
                        )

                else:
                    # Multi-variable objective - use constraint method
                    logger.info(
                        "Multi-variable objective detected, using constraint method for fraction_of_optimum"
                    )
                    constraint_lb, constraint_ub = -float("inf"), float("inf")
                    if obj_direction == "max":
                        constraint_lb = fraction_of_optimum * z_opt
                    else:
                        constraint_ub = fraction_of_optimum * z_opt

                    fraction_constraint = OptimizationConstraint(
                        name="vva_fraction_of_optimum_constraint",
                        expression=obj_expr_terms,
                        lb=constraint_lb,
                        ub=constraint_ub,
                    )
                    abstract_problem.constraints.add(fraction_constraint)

                    bound_value = (
                        constraint_lb if obj_direction == "max" else constraint_ub
                    )
                    logger.info(
                        f"Added fraction_of_optimum constraint: objective {'>=' if obj_direction == 'max' else '<='} {bound_value:.4g}"
                    )

        # Build solver instance and write model file
        logger.info("Building solver problem and writing model file...")
        vva_solver.build_problem_from_abstract(
            abstract_problem, config=active_solver_config
        )

        # Choose optimal file format
        model_format = choose_optimal_model_format(
            len(abstract_problem.variables), len(abstract_problem.constraints)
        )

        tmp_model_filepath = ""
        try:
            # Create temporary model file
            with tempfile.NamedTemporaryFile(
                suffix=f".{model_format}", delete=False
            ) as tmp_file:
                tmp_model_filepath = tmp_file.name

            vva_solver.write_to_file(tmp_model_filepath)
            file_size_mb = os.path.getsize(tmp_model_filepath) / (1024 * 1024)
            logger.info(
                f"Model written to {tmp_model_filepath} ({model_format} format, {file_size_mb:.1f}MB)"
            )

            # ----------------------------------------------------------
            # FVA preprocessing (flux-only): collapse coupled chains and
            # mark blocked / fixed-flux reactions so the worker pool
            # only sees reactions that genuinely need a solver call.
            # ----------------------------------------------------------
            preprocessing: FVAPreprocessingResult | None = None
            inferred_envelopes: dict[str, tuple[float, float]] = {}
            subset_propagation: dict[str, tuple[str, float]] = {}
            targets_for_solver: list[str] = list(remaining_variables)

            if use_fva_preprocessing and variable_type == "flux":
                try:
                    preprocessing = preprocess_for_fva(
                        thermo_model, remaining_variables
                    )
                    inferred_envelopes = dict(preprocessing.inferred_envelopes)
                    subset_propagation = dict(preprocessing.subset_propagation)
                    targets_for_solver = list(preprocessing.reduced_targets)
                    logger.info(
                        "FVA preprocessing: %d → %d reactions need a solver "
                        "call (%.1f%% reduction; %d inferred, %d propagated)",
                        len(remaining_variables),
                        len(targets_for_solver),
                        preprocessing.reduction_ratio * 100,
                        len(inferred_envelopes),
                        len(subset_propagation),
                    )
                except Exception as e:
                    logger.warning(
                        "FVA preprocessing failed (%s); falling back to full scan.",
                        e,
                    )
                    preprocessing = None
                    targets_for_solver = list(remaining_variables)

            # Prepare tasks for remaining variables
            tasks = []
            skipped_variables = []
            chunk_ids: list[str] = []
            chunk_params: dict | None = None
            chunk_solver: str = ""

            # Everything below that does not depend on ``var_id`` is computed
            # ONCE. It used to be recomputed per target, which put two O(V)
            # scans of the abstract problem inside a loop over targets: a
            # membership test that a set answers in O(1), and an is-MILP test
            # whose answer cannot change between targets because the abstract
            # problem does not change. On iJO1366 FVA that was 9.0 million
            # generator steps; it grows as targets x variables, which is why the
            # gap against COBRApy widened with model size.
            _variable_names = {v.name for v in abstract_problem.variables}

            # Detect MILP from the abstract problem. TFBA carries
            # binary indicator variables (FU, BU, NU); each FVA task
            # is a MILP, not an LP, even though the objective is a
            # continuous flux variable. Asking the SolverConfig for
            # is_milp=False here drops the entire MILP block from
            # `get_solver_params` — IntFeasTol, MIPGap — which on
            # the witness-equipped TFBA leaves Gurobi using its
            # built-in IntFeasTol=1e-5 (4 orders of magnitude looser
            # than DEFAULT_MILP_CONFIG's 1e-9, enough to permit
            # Big-M trickle flow above the witness layer's ε=1e-8).
            _is_milp = any(
                getattr(v, "type", "continuous") in ("binary", "integer")
                for v in abstract_problem.variables
            )
            _solver_params_template = active_solver_config.get_solver_params(
                vva_solver.get_solver_name(), is_milp=_is_milp
            )
            # DEFAULT_MILP_CONFIG.time_limit_sec is 7200s — appropriate
            # for one-shot enumeration MILPs, but catastrophic
            # per-FVA-task: a single hard task could wedge a worker
            # for 2 hours. Drop it so the worker's 300s default
            # (DEFAULT_FVA_SOLVER_PARAMS_GUROBI) becomes the
            # effective per-task cap.
            _solver_params_template.pop("TimeLimit", None)
            _solver_params_template.pop("timelimit", None)  # CPLEX naming

            # A flux target names a NET flux, and not every representation
            # has a column for it. ``compact`` TFA carries F_<rxn>/R_<rxn> and
            # defines the net as their difference, so the target is resolved
            # against the columns this problem actually has and travels to the
            # worker as a linear combination when it has to.
            from stoika.solvers.fva_targets import net_flux_target

            unresolvable: list[str] = []
            for var_id in targets_for_solver:
                if variable_type == "flux":
                    token = net_flux_target(var_id, _variable_names)
                    if token is None:
                        unresolvable.append(var_id)
                        continue
                else:
                    token = var_id if var_id in _variable_names else None
                    if token is None:
                        logger.warning(
                            f"Variable '{var_id}' not found in abstract problem")
                        skipped_variables.append(var_id)
                        continue
                solver_params = dict(_solver_params_template)

                if use_persistent_worker:
                    # collected below into per-worker chunks
                    chunk_ids.append(token)
                    chunk_params = solver_params
                    chunk_solver = vva_solver.get_solver_name()
                elif use_minmax_worker:
                    tasks.append(
                        (
                            token,
                            "minmax",
                            tmp_model_filepath,
                            vva_solver.get_solver_name(),
                            solver_params,
                        )
                    )
                else:
                    tasks.extend(
                        [
                            (
                                token,
                                "min",
                                tmp_model_filepath,
                                vva_solver.get_solver_name(),
                                solver_params,
                            ),
                            (
                                token,
                                "max",
                                tmp_model_filepath,
                                vva_solver.get_solver_name(),
                                solver_params,
                            ),
                        ]
                    )

            if use_persistent_worker and chunk_ids:
                # One chunk per worker: each worker builds ONE native model and
                # reuses it, so basis reuse is available across every objective
                # change it handles. Round-robin rather than contiguous slices
                # so an unlucky run of hard reactions does not land on one
                # worker; the assignment is deterministic for a fixed order.
                # The worker count must be known BEFORE chunking, because it
                # decides how many native models are built. `processes` is
                # honoured when given; otherwise the same auto-sizing the
                # dispatcher would have applied is used on the variable count.
                _wanted = (processes if processes is not None
                           else calculate_optimal_processes(
                               len(chunk_ids), model_complexity))
                n_chunks = max(1, min(int(_wanted), len(chunk_ids)))
                buckets: list[list[str]] = [[] for _ in range(n_chunks)]
                for i, vid in enumerate(chunk_ids):
                    buckets[i % n_chunks].append(vid)
                for bucket in buckets:
                    if not bucket:
                        continue
                    tasks.append((
                        "\x1f".join(bucket), "chunk", tmp_model_filepath,
                        chunk_solver, chunk_params))
                logger.info(
                    "Persistent-worker execution: %d variables in %d chunk(s); "
                    "one native model per chunk instead of one per variable",
                    len(chunk_ids), len([b for b in buckets if b]))

            if unresolvable:
                # REFUSE. A flux target that this representation cannot express
                # is not a variable that happens to be missing: it means the
                # analysis was asked a question the emitted problem cannot
                # answer, and every interval it would return is empty. That
                # used to pass as a warning, so a run could report success with
                # 100 of 100 envelopes blank -- and with preprocessing on, a
                # third of them filled in analytically, so the result looked
                # like data.
                raise ValueError(
                    f"{len(unresolvable)} of {len(targets_for_solver)} flux "
                    f"targets cannot be expressed in this problem (e.g. "
                    f"{unresolvable[:5]}). A net flux needs either a column of "
                    f"its own or an F_/R_ pair; this representation has "
                    f"neither for these reactions. Refusing rather than "
                    f"returning empty envelopes that read as measurements.")
            if skipped_variables:
                logger.warning(
                    f"Skipped {len(skipped_variables)} variables not found in problem"
                )

            computed_results: dict[str, list[float | None]] = {}
            if not tasks:
                logger.info(
                    "All remaining variables resolved by preprocessing/cache; "
                    "no solver tasks to dispatch."
                )
                final_results = dict(cached_results)
            else:
                # Calculate optimal number of processes
                num_processes = (
                    processes
                    if processes is not None
                    else calculate_optimal_processes(len(tasks), model_complexity)
                )

                logger.info(
                    f"Executing {len(tasks)} VVA tasks using {num_processes} processes"
                )

                # Execute VVA with progress tracking
                computed_results = _stream_vva_results(
                    tasks, num_processes, progress_callback, cancellation_event
                )

                # Merge cached and computed results
                final_results = {**cached_results, **computed_results}

                # Save to cache if enabled
                if enable_cache and computed_results:
                    cache.save_results(cache_key, final_results)

            # ------------------------------------------------------------
            # Apply preprocessing fold-out:
            # 1) Inferred envelopes (blocked / fixed-flux) → write directly.
            # 2) Subset members → recover envelope analytically from the
            #    representative's [min, max] using the coupling ratio.
            # ------------------------------------------------------------
            if preprocessing is not None:
                for rid, (lo, hi) in inferred_envelopes.items():
                    final_results[rid] = [lo, hi]

                if subset_propagation:
                    rep_envs: dict[str, tuple[float | None, float | None]] = {}
                    for rep in {p[0] for p in subset_propagation.values()}:
                        env = final_results.get(rep)
                        if env is None:
                            continue
                        rep_envs[rep] = (env[0], env[1])
                    expanded = expand_subset_envelopes(rep_envs, subset_propagation)
                    for member_id, (lo, hi) in expanded.items():
                        if member_id in subset_propagation:
                            # Only members — don't overwrite the rep itself.
                            final_results[member_id] = [lo, hi]

            # Ensure all requested variables have entries (even if None)
            complete_results = {}
            for var_id in variable_ids_to_optimize:
                if var_id in final_results:
                    complete_results[var_id] = final_results[var_id]
                else:
                    complete_results[var_id] = [None, None]

            # Convert to DataFrame
            final_vva_df = pd.DataFrame.from_dict(
                complete_results, orient="index", columns=["minimum", "maximum"]
            )

            # Log summary statistics
            total_time = time.time() - start_time
            non_null_results = final_vva_df.dropna().shape[0]
            logger.info(
                f"Enhanced VVA completed in {total_time / 60:.1f}min | "
                f"Results: {non_null_results}/{len(variable_ids_to_optimize)} variables | "
                f"Cache: {len(cached_results)} hits, {len(computed_results)} computed "
            )

        finally:
            # Clean up temporary files
            if tmp_model_filepath and os.path.exists(tmp_model_filepath):
                try:
                    os.remove(tmp_model_filepath)
                    logger.debug(f"Removed temporary model file: {tmp_model_filepath}")
                except OSError as e:
                    logger.warning(
                        f"Could not remove temporary model file {tmp_model_filepath}: {e}"
                    )

    except Exception as e:
        logger.error(f"VVA failed: {e}")
        raise

    _out = (
        final_vva_df
        if "final_vva_df" in locals()
        else pd.DataFrame(columns=["minimum", "maximum"])
    )
    # How many native solves this actually cost. Preprocessing removes targets
    # from the solver pool entirely, so the number of RESULT ROWS is not the
    # number of problems solved -- a caller that assumes two solves per row
    # reports a count that is false whenever preprocessing did anything, which
    # is exactly what a comparison against a tool that solves every target
    # must not do.
    _n_solved = len(targets_for_solver) if "targets_for_solver" in locals() else len(_out)
    _n_asked = len(remaining_variables) if "remaining_variables" in locals() else len(_out)
    _out.attrs["solver_calls"] = 2 * _n_solved
    _out.attrs["targets_asked"] = _n_asked
    _out.attrs["targets_sent_to_solver"] = _n_solved
    _out.attrs["endpoints_removed_by_preprocessing"] = 2 * max(0, _n_asked - _n_solved)
    return _out


def variable_variability_analysis(
    thermo_model: "ThermoModel",
    variable_type: VariableType = "flux",
    targets: list[VariableTarget] | None = None,
    fraction_of_optimum: float = 1.0,
    processes: int | None = None,
    solver_interface_prototype: Optional["SolverInterface"] = None,
    solver_config: SolverConfig | None = None,
    progress_callback: Callable | None = None,
    cancellation_event: Event | None = None,
    enable_cache: bool = False,
    auto_discover_variables: bool = True,
    use_fva_preprocessing: bool = True,
    use_minmax_worker: bool = True,
    use_persistent_worker: bool = True,
    lp_relaxation_only: bool = False,
    tfba_representation: str = "explicit_net",
    **vva_kwargs: Any,
) -> pd.DataFrame:
    """
    Perform Variable Variability Analysis (VVA) on thermodynamic models.

    This is the main entry point for analyzing variability of different types of variables
    in thermodynamic models, including fluxes, log concentrations, and Gibbs energies.

    Args:
        thermo_model: The thermodynamic model to analyze
        variable_type: Type of variables to analyze:
            - "flux": Net reaction fluxes (traditional FVA)
            - "log_concentration": Log concentrations of metabolites
            - "dg_actual": Actual Gibbs energies of reactions
            - "dg_std": Standard Gibbs energies of reactions
            - "custom": Custom variable names (requires explicit targets)
        targets: Specific reactions/metabolites to analyze (None = all)
        fraction_of_optimum: Fraction of optimal objective value to constrain (0.0-1.0)
        processes: Number of parallel processes (None = auto-detect)
        solver_interface_prototype: Solver interface to use
        solver_config: Solver configuration
        progress_callback: Optional callback for progress updates
        cancellation_event: Optional event for cancelling the analysis
        enable_cache: Whether to use result caching
        auto_discover_variables: Whether to auto-discover variable names from the optimization problem
        **vva_kwargs: Additional arguments for worker functions

    Returns:
        DataFrame with minimum and maximum values for each variable

    """
    from stoika.optim import ProblemBuilder

    start_time = time.time()

    logger.info(
        f"Starting Variable Variability Analysis for model '{thermo_model.id}' "
        f"(variable_type: {variable_type}, fraction_of_optimum: {fraction_of_optimum}, "
        f"auto_discover: {auto_discover_variables})"
    )

    # Get target IDs for variable discovery
    target_ids = None
    if targets is not None:
        target_ids = []
        for target in targets:
            if isinstance(target, str):
                target_ids.append(target)
            else:
                target_ids.append(target.id)

    # Variable discovery: smart discovery first, then fallback to naming conventions
    variable_names = []
    if auto_discover_variables:
        try:
            # Build the optimization problem to discover actual variable names
            logger.debug("Building optimization problem for variable discovery...")
            builder = ProblemBuilder()

            # Discovery only needs the variable NAMES of the problem that will
            # actually be solved. Building the thermodynamic problem to
            # enumerate flux names costs a full preparation plus a MILP
            # construction whose thermodynamic half is then discarded: on
            # iJO1366 that is 4.1 s of preparation and a 23k-variable build to
            # learn 2583 names the FBA problem already carries.
            _discovery_is_fba = lp_relaxation_only and variable_type == "flux"

            if _discovery_is_fba:
                logger.debug(
                    "Variable discovery on the plain-FBA route: building the "
                    "FBA problem, not the thermodynamic one."
                )
                abstract_problem = builder.build_fba_problem(thermo_model)
            else:
                if (
                    thermo_model._thermo_problem_dirty
                    or not thermo_model._thermo_data_loaded
                ):
                    logger.debug("Preparing thermo data for variable discovery...")
                    thermo_model.prepare_thermo_data(
                        assume_input_dgf_units=getattr(
                            thermo_model, "thermo_db_units", "kj/mol"
                        )
                    )
                abstract_problem = builder.build_tfba_problem(thermo_model)

            # Discover variables from the actual problem
            variable_names = VariableMapper.discover_variable_names_from_problem(
                abstract_problem, variable_type, target_ids
            )

            if variable_names:
                logger.info(
                    f"Auto-discovered {len(variable_names)} {variable_type} variables from optimization problem"
                )
            else:
                logger.warning(
                    f"Auto-discovery found no {variable_type} variables, falling back to naming conventions"
                )

        except Exception as e:
            logger.warning(
                f"Variable auto-discovery failed: {e}. Falling back to naming conventions."
            )

    # Fallback: Use naming convention-based mapping
    if not variable_names:
        try:
            variable_names = VariableMapper.get_variable_names(
                thermo_model, variable_type, targets
            )
            logger.info(
                f"Using naming conventions: mapped {len(variable_names)} {variable_type} variables"
            )
        except Exception as e:
            logger.error(f"Failed to map variables for type '{variable_type}': {e}")
            raise

    if not variable_names:
        logger.warning(
            f"No variables found for type '{variable_type}'. Returning empty DataFrame."
        )
        return pd.DataFrame(columns=["minimum", "maximum"])

    logger.info(
        f"Final variable list: analyzing {len(variable_names)} {variable_type} variables"
    )

    # Perform the analysis using the core VVA engine with thermodynamic preservation
    vva_kwargs.setdefault("tfba_representation", tfba_representation)
    results = _perform_variability_analysis_on_variables(
        thermo_model=thermo_model,
        variable_ids_to_optimize=variable_names,
        variable_type=variable_type,
        fraction_of_optimum=fraction_of_optimum,
        processes=processes,
        solver_interface_prototype=solver_interface_prototype,
        solver_config=solver_config,
        progress_callback=progress_callback,
        cancellation_event=cancellation_event,
        enable_cache=enable_cache,
        use_fva_preprocessing=use_fva_preprocessing,
        use_minmax_worker=use_minmax_worker,
        use_persistent_worker=use_persistent_worker,
        lp_relaxation_only=lp_relaxation_only,
        **vva_kwargs,
    )

    total_time = time.time() - start_time
    logger.info(
        f"Variable Variability Analysis completed in {total_time / 60:.1f}min "
        f"({variable_type}: {len(results)} variables)"
    )

    return results


# Convenience functions for specific variable types
def flux_variability_analysis(
    thermo_model: "ThermoModel",
    reaction_list: list[Union[str, "StoikaReaction"]] | None = None,
    **kwargs,
) -> pd.DataFrame:
    """
    Flux Variability Analysis - convenience function for flux variables.

    This is equivalent to variable_variability_analysis with variable_type="flux".
    """
    return variable_variability_analysis(
        thermo_model=thermo_model, variable_type="flux", targets=reaction_list, **kwargs
    )


def log_concentration_variability_analysis(
    thermo_model: "ThermoModel",
    metabolite_list: list[Union[str, "StoikaMetabolite"]] | None = None,
    **kwargs,
) -> pd.DataFrame:
    """
    Log Concentration Variability Analysis - analyze log concentration ranges.

    Args:
        thermo_model: The thermodynamic model
        metabolite_list: List of metabolites to analyze (None = all metabolites)
        **kwargs: Additional arguments passed to variable_variability_analysis

    Returns:
        DataFrame with minimum and maximum log concentrations

    """
    return variable_variability_analysis(
        thermo_model=thermo_model,
        variable_type="log_concentration",
        targets=metabolite_list,
        **kwargs,
    )


def gibbs_energy_variability_analysis(
    thermo_model: "ThermoModel",
    reaction_list: list[Union[str, "StoikaReaction"]] | None = None,
    **kwargs,
) -> pd.DataFrame:
    """
    Gibbs Energy Variability Analysis - analyze actual ΔG ranges for reactions.

    Args:
        thermo_model: The thermodynamic model
        reaction_list: List of reactions to analyze (None = all reactions)
        **kwargs: Additional arguments passed to variable_variability_analysis

    Returns:
        DataFrame with minimum and maximum actual Gibbs energies

    """
    return variable_variability_analysis(
        thermo_model=thermo_model,
        variable_type="dg_actual",
        targets=reaction_list,
        **kwargs,
    )


def gibbs_energy_std_variability_analysis(
    thermo_model: "ThermoModel",
    reaction_list: list[Union[str, "StoikaReaction"]] | None = None,
    **kwargs,
) -> pd.DataFrame:
    """
    Standard Gibbs Energy Variability Analysis - analyze standard ΔG° ranges for reactions.

    Args:
        thermo_model: The thermodynamic model
        reaction_list: List of reactions to analyze (None = all reactions)
        **kwargs: Additional arguments passed to variable_variability_analysis

    Returns:
        DataFrame with minimum and maximum standard Gibbs energies

    """
    return variable_variability_analysis(
        thermo_model=thermo_model,
        variable_type="dg_std",
        targets=reaction_list,
        **kwargs,
    )
