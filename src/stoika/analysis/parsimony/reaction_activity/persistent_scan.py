# File: src/stoika/analysis/reaction_activity/persistent_scan.py
"""
Persistent Variable Scan (MIN Method)
========================================

Implements two-phase persistent activity analysis using MIN (Parsimony-INformed
Two-phase Understanding) feasibility-at-Z* classification.

Phase 1: MIN Classification
    Classifies each reaction as:
    - always-present: NU=0 in all optimal-set solutions
    - always-absent: NU=1 in all optimal-set solutions
    - optional: NU can be 0 or 1 within the optimal set

Phase 2: Directionality Analysis
    For reactions that can be active (always-present + optional):
    - Scans FU (forward use) to determine if forward direction is possible
    - Scans BU (backward use) to determine if backward direction is possible

The method uses feasibility checks at the optimal parsimony level Z* to
efficiently classify reactions with minimal solver calls per reaction.

Key Functions
-------------
persistent_variable_scan
    Main entry point for two-phase analysis
"""

from __future__ import annotations

from collections.abc import Callable
import concurrent.futures
import json
import logging
import os
from pathlib import Path
import sys
import tempfile
from threading import Event
import time
from typing import TYPE_CHECKING, Any

from stoika.solvers.config import DEFAULT_MILP_CONFIG

from .progress import MINProgressTracker, create_enhanced_progress_callback
from .utils import (
    chunked,
    compile_results_batch,
    decode_nu_solution,
    optimize_memory_usage,
    save_json_atomic,
    validate_scan_results,
)
from .validation import (
    DEFAULT_BINARY_VAR_TOLERANCE,
    DEFAULT_FLUX_ACTIVITY_VALIDATION_THRESHOLD,
    DEFAULT_VALIDATION_FEASIBILITY_TOLERANCE,
    validate_solution_feasibility,
)


def _spawn_executor(*args, **kwargs):
    """ProcessPoolExecutor with an EXPLICIT spawn context.

    MiN/DiME scan: these workers build their own Gurobi environment. Inheriting a
    FORKED one (fork clones the parent's live Gurobi environment) deadlocks and
    then segfaults; workers use spawn, never fork. `ProcessPoolExecutor` defaults to spawn on macOS and to fork on
    Linux, so the context is passed rather than assumed -- measured on this
    machine as ForkContext before this change.
    """
    from stoika.utils.spawn_pool import spawn_executor

    kwargs.setdefault("purpose", 'MiN/DiME scan')
    if args and "max_workers" not in kwargs:
        kwargs["max_workers"] = args[0]
        args = args[1:]
    return spawn_executor(*args, **kwargs)


if TYPE_CHECKING:
    from stoika.core.thermo_model import ThermoModel
    from stoika.optim import AbstractOptimizationProblem
    from stoika.solvers import SolverConfig, SolverInterface

logger = logging.getLogger(__name__)

# Only add handler if none exists to avoid duplicates
if not logger.handlers:
    handler = logging.StreamHandler(sys.stdout)
    formatter = logging.Formatter("[%(asctime)s] %(name)s - %(levelname)s: %(message)s")
    handler.setFormatter(formatter)
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    logger.propagate = False


class MasterIncumbentRejected(RuntimeError):
    """
    Raised when the master+pool MIN witness incumbent fails an
    integrity check before downstream Phase 1 classification.

    Currently raised when one or more NU/FU/BU binary variables in the
    accepted incumbent lie outside ``[0, 1] ± integer feasibility
    tolerance`` — a Gurobi presolve-substitution artefact in which a
    binary's value is reconstructed from a substituted form (e.g.,
    ``FU = 1 − NU − BU``) and can land at ``-1`` or ``+2`` while still
    being reported as the integer-feasible incumbent. Such an incumbent
    must not be propagated into Phase 1 because the per-reaction probes
    use the witness's Σ NU as the target threshold T and downstream
    binaries inherit semantic meaning (active forward / active backward
    / inactive) that breaks at out-of-range values.

    Caller is expected to catch and either retry the master MILP with
    stronger numerical settings (e.g., ``NumericFocus=3`` and longer
    time limit) or fail loudly to the user with a clear message about
    why the run can't proceed. As of 2026-05-11 the rejection path is
    not auto-retried — it surfaces through the surrounding
    ``except Exception`` in ``min_network.run_min_scan`` as a
    ``RuntimeError("MIN scan failed: …")``.
    """



def _build_label_provenance(
    *,
    scan_pool_ids,
    topology_result,
    fva_pre_present_fwd,
    fva_pre_present_rev,
    fva_pre_absent,
    undefined_ids,
    treat_undefined_as_optional: bool,
    final_labels: dict | None = None,
    fva_intervals: dict | None = None,
) -> dict:
    """Build one :class:`LabelProvenance` per reaction (plan P1.2).

    Constructed at the AGGREGATION layer rather than in the worker, because this
    is the only place that sees every route: the worker knows about MILP probes
    and nothing else, whereas FVA-envelope pre-classification, topology
    blocking and enzyme-subset propagation are all decided here. On iML1515/M9
    those three account for 607 of 1486 labels.

    Certification is proof-specific. FVA and topology certificates are complete
    once serialized; propagated labels inherit their source's state and are
    never stronger than it; MILP labels are `pending_p1_3` until the
    witness-safe solve audits them.
    """
    from stoika.analysis.classification_provenance import (
        AttemptRecord,
        LabelProvenance,
        derive_certificate_state,
    )

    labels = dict(final_labels or {})
    intervals = dict(fva_intervals or {})
    scanned = set(scan_pool_ids or ())
    fva_present = set(fva_pre_present_fwd or ()) | set(fva_pre_present_rev or ())
    fva_absent = set(fva_pre_absent or ())
    undefined = set(undefined_ids or ())

    propagated_from: dict[str, str] = {}
    blocked: set[str] = set()
    if topology_result is not None:
        for rep, members in (getattr(topology_result, "members_of", {}) or {}).items():
            for m in members:
                if m != rep:
                    propagated_from[m] = rep
        blocked = set(getattr(topology_result, "blocked_reactions", ()) or ())

    everything = (
        scanned | fva_present | fva_absent | set(propagated_from) | blocked | undefined
        | set(labels)
    )

    # Pass 1: everything except propagation, whose state depends on its source.
    records: dict[str, LabelProvenance] = {}
    for rid in sorted(everything - set(propagated_from)):
        label = labels.get(rid, "undefined" if rid in undefined else "unknown")
        if rid in blocked:
            route, kind, phase = "topology_blocked", "topology", "phase1_topology"
            reason = "structurally blocked: zero row in the null-space basis of S"
            probed, witness_applicable = False, False
        elif rid in fva_present or rid in fva_absent:
            route, kind, phase = "fva_envelope", "fva_envelope", "phase1_fva_preclass"
            lo, hi = intervals.get(rid, (None, None))
            reason = (
                f"FVA interval [{lo}, {hi}] lies strictly on one side of zero"
                if lo is not None
                else "FVA envelope strictly one side of zero"
            )
            probed, witness_applicable = False, False
        elif rid in undefined:
            route, kind, phase = "phase1_probe", "milp_witness", "phase1_probe"
            reason = "no attempt concluded; label left undefined"
            probed, witness_applicable = True, True
        else:
            route, kind, phase = "phase1_probe", "milp_witness", "phase1_probe"
            reason = "per-reaction MILP activity probe"
            probed, witness_applicable = True, True

        state = derive_certificate_state(
            kind,
            default_applied=bool(treat_undefined_as_optional) and rid in undefined,
            final_label=label,
            proof_artifact_present=True,
        )
        records[rid] = LabelProvenance(
            reaction_id=rid,
            final_label=label,
            decided_by=route,
            deciding_phase=phase,
            probed=probed,
            certificate_kind=kind,
            certificate_state=state,
            proof_artifact_or_reason=reason,
            witness_residual_applicable=witness_applicable,
            attempts=[AttemptRecord(phase=phase, proof_artifact=reason)],
        ).refresh_from_attempts()

    # Pass 2: propagation, now that source states exist.
    for rid, rep in sorted(propagated_from.items()):
        src = records.get(rep)
        label = labels.get(rid, src.final_label if src else "unknown")
        state = derive_certificate_state(
            "enzyme_subset_propagation",
            final_label=label,
            proof_artifact_present=True,
            source_state=src.certificate_state if src else None,
        )
        records[rid] = LabelProvenance(
            reaction_id=rid,
            final_label=label,
            decided_by="enzyme_subset_propagation",
            deciding_phase="phase1_expand",
            probed=False,
            certificate_kind="enzyme_subset_propagation",
            certificate_state=state,
            proof_artifact_or_reason=(
                f"null-space coupled to {rep}; inherits its label and is never "
                f"stronger than its certificate state"
            ),
            propagated_from=rep,
            witness_residual_applicable=False,
            attempts=[AttemptRecord(phase="phase1_expand", proof_artifact=f"rep={rep}")],
        ).refresh_from_attempts()

    return records


def _check_master_incumbent_binary_integrality(
    primals: dict[str, float],
    thermo_model: ThermoModel,
    tol: float,
    scan_label: str,
) -> list[dict[str, Any]]:
    """
    Check that every NU/FU/BU binary in the master incumbent lies in
    ``[0, 1] ± tol``.

    Returns a list of violation records. An empty list means the
    incumbent passed the integrality check. Each record contains the
    variable name, its observed value, and a brief description of the
    out-of-range direction.

    The check is intentionally strict: a binary at ``-1`` or ``+2``
    (the symptom of Gurobi presolve substitution from a 1-1-1 equality
    such as ``USE_SUM: NU + FU + BU = 1``) is rejected even if the
    presolved problem is solved at proven optimality. See the
    ``MasterIncumbentRejected`` docstring and the 2026-05-10 worker 1
    investigation for the failure pathway this protects against.
    """
    violations: list[dict[str, Any]] = []
    for rxn in thermo_model.reactions:
        for vname in (
            rxn.not_use_variable_name,
            rxn.forward_use_variable_name,
            rxn.backward_use_variable_name,
        ):
            val = primals.get(vname)
            if val is None:
                continue
            if val < -tol or val > 1.0 + tol:
                violations.append(
                    {
                        "variable_name": vname,
                        "value": float(val),
                        "tolerance": float(tol),
                        "reaction_id": rxn.id,
                        "direction": "below_zero" if val < -tol else "above_one",
                    }
                )
    if violations:
        sample = violations[:5]
        logger.warning(
            "[%s MASTER+POOL] Defensive binary-integrality check FAILED: "
            "%d NU/FU/BU variable(s) outside [0, 1] ± %.1e in master "
            "incumbent. First %d: %s",
            scan_label,
            len(violations),
            tol,
            len(sample),
            ", ".join(f"{v['variable_name']}={v['value']:+.6f}" for v in sample),
        )
    return violations


# ============================================================================
# Helper Functions for Scanning
# ============================================================================


def _make_fresh_solver(prototype):
    """
    Create a new solver instance of the same concrete type as ``prototype``.

    Solver-agnostic by polymorphism: ``type(prototype)()`` invokes the same
    concrete class's no-arg constructor (e.g. ``GurobiInterface()`` if the
    prototype is a ``GurobiInterface``, ``CplexInterface()`` if it's a
    ``CplexInterface``). Avoids the established anti-pattern in
    ``persistent_scan_worker.py`` of hard-coding ``GurobiInterface`` inside what is
    nominally a backend-agnostic module — that hard-coding silently breaks
    if/when a CPLEX/HiGHS scan worker is added. Here we reach the same
    constructor without ever naming the class.

    The ``SolverInterface`` base class doesn't expose a ``new_blank()`` or
    similar factory method; if such a method is ever added, callers should
    migrate to it. Until then this is the most agnostic reachable pattern.
    """
    return type(prototype)()


def _run_scan(
    reaction_ids_to_scan: list[str],
    variable_type: str,
    tmp_model_filepath: str,
    solver_name: str,
    solver_config: SolverConfig,
    warm_start_basis: dict,
    processes: int,
    chunk_size: int,
    log_level: int,
    progress_callback: Callable[[float], None] | None = None,
    cancellation_event: Event | None = None,
    all_nu_ids: list[str] | None = None,
    fixed_present_ids: set[str] | None = None,
    fixed_absent_ids: set[str] | None = None,
    z_star: float = 0.0,
    optimality_slack: float = 0.0,
    directionality_strategy: str = "proof_first",
    proof_phase_time_limit_sec: float = 180.0,
    incumbent_phase_time_limit_sec: float = 300.0,
    concurrent_mip_count: int = 1,
) -> dict[str, dict[str, float | None]]:
    """
    Legacy dual-pool per-VT scan (FU XOR BU per call). Adds a hard
    ``Σ NU ≥ T`` constraint and maximises/minimises FU_R or BU_R as the
    objective. Used only when ``directionality_strategy="legacy_max_min"``;
    the proof_first / proof_first_concurrent paths use the fused
    single-pool ``_run_fused_directionality_scan`` instead.

    Phase A: Fast parallel scan with short time limits
    Phase B: Sequential deep solve for reactions that hit time limits
    """
    from stoika.analysis.persistent_scan_worker import (
        _persistent_scan_chunk_worker,
        _sequential_deep_solve_reaction,
    )
    from stoika.utils.threads import (
        compute_scan_worker_layout,
    )

    if directionality_strategy != "legacy_max_min":
        raise ValueError(
            f"_run_scan is the legacy dual-pool path and only accepts "
            f"directionality_strategy='legacy_max_min', got "
            f"{directionality_strategy!r}. Probe strategies "
            f"('proof_first', 'proof_first_concurrent') are dispatched by "
            f"_run_concurrent_scans through _run_fused_directionality_scan."
        )

    reaction_chunks = list(chunked(reaction_ids_to_scan, chunk_size))
    total_reactions = len(reaction_ids_to_scan)
    total_chunks = len(reaction_chunks)

    worker_callable = _persistent_scan_chunk_worker
    tasks = [
        (
            chunk,
            variable_type,
            tmp_model_filepath,
            solver_name,
            solver_config,
            warm_start_basis,
            log_level,
            all_nu_ids or [],
            fixed_present_ids or set(),
            fixed_absent_ids or set(),
            z_star,
            optimality_slack,
        )
        for chunk in reaction_chunks
    ]

    # Fallback when caller didn't pass `processes`: see note in
    # _run_fused_directionality_scan above — use the canonical
    # machine-agnostic layout, not the legacy complexity-aware FVA
    # auto-sizer.
    num_processes = (
        processes if processes is not None else compute_scan_worker_layout()[0]
    )

    # ========================================================================
    # PHASE A: Fast Parallel Scan
    # ========================================================================
    logger.info("=" * 80)
    logger.info("[%s-SCAN] PHASE A: FAST PARALLEL SCAN", variable_type)
    logger.info("=" * 80)
    logger.info("[%s-SCAN] Total reactions: %d", variable_type, total_reactions)
    logger.info(
        "[%s-SCAN] Chunks: %d (size: %d)", variable_type, total_chunks, chunk_size
    )
    logger.info("[%s-SCAN] Worker processes: %d", variable_type, num_processes)
    logger.info(
        "[%s-SCAN] Time limit per reaction: %.0fs",
        variable_type,
        solver_config.time_limit_sec or 120,
    )
    logger.info("=" * 80)

    scan_results: dict[str, dict[str, float | None]] = {}
    all_time_limit_reactions: list[str] = []  # NEW: Collect problematic reactions
    completed_reactions = 0
    completed_chunks = 0
    start_time = time.time()
    last_log_time = start_time
    log_interval = 5.0

    with _spawn_executor(max_workers=num_processes) as executor:
        future_to_chunk = {
            executor.submit(worker_callable, *task): task[0] for task in tasks
        }

        for future in concurrent.futures.as_completed(future_to_chunk):
            if cancellation_event and cancellation_event.is_set():
                logger.warning("[%s-SCAN] Cancellation requested", variable_type)
                executor.shutdown(wait=False, cancel_futures=True)
                break

            try:
                chunk_results, chunk_time_limit_rxns = (
                    future.result()
                )  # NEW: Unpack both returns
            except Exception as e:
                logger.exception("[%s-SCAN] Chunk failed", variable_type, exc_info=e)
                continue

            # Process successful results
            key_max = f"max_{variable_type.lower()}"
            key_min = f"min_{variable_type.lower()}"
            for reaction_id, max_val, min_val in chunk_results:
                scan_results[reaction_id] = {key_max: max_val, key_min: min_val}

            # Collect time-limit reactions
            all_time_limit_reactions.extend(chunk_time_limit_rxns)

            completed_reactions += len(chunk_results)
            completed_chunks += 1

            # Calculate progress metrics (Phase A only)
            current_time = time.time()
            elapsed = current_time - start_time
            rate = completed_reactions / elapsed if elapsed > 0 else 0
            remaining_reactions = (
                total_reactions - completed_reactions - len(all_time_limit_reactions)
            )
            eta = remaining_reactions / rate if rate > 0 else 0
            progress_pct = (completed_reactions / total_reactions) * 100

            # Periodic logging
            if (current_time - last_log_time >= log_interval) or (
                completed_chunks == total_chunks
            ):
                logger.info(
                    "[%s-SCAN][PHASE-A] Progress: %d/%d chunks (%d/%d rxns, %.1f%%) | "
                    "Rate: %.2f rxn/s | Elapsed: %.1fs | ETA: %.1fs | Time-limit: %d",
                    variable_type,
                    completed_chunks,
                    total_chunks,
                    completed_reactions,
                    total_reactions,
                    progress_pct,
                    rate,
                    elapsed,
                    eta,
                    len(all_time_limit_reactions),
                )
                last_log_time = current_time

            # Update progress callback (Phase A fraction)
            if progress_callback:
                # Reserve 20% of progress for Phase B
                phase_a_weight = 0.8 if all_time_limit_reactions else 1.0
                progress_callback(
                    (completed_reactions / total_reactions) * phase_a_weight
                )

    phase_a_elapsed = time.time() - start_time
    phase_a_rate = completed_reactions / phase_a_elapsed if phase_a_elapsed > 0 else 0

    logger.info("=" * 80)
    logger.info("[%s-SCAN] PHASE A COMPLETE", variable_type)
    logger.info("=" * 80)
    logger.info(
        "[%s-SCAN] Successfully solved: %d reactions",
        variable_type,
        completed_reactions,
    )
    logger.info(
        "[%s-SCAN] Hit time limit: %d reactions",
        variable_type,
        len(all_time_limit_reactions),
    )
    logger.info(
        "[%s-SCAN] Phase A time: %.2fs (%.2f rxn/s)",
        variable_type,
        phase_a_elapsed,
        phase_a_rate,
    )
    logger.info("=" * 80)

    # ========================================================================
    # PHASE B: Sequential Deep Solve for Difficult Reactions
    # ========================================================================
    if all_time_limit_reactions:
        logger.info("=" * 80)
        logger.info("[%s-SCAN] PHASE B: SEQUENTIAL DEEP SOLVE", variable_type)
        logger.info("=" * 80)
        logger.info(
            "[%s-SCAN] Difficult reactions: %d",
            variable_type,
            len(all_time_limit_reactions),
        )
        logger.info(
            "[%s-SCAN] Using ALL %d cores per reaction", variable_type, num_processes
        )
        logger.info(
            "[%s-SCAN] Extended time limit: %.0fs per reaction",
            variable_type,
            solver_config.time_limit_sec * 3 if solver_config.time_limit_sec else 600,
        )
        logger.info("=" * 80)

        # Create extended config for deep solving
        from stoika.solvers.config import SolverConfig

        deep_config = SolverConfig(
            time_limit_sec=(solver_config.time_limit_sec or 120) * 3,  # 3x longer
            milp_gap_relative=solver_config.milp_gap_relative,
            milp_integer_feasibility_tolerance=solver_config.milp_integer_feasibility_tolerance,
            lp_feasibility_tolerance=solver_config.lp_feasibility_tolerance,
            lp_optimality_tolerance=solver_config.lp_optimality_tolerance,
            solver_specific_params=solver_config.solver_specific_params.copy()
            if solver_config.solver_specific_params
            else {},
        )

        phase_b_start = time.time()
        phase_b_completed = 0

        for idx, rxn_id in enumerate(all_time_limit_reactions, 1):
            rxn_start = time.time()

            logger.info(
                "[%s-SCAN][PHASE-B] Processing %d/%d: %s",
                variable_type,
                idx,
                len(all_time_limit_reactions),
                rxn_id,
            )

            # Sequential deep solve. Phase B is sequential (one MILP at a
            # time), so each solve gets the FULL machine via
            # get_sequential_thread_budget — NOT num_processes (the
            # worker count, which would be way too small).
            from stoika.utils.threads import (
                get_sequential_thread_budget as _seq_budget,
            )

            reaction_id, max_val, min_val = _sequential_deep_solve_reaction(
                reaction_id=rxn_id,
                variable_type=variable_type,
                model_filepath=tmp_model_filepath,
                solver_name=solver_name,
                solver_config=deep_config,
                warm_start_basis=warm_start_basis,
                log_level=log_level,
                all_nu_ids=all_nu_ids or [],
                fixed_present_ids=fixed_present_ids or set(),
                fixed_absent_ids=fixed_absent_ids or set(),
                z_star=z_star,
                optimality_slack=optimality_slack,
                available_threads=_seq_budget(),
            )

            # Store result
            key_max = f"max_{variable_type.lower()}"
            key_min = f"min_{variable_type.lower()}"
            scan_results[reaction_id] = {key_max: max_val, key_min: min_val}

            phase_b_completed += 1
            rxn_elapsed = time.time() - rxn_start

            # Calculate Phase B metrics
            phase_b_elapsed = time.time() - phase_b_start
            phase_b_rate = (
                phase_b_completed / phase_b_elapsed if phase_b_elapsed > 0 else 0
            )
            phase_b_remaining = len(all_time_limit_reactions) - phase_b_completed
            phase_b_eta = phase_b_remaining / phase_b_rate if phase_b_rate > 0 else 0

            logger.info(
                "[%s-SCAN][PHASE-B] Completed %d/%d (%.1f%%) in %.2fs | "
                "Avg: %.2fs/rxn | Phase B ETA: %.1fs",
                variable_type,
                phase_b_completed,
                len(all_time_limit_reactions),
                (phase_b_completed / len(all_time_limit_reactions)) * 100,
                rxn_elapsed,
                phase_b_elapsed / phase_b_completed if phase_b_completed > 0 else 0,
                phase_b_eta,
            )

            # Update progress callback (Phase B portion)
            if progress_callback:
                phase_a_weight = 0.8
                phase_b_weight = 0.2
                overall_progress = (
                    phase_a_weight
                    + (phase_b_completed / len(all_time_limit_reactions))
                    * phase_b_weight
                )
                progress_callback(overall_progress)

        phase_b_elapsed = time.time() - phase_b_start
        phase_b_avg = (
            phase_b_elapsed / len(all_time_limit_reactions)
            if all_time_limit_reactions
            else 0
        )

        logger.info("=" * 80)
        logger.info("[%s-SCAN] PHASE B COMPLETE", variable_type)
        logger.info("=" * 80)
        logger.info(
            "[%s-SCAN] Deep-solved: %d reactions",
            variable_type,
            len(all_time_limit_reactions),
        )
        logger.info(
            "[%s-SCAN] Phase B time: %.2fs (%.2fs/rxn avg)",
            variable_type,
            phase_b_elapsed,
            phase_b_avg,
        )
        logger.info("=" * 80)

    # Final summary
    final_elapsed = time.time() - start_time
    final_rate = total_reactions / final_elapsed if final_elapsed > 0 else 0

    logger.info("=" * 80)
    logger.info("[%s-SCAN] SCAN COMPLETE (BOTH PHASES)", variable_type)
    logger.info("=" * 80)
    logger.info("[%s-SCAN] Total reactions: %d", variable_type, total_reactions)
    logger.info(
        "[%s-SCAN]   Phase A (parallel): %d reactions",
        variable_type,
        completed_reactions,
    )
    logger.info(
        "[%s-SCAN]   Phase B (sequential): %d reactions",
        variable_type,
        len(all_time_limit_reactions),
    )
    logger.info(
        "[%s-SCAN] Total time: %.2fs (%.2f rxn/s overall)",
        variable_type,
        final_elapsed,
        final_rate,
    )
    if all_time_limit_reactions:
        logger.info(
            "[%s-SCAN]   Phase A: %.2fs (%.2f rxn/s)",
            variable_type,
            phase_a_elapsed,
            phase_a_rate,
        )
        logger.info(
            "[%s-SCAN]   Phase B: %.2fs (%.2fs/rxn)",
            variable_type,
            phase_b_elapsed,
            phase_b_avg,
        )
    logger.info("=" * 80)

    return scan_results


def _run_fused_directionality_scan(
    *,
    reaction_ids: list[str],
    tmp_model_filepath: str,
    solver_name: str,
    solver_config: SolverConfig,
    warm_start_basis: dict,
    processes: int,
    chunk_size: int,
    log_level: int,
    fu_progress_callback: Callable[[float], None],
    bu_progress_callback: Callable[[float], None],
    cancellation_event: Event | None = None,
    all_nu_ids: list[str] | None = None,
    fixed_present_ids: set[str] | None = None,
    fixed_absent_ids: set[str] | None = None,
    z_star: float = 0.0,
    optimality_slack: float = 0.0,
    directionality_strategy: str = "proof_first",
    proof_phase_time_limit_sec: float = 180.0,
    incumbent_phase_time_limit_sec: float = 300.0,
    concurrent_mip_count: int = 1,
) -> tuple[dict, dict]:
    """
    Single-pool Phase-A directionality scan that runs the FUSED probe
    worker — each worker handles BOTH FU and BU per reaction in one
    loaded model.

    Replaces the dual-pool topology used by ``_run_scan`` for the
    probe-based strategies. Benefits:

      • Half the model loads vs. dual-pool (one ``gp.read()`` per
        worker, not one per FU worker AND one per BU worker).
      • Persistent NU pins (always-present → 0, always-absent → 1) are
        applied once and reused across all four probes per reaction.
      • Same-reaction FU=0 / BU=1 / BU=0 probes warm-start from the
        FU=1 probe's B&B state inside the same loaded Gurobi model.
      • Full ``processes`` budget instead of ``processes // 2`` per side.

    Phase B (sequential deep solve) is dispatched per ``(rid,
    variable_type)`` pair — only the side that hit a time limit is
    re-solved, leaving the other side's Phase-A answer intact.

    Returns the same ``(fu_scan_results, bu_scan_results)`` shape as the
    legacy dual-pool path so the caller in ``persistent_variable_scan``
    needs no changes.
    """
    from stoika.analysis.persistent_scan_worker import (
        _directionality_probe_chunk_worker,
        _sequential_deep_solve_reaction,
    )
    from stoika.utils.threads import (
        compute_scan_worker_layout,
    )

    reaction_chunks = list(chunked(reaction_ids, chunk_size))
    total_reactions = len(reaction_ids)
    total_chunks = len(reaction_chunks)

    # Fallback when caller didn't pass `processes`: auto-derive from the
    # canonical machine-agnostic layout (max workers @ ≥4 threads each)
    # rather than `calculate_optimal_processes`, which is the legacy
    # complexity-aware FVA helper that returns ~cpu_count workers and
    # would oversubscribe with the per-worker scan_threads_per_worker=4.
    num_processes = (
        processes if processes is not None else compute_scan_worker_layout()[0]
    )

    fu_results: dict[str, dict[str, float | None]] = {}
    bu_results: dict[str, dict[str, float | None]] = {}
    # (rid, variable_type) pairs needing Phase B
    fu_time_limit: list[str] = []
    bu_time_limit: list[str] = []

    completed_reactions = 0
    completed_chunks = 0
    start_time = time.time()
    last_log_time = start_time
    log_interval = 5.0

    logger.info("=" * 80)
    logger.info("[FUSED-SCAN] PHASE A: FAST PARALLEL FU+BU SCAN")
    logger.info("=" * 80)
    logger.info("[FUSED-SCAN] Total reactions: %d", total_reactions)
    logger.info("[FUSED-SCAN] Chunks: %d (size: %d)", total_chunks, chunk_size)
    logger.info("[FUSED-SCAN] Worker processes: %d", num_processes)
    logger.info(
        "[FUSED-SCAN] Per-probe time limits: proof=%.0fs, incumbent=%.0fs",
        proof_phase_time_limit_sec,
        incumbent_phase_time_limit_sec,
    )
    logger.info("=" * 80)

    tasks = [
        {
            "reaction_id_chunk": chunk,
            "model_filepath": tmp_model_filepath,
            "solver_name": solver_name,
            "solver_config": solver_config,
            "log_level": log_level,
            "all_nu_ids": all_nu_ids or [],
            "fixed_present_ids": fixed_present_ids or set(),
            "fixed_absent_ids": fixed_absent_ids or set(),
            "z_star": z_star,
            "optimality_slack": optimality_slack,
            "directionality_strategy": directionality_strategy,
            "proof_phase_time_limit_sec": proof_phase_time_limit_sec,
            "incumbent_phase_time_limit_sec": incumbent_phase_time_limit_sec,
            "concurrent_mip_count": concurrent_mip_count,
        }
        for chunk in reaction_chunks
    ]

    with _spawn_executor(max_workers=num_processes) as executor:
        future_to_chunk = {
            executor.submit(_directionality_probe_chunk_worker, **task): task[
                "reaction_id_chunk"
            ]
            for task in tasks
        }

        for future in concurrent.futures.as_completed(future_to_chunk):
            if cancellation_event and cancellation_event.is_set():
                logger.warning("[FUSED-SCAN] Cancellation requested")
                executor.shutdown(wait=False, cancel_futures=True)
                break

            try:
                chunk_results, chunk_tl_pairs = future.result()
            except Exception as e:
                logger.exception("[FUSED-SCAN] Chunk failed", exc_info=e)
                continue

            # Unpack the fused (rid, max_fu, min_fu, max_bu, min_bu) tuples.
            # Each side may be None if THAT side hit a time limit; the
            # other side's answers stay intact.
            for rid, max_fu, min_fu, max_bu, min_bu in chunk_results:
                if max_fu is not None or min_fu is not None:
                    fu_results[rid] = {"max_fu": max_fu, "min_fu": min_fu}
                if max_bu is not None or min_bu is not None:
                    bu_results[rid] = {"max_bu": max_bu, "min_bu": min_bu}

            for rid, vt in chunk_tl_pairs:
                if vt == "FU":
                    fu_time_limit.append(rid)
                elif vt == "BU":
                    bu_time_limit.append(rid)

            chunk_total = len(chunk_results)
            completed_reactions += chunk_total
            completed_chunks += 1

            current_time = time.time()
            elapsed = current_time - start_time
            rate = completed_reactions / elapsed if elapsed > 0 else 0
            remaining = total_reactions - completed_reactions
            eta = remaining / rate if rate > 0 else 0
            progress_pct = (completed_reactions / total_reactions) * 100

            if (current_time - last_log_time >= log_interval) or (
                completed_chunks == total_chunks
            ):
                logger.info(
                    "[FUSED-SCAN][PHASE-A] Progress: %d/%d chunks "
                    "(%d/%d rxns, %.1f%%) | Rate: %.2f rxn/s "
                    "(4 probes/rxn) | Elapsed: %.1fs | ETA: %.1fs | "
                    "FU time-limit: %d | BU time-limit: %d",
                    completed_chunks,
                    total_chunks,
                    completed_reactions,
                    total_reactions,
                    progress_pct,
                    rate,
                    elapsed,
                    eta,
                    len(fu_time_limit),
                    len(bu_time_limit),
                )
                last_log_time = current_time

            # Drive both side callbacks at the same fraction (the fused
            # worker advances FU and BU together for any given reaction).
            fraction = completed_reactions / total_reactions
            phase_a_weight = 0.8 if (fu_time_limit or bu_time_limit) else 1.0
            try:
                fu_progress_callback(fraction * phase_a_weight)
                bu_progress_callback(fraction * phase_a_weight)
            except Exception:
                pass

    phase_a_elapsed = time.time() - start_time
    phase_a_rate = completed_reactions / phase_a_elapsed if phase_a_elapsed > 0 else 0
    logger.info("=" * 80)
    logger.info("[FUSED-SCAN] PHASE A COMPLETE")
    logger.info("=" * 80)
    logger.info(
        "[FUSED-SCAN] Solved (Phase A): %d reactions × 4 probes = %d probes",
        completed_reactions,
        completed_reactions * 4,
    )
    logger.info(
        "[FUSED-SCAN] FU time-limit retries: %d",
        len(fu_time_limit),
    )
    logger.info(
        "[FUSED-SCAN] BU time-limit retries: %d",
        len(bu_time_limit),
    )
    logger.info(
        "[FUSED-SCAN] Phase A time: %.2fs (%.2f rxn/s)",
        phase_a_elapsed,
        phase_a_rate,
    )
    logger.info("=" * 80)

    # ----------------------------------------------------------------------
    # PHASE B: sequential deep-solve for time-limit pairs (per VT)
    # ----------------------------------------------------------------------
    if fu_time_limit or bu_time_limit:
        from stoika.solvers.config import SolverConfig as _SolverConfig
        from stoika.utils.threads import (
            get_sequential_thread_budget as _seq_budget,
        )

        deep_config = _SolverConfig(
            time_limit_sec=(solver_config.time_limit_sec or 120) * 3,
            milp_gap_relative=solver_config.milp_gap_relative,
            milp_integer_feasibility_tolerance=solver_config.milp_integer_feasibility_tolerance,
            lp_feasibility_tolerance=solver_config.lp_feasibility_tolerance,
            lp_optimality_tolerance=solver_config.lp_optimality_tolerance,
            solver_specific_params=(
                solver_config.solver_specific_params.copy()
                if solver_config.solver_specific_params
                else {}
            ),
        )

        for variable_type, retry_list, results_dict in (
            ("FU", fu_time_limit, fu_results),
            ("BU", bu_time_limit, bu_results),
        ):
            if not retry_list:
                continue
            logger.info("=" * 80)
            logger.info(
                "[FUSED-SCAN] PHASE B (%s): SEQUENTIAL DEEP SOLVE on %d reactions",
                variable_type,
                len(retry_list),
            )
            logger.info("=" * 80)
            phase_b_start = time.time()
            for idx, rid in enumerate(retry_list, 1):
                logger.info(
                    "[FUSED-SCAN][%s][PHASE-B] %d/%d: %s",
                    variable_type,
                    idx,
                    len(retry_list),
                    rid,
                )
                # Sequential phase: this single MILP gets the full
                # machine, not the worker count.
                rid_back, max_val, min_val = _sequential_deep_solve_reaction(
                    reaction_id=rid,
                    variable_type=variable_type,
                    model_filepath=tmp_model_filepath,
                    solver_name=solver_name,
                    solver_config=deep_config,
                    warm_start_basis=warm_start_basis,
                    log_level=log_level,
                    all_nu_ids=all_nu_ids or [],
                    fixed_present_ids=fixed_present_ids or set(),
                    fixed_absent_ids=fixed_absent_ids or set(),
                    z_star=z_star,
                    optimality_slack=optimality_slack,
                    available_threads=_seq_budget(),
                )
                key_max = f"max_{variable_type.lower()}"
                key_min = f"min_{variable_type.lower()}"
                results_dict[rid_back] = {key_max: max_val, key_min: min_val}
            phase_b_elapsed = time.time() - phase_b_start
            logger.info(
                "[FUSED-SCAN][%s][PHASE-B] Completed %d reactions in %.2fs",
                variable_type,
                len(retry_list),
                phase_b_elapsed,
            )

    return fu_results, bu_results


def _run_concurrent_scans(
    reaction_ids: list[str],
    tmp_model_filepath: str,
    solver_name: str,
    solver_config: SolverConfig,
    warm_start_basis: dict,
    processes: int,
    chunk_size: int,
    log_level: int,
    fu_callback: Callable,
    bu_callback: Callable,
    cancellation_event: Event | None = None,
    all_nu_ids: list[str] | None = None,
    fixed_present_ids: set[str] | None = None,
    fixed_absent_ids: set[str] | None = None,
    z_star: float = 0.0,
    optimality_slack: float = 0.0,
    directionality_strategy: str = "proof_first",
    proof_phase_time_limit_sec: float = 180.0,
    incumbent_phase_time_limit_sec: float = 300.0,
    concurrent_mip_count: int = 1,
) -> tuple[dict, dict]:
    """
    Run FU and BU scans concurrently in separate threads with enhanced progress tracking.

    This allows both directionality scans to proceed in parallel,
    making efficient use of available CPU resources.
    """
    half_processes = max(1, processes // 2) if processes else None

    total_reactions = len(reaction_ids)
    start_time = time.time()

    logger.info("=" * 80)
    logger.info("[CONCURRENT-SCAN] STARTING PARALLEL FU/BU SCANS")
    logger.info("=" * 80)
    logger.info("[CONCURRENT-SCAN] Total reactions: %d", total_reactions)
    logger.info(
        "[CONCURRENT-SCAN] Processes per scan: %d (total: %d)",
        half_processes or 0,
        processes,
    )
    logger.info("[CONCURRENT-SCAN] Running FU and BU scans in parallel...")
    logger.info("=" * 80)

    # Shared state for progress tracking
    progress_state = {
        "fu_completed": 0,
        "bu_completed": 0,
        "start_time": start_time,
        "last_log_time": start_time,
    }
    import threading

    progress_lock = threading.Lock()

    def fu_progress_wrapper(fraction: float):
        """Wrapper for FU progress that logs combined progress."""
        with progress_lock:
            progress_state["fu_completed"] = int(fraction * total_reactions)
            _log_combined_progress(progress_state, total_reactions, "FU updated")
        fu_callback(fraction)

    def bu_progress_wrapper(fraction: float):
        """Wrapper for BU progress that logs combined progress."""
        with progress_lock:
            progress_state["bu_completed"] = int(fraction * total_reactions)
            _log_combined_progress(progress_state, total_reactions, "BU updated")
        bu_callback(fraction)

    def _log_combined_progress(state: dict, total: int, trigger: str):
        """Log combined progress from both scans."""
        current_time = time.time()
        # Log every 5 seconds or on completion
        if (current_time - state["last_log_time"] >= 5.0) or (
            state["fu_completed"] == total and state["bu_completed"] == total
        ):
            elapsed = current_time - state["start_time"]

            fu_pct = (state["fu_completed"] / total) * 100 if total > 0 else 0
            bu_pct = (state["bu_completed"] / total) * 100 if total > 0 else 0
            overall_pct = (fu_pct + bu_pct) / 2

            # Calculate rates
            fu_rate = state["fu_completed"] / elapsed if elapsed > 0 else 0
            bu_rate = state["bu_completed"] / elapsed if elapsed > 0 else 0

            # Calculate ETAs
            fu_remaining = total - state["fu_completed"]
            bu_remaining = total - state["bu_completed"]
            fu_eta = fu_remaining / fu_rate if fu_rate > 0 else 0
            bu_eta = bu_remaining / bu_rate if bu_rate > 0 else 0
            max_eta = max(fu_eta, bu_eta)  # Overall ETA is the slowest scan

            logger.info(
                "[CONCURRENT-SCAN] Overall: %.1f%% | Elapsed: %.1fs | ETA: %.1fs",
                overall_pct,
                elapsed,
                max_eta,
            )
            logger.info(
                "[CONCURRENT-SCAN]   FU: %d/%d (%.1f%%, %.2f rxn/s, ETA: %.1fs)",
                state["fu_completed"],
                total,
                fu_pct,
                fu_rate,
                fu_eta,
            )
            logger.info(
                "[CONCURRENT-SCAN]   BU: %d/%d (%.1f%%, %.2f rxn/s, ETA: %.1fs)",
                state["bu_completed"],
                total,
                bu_pct,
                bu_rate,
                bu_eta,
            )

            state["last_log_time"] = current_time

    logger.info(
        "[CONCURRENT-SCAN] Directionality strategy: %s "
        "(proof_phase=%.0fs, incumbent_phase=%.0fs, concurrent_mip=%d)",
        directionality_strategy,
        proof_phase_time_limit_sec,
        incumbent_phase_time_limit_sec,
        concurrent_mip_count,
    )

    use_fused_pool = directionality_strategy in (
        "proof_first",
        "proof_first_concurrent",
    )

    if use_fused_pool:
        # Fused single-pool path: each worker handles BOTH FU and BU per
        # reaction in one loaded model. Halves model loads, reuses the
        # persistent NU pins across all four probes per reaction, and
        # gives us the full ``processes`` budget instead of splitting it.
        logger.info(
            "[CONCURRENT-SCAN] Fused pool: %d workers, 4 probes/reaction "
            "(FU=1, FU=0, BU=1, BU=0) on a single loaded model per worker",
            processes or 0,
        )
        fu_results, bu_results = _run_fused_directionality_scan(
            reaction_ids=reaction_ids,
            tmp_model_filepath=tmp_model_filepath,
            solver_name=solver_name,
            solver_config=solver_config,
            warm_start_basis=warm_start_basis,
            processes=processes,
            chunk_size=chunk_size,
            log_level=log_level,
            fu_progress_callback=fu_progress_wrapper,
            bu_progress_callback=bu_progress_wrapper,
            cancellation_event=cancellation_event,
            all_nu_ids=all_nu_ids,
            fixed_present_ids=fixed_present_ids,
            fixed_absent_ids=fixed_absent_ids,
            z_star=z_star,
            optimality_slack=optimality_slack,
            directionality_strategy=directionality_strategy,
            proof_phase_time_limit_sec=proof_phase_time_limit_sec,
            incumbent_phase_time_limit_sec=incumbent_phase_time_limit_sec,
            concurrent_mip_count=concurrent_mip_count,
        )
    else:
        # Legacy dual-pool path: separate FU and BU pools running the
        # max-FU-as-objective + hard-Σ-NU-constraint formulation. Kept
        # behind the directionality_strategy flag for one release as opt-out.
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as executor:
            fu_future = executor.submit(
                _run_scan,
                reaction_ids,
                "FU",
                tmp_model_filepath,
                solver_name,
                solver_config,
                warm_start_basis,
                half_processes,
                chunk_size,
                log_level,
                fu_progress_wrapper,
                cancellation_event,
                all_nu_ids,
                fixed_present_ids,
                fixed_absent_ids,
                z_star,
                optimality_slack,
                directionality_strategy,
                proof_phase_time_limit_sec,
                incumbent_phase_time_limit_sec,
                concurrent_mip_count,
            )

            bu_future = executor.submit(
                _run_scan,
                reaction_ids,
                "BU",
                tmp_model_filepath,
                solver_name,
                solver_config,
                warm_start_basis,
                half_processes,
                chunk_size,
                log_level,
                bu_progress_wrapper,
                cancellation_event,
                all_nu_ids,
                fixed_present_ids,
                fixed_absent_ids,
                z_star,
                optimality_slack,
                directionality_strategy,
                proof_phase_time_limit_sec,
                incumbent_phase_time_limit_sec,
                concurrent_mip_count,
            )

            fu_results = fu_future.result()
            bu_results = bu_future.result()

    # Final summary
    final_elapsed = time.time() - start_time

    logger.info("=" * 80)
    logger.info("[CONCURRENT-SCAN] BOTH SCANS COMPLETE")
    logger.info("=" * 80)
    logger.info("[CONCURRENT-SCAN] Total time: %.2fs", final_elapsed)
    logger.info("[CONCURRENT-SCAN] FU results: %d reactions", len(fu_results))
    logger.info("[CONCURRENT-SCAN] BU results: %d reactions", len(bu_results))
    logger.info("=" * 80)

    return fu_results, bu_results


def _run_scan_with_optset_feasibility(
    reaction_ids_to_scan: list[str],
    tmp_model_filepath: str,
    solver_name: str,
    solver_config: SolverConfig,
    processes: int | None,
    chunk_size: int,
    log_level: int,
    nu_witness: dict[str, int],
    z_star: float,
    optimality_slack: float,
    progress_callback=None,
    cancellation_event=None,
    per_probe_time_limit_sec: float | None = None,
    min_scan_strategy: str = "two_pass",
    proof_phase_time_limit_sec: float = 180.0,
    incumbent_phase_time_limit_sec: float = 300.0,
    worker_log_file_template: str | None = None,
    concurrent_mip_count: int = 4,
    scan_label: str = "MIN",
) -> dict[str, str]:
    """
    Run MIN optimal-set feasibility scan with enhanced logging.

    This function coordinates the parallel MIN classification process,
    where each reaction is tested for feasibility at the optimal parsimony
    level when forced to the opposite state from the witness solution.

    Parameters
    ----------
    reaction_ids_to_scan : list[str]
        Reactions to classify
    tmp_model_filepath : str
        Path to serialized model file
    solver_name : str
        Solver name
    solver_config : SolverConfig
        Solver configuration
    processes : int or None
        Number of parallel processes (None for auto)
    chunk_size : int
        Reactions per chunk
    log_level : int
        Logging level for workers
    nu_witness : dict[str, int]
        Witness NU assignment (0 or 1 for each reaction)
    z_star : float
        Optimal parsimony value (max NU sum)
    optimality_slack : float
        Allowed deviation from optimal parsimony
    progress_callback : callable, optional
        Progress callback function
    cancellation_event : Event, optional
        Cancellation signal

    Returns
    -------
    dict[str, str]
        Classification results:
        {
            reaction_id: 'always_present' | 'always_absent' | 'optional' | 'undefined'
        }

    """
    from stoika.analysis.persistent_scan_worker import (
        _min_optimal_set_scan_chunk_worker,
    )
    from stoika.utils.threads import (
        compute_scan_worker_layout,
    )

    reaction_chunks: list[list[str]] = list(chunked(reaction_ids_to_scan, chunk_size))
    total_chunks = len(reaction_chunks)

    logger.info("[%s-SCAN] ========== STARTING FEASIBILITY SCAN ==========", scan_label)
    logger.info(
        "[%s-SCAN] Reactions: %d | Chunks: %d (size=%d)",
        scan_label,
        len(reaction_ids_to_scan),
        total_chunks,
        chunk_size,
    )
    logger.info(
        "[%s-SCAN] Z*=%.4f | Slack=%.4f | Processes=%s",
        scan_label,
        z_star,
        optimality_slack,
        processes or "auto",
    )

    # Same fallback as _run_scan / _run_fused_directionality_scan: when
    # caller didn't pass `processes`, use the canonical machine-agnostic
    # layout (max workers @ ≥4 threads each).
    num_processes = (
        processes if processes is not None else compute_scan_worker_layout()[0]
    )
    logger.info("[%s-SCAN] Using %d worker processes", scan_label, num_processes)

    # Per-probe TimeLimit override. The PRIMARY master solve at the top
    # of this function continues to use the original `solver_config`
    # (which may need 1-2 minutes on iML1515-scale models). This
    # tightened copy is used ONLY for the per-reaction probes — a
    # single hard reaction at the default 7200s TimeLimit can wedge a
    # worker for 2hr.
    worker_solver_config = solver_config
    if per_probe_time_limit_sec is not None and per_probe_time_limit_sec > 0:
        worker_solver_config = solver_config.model_copy(
            update={"time_limit_sec": float(per_probe_time_limit_sec)}
        )
        logger.info(
            "[%s-SCAN] Per-probe TimeLimit override: %.1fs (master "
            "solve still uses %s)",
            scan_label,
            per_probe_time_limit_sec,
            solver_config.time_limit_sec,
        )

    # Prepare tasks with chunk indices
    tasks: list[tuple] = [
        (
            chunk,
            tmp_model_filepath,
            solver_name,
            worker_solver_config,
            nu_witness,
            z_star,
            optimality_slack,
            log_level,
            idx,
            total_chunks,
        )
        for idx, chunk in enumerate(reaction_chunks)
    ]

    scan_results: dict[str, str] = {}
    total_reactions = len(reaction_ids_to_scan)
    completed_reactions = 0
    completed_chunks = 0
    start_time = time.time()

    with _spawn_executor(max_workers=num_processes) as executor:
        future_to_chunk = {
            executor.submit(
                _min_optimal_set_scan_chunk_worker,
                task[0],  # reaction_id_chunk
                model_filepath=task[1],
                solver_name=task[2],
                solver_config=task[3],
                nu_witness=task[4],
                z_star=task[5],
                optimality_slack=task[6],
                log_level=task[7],
                chunk_index=task[8],
                total_chunks=task[9],
                min_scan_strategy=min_scan_strategy,
                proof_phase_time_limit_sec=proof_phase_time_limit_sec,
                incumbent_phase_time_limit_sec=incumbent_phase_time_limit_sec,
                worker_log_file_template=worker_log_file_template,
                concurrent_mip_count=concurrent_mip_count,
                scan_label=scan_label,
            ): (task[0], task[8])
            for task in tasks
        }

        logger.info("[%s-SCAN] Submitted %d chunks", scan_label, len(future_to_chunk))

        for future in concurrent.futures.as_completed(future_to_chunk):
            if cancellation_event and cancellation_event.is_set():
                logger.warning("[%s-SCAN] Cancellation requested", scan_label)
                executor.shutdown(wait=False, cancel_futures=True)
                break

            chunk_data, chunk_idx = future_to_chunk[future]

            try:
                chunk_results: list[tuple[str, str]] = future.result()

                for rid, cls in chunk_results:
                    scan_results[rid] = cls

                completed_reactions += len(chunk_results)
                completed_chunks += 1

                # Progress metrics
                elapsed = time.time() - start_time
                rate = completed_reactions / elapsed if elapsed > 0 else 0
                eta = (total_reactions - completed_reactions) / rate if rate > 0 else 0
                pct = (completed_reactions / total_reactions) * 100

                # Count classifications
                present = sum(1 for c in scan_results.values() if c == "always_present")
                absent = sum(1 for c in scan_results.values() if c == "always_absent")
                optional = sum(1 for c in scan_results.values() if c == "optional")
                undefined = sum(1 for c in scan_results.values() if c == "undefined")

                logger.info(
                    "[%s-SCAN] Chunk %d/%d complete | %d/%d rxns (%.1f%%) | "
                    "%.2f rxn/s | ETA: %.1fs",
                    scan_label,
                    completed_chunks,
                    total_chunks,
                    completed_reactions,
                    total_reactions,
                    pct,
                    rate,
                    eta,
                )

                logger.info(
                    "[%s-SCAN] Present=%d (%.1f%%) | Absent=%d (%.1f%%) | Optional=%d (%.1f%%) | Undefined=%d (%.1f%%)",
                    scan_label,
                    present,
                    (present / completed_reactions * 100)
                    if completed_reactions
                    else 0.0,
                    absent,
                    (absent / completed_reactions * 100)
                    if completed_reactions
                    else 0.0,
                    optional,
                    (optional / completed_reactions * 100)
                    if completed_reactions
                    else 0.0,
                    undefined,
                    (undefined / completed_reactions * 100)
                    if completed_reactions
                    else 0.0,
                )

                if progress_callback:
                    progress_callback(completed_reactions / total_reactions)

            except Exception as e:
                logger.error(
                    "[%s-SCAN] Chunk %d failed: %s",
                    scan_label,
                    chunk_idx + 1,
                    str(e),
                    exc_info=True,
                )

    # Final summary
    elapsed = time.time() - start_time
    final_rate = total_reactions / elapsed if elapsed > 0 else 0

    present_final = sum(1 for c in scan_results.values() if c == "always_present")
    absent_final = sum(1 for c in scan_results.values() if c == "always_absent")
    optional_final = sum(1 for c in scan_results.values() if c == "optional")
    undefined_final = sum(1 for c in scan_results.values() if c == "undefined")

    logger.info("[%s-SCAN] ========== SCAN COMPLETE ==========", scan_label)
    logger.info("[%s-SCAN] Time: %.2fs (%.2f rxn/s)", scan_label, elapsed, final_rate)
    logger.info(
        "[%s-SCAN] Total: %d reactions classified", scan_label, len(scan_results)
    )
    logger.info(
        "[%s-SCAN]   Always-present: %d (%.1f%%)",
        scan_label,
        present_final,
        (present_final / len(scan_results)) * 100 if scan_results else 0,
    )
    logger.info(
        "[%s-SCAN]   Always-absent: %d (%.1f%%)",
        scan_label,
        absent_final,
        (absent_final / len(scan_results)) * 100 if scan_results else 0,
    )
    logger.info(
        "[%s-SCAN]   Optional: %d (%.1f%%)",
        scan_label,
        optional_final,
        (optional_final / len(scan_results)) * 100 if scan_results else 0,
    )
    # Bump undefined to WARNING when >0 so it surfaces above INFO-level chatter.
    # Phase 1 undefined is expected and feeds the refinement / strict passes;
    # the loud line tells the user how many still need post-processing.
    if undefined_final > 0:
        logger.warning(
            "[%s-SCAN]   Undefined: %d (%.1f%%) — will be retried by "
            "Phase 1-REFINE / Phase 1-STRICT.",
            scan_label,
            undefined_final,
            (undefined_final / len(scan_results)) * 100 if scan_results else 0,
        )
    else:
        logger.info(
            "[%s-SCAN]   Undefined: 0 (0.0%%) — all reactions classified in Phase 1.",
            scan_label,
        )

    return scan_results


# ============================================================================
# Main Persistent Variable Scan Function
# ============================================================================


def persistent_variable_scan(
    thermo_model: ThermoModel,
    objective_reaction_ids: list[str],
    solver_prototype: SolverInterface,
    base_problem: AbstractOptimizationProblem | None = None,
    solver_config: SolverConfig | None = None,
    processes: int | None = None,
    chunk_size: int = 16,
    progress_callback: Callable[[dict[str, Any]], None] | None = None,
    cancellation_event: Event | None = None,
    cardinality_optimality_gap: int = 0,
    cache_dir: Path | None = None,
    use_topology_preprocessing: bool = False,
    use_dorfman_group_testing: bool = False,
    dorfman_initial_group_size: int = 8,
    dorfman_num_processes: int = 1,
    use_activity_witness_in_scan: bool = True,
    per_probe_time_limit_sec: float | None = None,
    max_scan_reactions: int | None = None,
    sampling_seed: int = 42,
    min_scan_strategy: str = "two_pass",
    proof_phase_time_limit_sec: float = 180.0,
    incumbent_phase_time_limit_sec: float = 300.0,
    worker_log_file_template: str | None = None,
    concurrent_mip_count: int = 4,
    skip_directionality_scan: bool = False,
    min_strict_classification: bool = True,
    min_strict_time_limit_sec: float = 1800.0,
    min_strict_concurrent_mip: int = 2,
    directionality_strategy: str = "proof_first",
    # ---- Phase 1-REFINE tuning (Task B from the perturbations debugging) ----
    min_refine_proof_time_limit_sec: float = 30.0,
    min_refine_incumbent_time_limit_sec: float = 60.0,
    # ---- Phase 1-REFINE.C: aggregate certificate (2026-07-29) ----
    # ON by default: it is the only refine sub-phase that can PROVE
    # always_absent / always_present rather than only mine `optional`, and it
    # succeeds on instances where the per-reaction probe provably cannot make
    # progress (dual bound flat one unit on the wrong side of T). Measured on
    # the E. coli LB eta=0.80 compile: 704 of 717 undefined reactions certified
    # and 3 proven `optional` with explicit witnesses, where 19 h of
    # per-reaction probing had produced nothing at all.
    min_refine_use_aggregate_certificate: bool = True,
    min_refine_aggregate_chunk_size: int = 50,
    min_refine_aggregate_time_limit_sec: float = 1200.0,
    # Default flipped True -> False on 2026-07-28. The old default relabelled
    # every timed-out probe as `optional`, which is unfalsifiable from the
    # output JSON (no `undefined` key is written) and ALSO silently disabled
    # the STRICT pass below, the only one that raises instead of guessing.
    # Measured on the E. coli LB yield sweep: wherever REFINE actually
    # concluded, the undefined reactions turned out `always_absent` in 98-100 %
    # of cases (eta=0.70: 277/284; eta=0.90: 7/7) — the `optional` default was
    # empirically backwards. At eta=0.80, 751 probes timed out at 90 s each
    # (19 h of wall clock producing nothing) and were all defaulted to
    # `optional`, manufacturing a spurious spike in the compiled figure.
    # Callers that genuinely want the lenient behaviour pass True explicitly
    # (for example, the exchange-superset scan).
    min_refine_treat_undefined_as_optional: bool = False,
    # ---- Phase 1-REFINE accelerators (Tasks C + E — colleague brainstorm) ----
    # E: Solution-pool prepass — runs ONE MILP with PoolSearchMode=2 to
    #    enumerate multiple cardinality-optimal MOPHU witnesses, then mines
    #    the pool to classify undefined reactions as `optional` whenever
    #    both NU=0 and NU=1 are seen across pool entries. Proves no
    #    backbone classifications (only optional). Fast: 1 MILP for
    #    potentially dozens of classifications.
    #
    # Two-phase architecture (post 866553e analysis):
    #   • master_use_pool_prepass — pool mining at the MASTER witness
    #     solve, over the full reaction set. Default OFF: empirical
    #     break-even is ~1029 reactions classified vs. quick-master +
    #     fast probes; on iML1515-class TFBA the pool typically only
    #     classifies 40–80 reactions in 300 s, so the 4-min pool
    #     overhead loses to the 60–90 s quick master + parallel probes
    #     by ~3.5 minutes. Enable only if probes are budget-blocked.
    #   • min_refine_use_pool_prepass — pool mining at the REFINE
    #     phase, over the residual undefined set. Default ON: refine
    #     runs sequentially with full-thread MILPs over a small pool
    #     (typically 20–100 reactions on iML1515), so a pool prepass
    #     here is much cheaper and shaves wall-clock off the slowest
    #     per-reaction probes (lipid combinatorics).
    master_use_pool_prepass: bool = False,
    # PoolSolutions cap for the MASTER pool when master_use_pool_prepass=
    # True. Decoupled from min_refine_pool_size because the two pools run
    # over different reaction sets at different scales: the master pool
    # spans the full reaction set (typically 1300–2000 reactions on
    # iML1515/yeast8) and benefits from a large cap to mine many witnesses;
    # the refine pool runs over the residual undefined set (20–100
    # reactions) where 100 entries is already plenty.
    master_pool_size: int = 100,
    min_refine_use_pool_prepass: bool = True,
    min_refine_pool_size: int = 100,
    min_refine_pool_time_limit_sec: float = 120.0,
    # Time limit for the master witness solve, applied in both branches
    # (with and without pool). Default 300 s — long enough on iML1515-
    # class to find Z* AND (when pool is on) enumerate dozens of
    # witnesses; short enough to not silently chew hours when the master
    # MILP is genuinely hard. The accept-incumbent logic below handles
    # `time_limit` exits with a feasible incumbent (typically within
    # 0.1% of the LP relaxation bound on this problem class).
    #
    # Without this knob the master solve would inherit
    # active_cfg.time_limit_sec (= DEFAULT_MILP_CONFIG's 7200 s by
    # default in the standard MIN call path), which is too long.
    master_pool_time_limit_sec: float = 300.0,
    # C: Per-reaction probe strategy. "proof_first" (default) keeps the
    #    existing two-pass logic. "feasibility_first" reformulates each
    #    probe as a pure feasibility search — Σ NU ≥ T as hard
    #    constraint, dummy objective, SolutionLimit=1. Faster on hard
    #    LP-loose reactions (lipid combinatorics) but doesn't tighten
    #    proof side as aggressively.
    min_refine_strategy: str = "proof_first",
    # ---- Phase 1-REFINE directed batch-witness sub-phase ----
    # Two MOPHU MILPs (max Σ NU_undef and min Σ NU_undef) over the
    # remaining undefined set, sharing the optimal-cardinality polytope
    # (Σ NU ≥ T). Reactions with NU_r=1 in the max solve AND NU_r=0 in
    # the min solve are provably optional (witness for both states).
    # Default ON because the two solves are far cheaper than the per-
    # reaction loop they short-circuit. Default 60s/direction (120s
    # total) — tight enough not to dominate a refine pass, long enough
    # to actually reach optimality on the iML1515-class restricted
    # objective. Set to 0 (or `--no-min-refine-use-batch-witness`) to
    # skip and go straight to per-reaction probes.
    min_refine_use_batch_witness: bool = True,
    min_refine_batch_witness_time_limit_sec: float = 60.0,
    # Display label used in every log line emitted by this function and
    # the workers it spawns. The classifier machinery is reused by both
    # the DIME enumeration (over exchange reactions) and the MIN
    # enumeration (over internal reactions); without this label the
    # logs always say "MIN ..." even during DIME runs, which is
    # confusing. Set "DIME" / "MIN" / your label of choice — default
    # keeps the legacy MIN labels for strategy_runners.py and other
    # ad-hoc callers that don't pass it explicitly.
    scan_label: str = "MIN",
) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any], float]:
    """
    Perform two-phase persistent activity and directionality scan.

    This is the main entry point for comprehensive reaction activity analysis.
    It combines MIN classification (Phase 1) with directionality scanning (Phase 2)
    to provide complete information about reaction usage patterns.

    Phase 1 (MIN): Classifies reactions as always-present, always-absent, or optional
                     within the optimal (or p-optimal) parsimony set, using
                     feasibility-at-Z* checks (one feasibility solve per reaction).

    Phase 2: For reactions that can be active (always-present & optional), determine
             directionality by scanning FU and BU.

    Parameters
    ----------
    thermo_model : ThermoModel
        The thermodynamic metabolic model
    objective_reaction_ids : list[str]
        Reaction IDs to analyze for activity patterns
    solver_prototype : SolverInterface
        Solver interface instance (used to create worker solvers)
    base_problem : AbstractOptimizationProblem, optional
        Base TFBA problem (if None, builds from scratch)
    solver_config : SolverConfig, optional
        Solver configuration (default: DEFAULT_MILP_CONFIG)
    processes : int, optional
        Number of parallel processes (None for auto-detection)
    chunk_size : int, optional
        Number of reactions per worker chunk (default: 16)
    progress_callback : callable, optional
        Callback for progress updates: callback(progress_state: dict)
    cancellation_event : Event, optional
        Threading event to signal cancellation
    cardinality_optimality_gap : int, optional
        Allowed deviation from optimal parsimony (default: 0)
        If Z* is optimal, allows solutions with NU sum >= Z* - gap
    cache_dir : Path, optional
        Directory for caching intermediate results
    use_topology_preprocessing : bool, optional
        If True, run null-space-based preprocessing before Phase 1 to
        (a) pre-classify structurally blocked reactions as ``always_absent``
        and (b) collapse enzyme subsets (fully coupled reaction groups) so
        only one representative per subset is scanned. Classifications are
        then propagated to all members. Default: False (preserves legacy
        behaviour).
    use_dorfman_group_testing : bool, optional
        If True, replace the per-reaction Phase-1 feasibility scan with a
        Dorfman group-testing scheme. Each MILP asks "can **any** reaction
        in this group flip from its witness?" — infeasible groups classify
        all members as fixed in one shot; feasible groups are binary-split
        until singletons are reached. Implies single-process execution for
        the group-test pass. Default: False.
    dorfman_initial_group_size : int, optional
        Starting partition size when ``use_dorfman_group_testing`` is True.
        Default: 8 (typically good when the optional-reaction fraction is
        5–15%).
    dorfman_num_processes : int, optional
        When > 1, run the Dorfman scan with a process pool of this size
        (each worker owns its own persistent ``GurobiInterface``). Default
        1 = the legacy sequential single-solver path. Has no effect when
        ``use_dorfman_group_testing`` is False.

    Returns
    -------
    final_always_present : dict[str, dict]
        Reactions that are always active in optimal solutions
        Structure: {reaction_id: {'status': 'always_present', 'fwd_possible': bool, 'bwd_possible': bool}}
    final_always_absent : dict[str, dict]
        Reactions that are always inactive in optimal solutions
        Structure: {reaction_id: {'status': 'always_absent'}}
    final_optional : dict[str, dict]
        Reactions that can be active or inactive
        Structure: {reaction_id: {'status': 'optional', 'fwd_possible': bool, 'bwd_possible': bool}}
    z_star : float
        Optimal parsimony value (maximum NU sum)

    Examples
    --------
    >>> from stoika.analysis.parsimony.reaction_activity import (
    ...     persistent_variable_scan,
    ... )
    >>> from stoika.analysis.parsimony.reaction_activity import (
    ...     PersistentScanProgressTracker,
    ... )
    >>>
    >>> tracker = PersistentScanProgressTracker(use_tqdm=True)
    >>>
    >>> always_present, always_absent, optional, z_star = persistent_variable_scan(
    ...     thermo_model=model,
    ...     objective_reaction_ids=internal_rxn_ids,
    ...     solver_prototype=solver,
    ...     cardinality_optimality_gap=0,
    ...     progress_callback=tracker,
    ...     cache_dir=Path("./cache"),
    ... )
    >>>
    >>> tracker.close()
    >>>
    >>> print(f"Z* = {z_star}")
    >>> print(f"Always present: {len(always_present)}")
    >>> print(f"Always absent: {len(always_absent)}")
    >>> print(f"Optional: {len(optional)}")

    Notes
    -----
    The MIN method provides rigorous classification by testing feasibility
    at the optimal parsimony level. This is more efficient than traditional
    backbone analysis for large models.

    Caching significantly speeds up repeated analyses. The cache includes:
    - Phase 1 NU classification results
    - Phase 2 FU/BU directionality results
    - Phase 1 checkpoint for resuming interrupted runs

    Progress callback receives a dictionary with detailed progress information
    including current phase, completion counts, and time estimates.

    """
    from stoika.optim import (
        OptimizationObjective,
        ProblemBuilder,
    )

    from .alternative_states import create_activity_witness_constraints

    # Progress tracking setup
    progress_state = {
        "phase": "initialization",
        "total_reactions": len(objective_reaction_ids),
        "phase_1_completed": 0,
        "phase_2_fu_completed": 0,
        "phase_2_bu_completed": 0,
        "phase_2_total_reactions": 0,
        "total_chunks_phase_1": 0,
        "total_chunks_phase_2_fu": 0,
        "total_chunks_phase_2_bu": 0,
        "completed_chunks_phase_1": 0,
        "completed_chunks_phase_2_fu": 0,
        "completed_chunks_phase_2_bu": 0,
        "overall_progress": 0.0,
        "current_operation": "Starting analysis...",
        "start_time": time.time(),
        "estimated_completion": None,
    }

    def update_progress(operation: str | None = None):
        """Update progress state and call callback."""
        if operation:
            progress_state["current_operation"] = operation

        phase1_weight = 0.4
        phase2_weight = 0.6

        if progress_state["phase"] == "initialization":
            progress_state["overall_progress"] = 0.0
        elif progress_state["phase"] == "phase_1":
            n = progress_state["total_reactions"]
            if n > 0:
                p1 = progress_state["phase_1_completed"] / n
                progress_state["overall_progress"] = phase1_weight * p1
        elif progress_state["phase"] == "phase_2":
            p1_done = phase1_weight
            n2 = progress_state["phase_2_total_reactions"]
            if n2 > 0:
                fu_p = progress_state["phase_2_fu_completed"] / n2
                bu_p = progress_state["phase_2_bu_completed"] / n2
                progress_state["overall_progress"] = p1_done + phase2_weight * (
                    (fu_p + bu_p) / 2.0
                )

        elapsed = time.time() - progress_state["start_time"]
        if progress_state["overall_progress"] > 0.05:
            total_est = elapsed / progress_state["overall_progress"]
            progress_state["estimated_completion"] = (
                progress_state["start_time"] + total_est
            )

        if progress_callback:
            try:
                progress_callback(progress_state.copy())
            except TypeError:
                progress_callback(progress_state.get("overall_progress", 0.0))

    logger.info(
        f"Starting 2-phase persistent scan for {len(objective_reaction_ids)} reactions."
    )
    update_progress("Initializing problem setup...")

    # Build base problem
    if base_problem is None:
        builder = ProblemBuilder()
        master_problem = builder.build_tfba_problem(thermo_model)
    else:
        master_problem = base_problem.copy()

    # ---------------------------------------------------------------------
    # Activity-witness indicators (FU=1 ⇒ F≥ε ; BU=1 ⇒ R≥ε)
    #
    # These prevent "ghost activity" — a solution where FU=1 with F=0,
    # or BU=1 with R=0 — by forcing the directional flux variable to
    # carry at least ε whenever its use-binary is on. Without them, the
    # upper-coupling constraints F ≤ UB·FU only enforce the FU=0 ⇒ F=0
    # direction, leaving the FU=1 ⇒ F≥ε direction unconstrained.
    #
    # Two formulations:
    #
    #   `use_activity_witness_in_scan = True`  (default, baseline)
    #     The full witness-equipped formulation is used for every scan
    #     MILP. Adds ~2N indicator constraints per probe but produces
    #     classifications that are correct without further validation.
    #
    #   `use_activity_witness_in_scan = False`  (lean relaxation +
    #                                            full validation)
    #     Skip the witness indicators in the scan MILPs. This is a
    #     SOUND RELAXATION: the lean feasible set is a superset of the
    #     witness-equipped feasible set. Therefore:
    #       - Lean infeasibility (PROVEN, not timed out) implies
    #         witness-equipped infeasibility — those classifications
    #         carry over directly.
    #       - Lean feasibility may be a *false positive*: a phantom
    #         solution with FU=1 and F=0 could exist in the lean
    #         model but be infeasible in the full model. Therefore
    #         every `optional` candidate from the lean scan is
    #         RE-VALIDATED in the witness-equipped formulation
    #         (Phase 1.5 below). Reactions that fail validation revert
    #         to their witness value (always_present or always_absent).
    #
    #     The classifications produced by the lean+validate pipeline
    #     are mathematically equivalent to the baseline. The lean
    #     formulation acts as a fast filter that pushes solver work
    #     onto a smaller, harder validation pass.
    #
    # WARNING: a per-reaction probe that times out without proving
    # infeasibility and without finding an incumbent at the threshold
    # is `undefined`, NOT `fixed`. The lean→fixed implication only
    # holds when infeasibility was actually PROVEN by the solver.
    # ---------------------------------------------------------------------
    # Activity-witness constraints are NO LONGER added globally to the
    # master MILP. The Big-M ε=1e-8 in those constraints sits in the
    # tolerance gray zone with FeasibilityTol=1e-9; adding ~1500 of
    # them globally created a configuration-dependent gray zone where
    # different Gurobi heuristic params (Cuts, MIPFocus, Heuristics)
    # produced different "optimal" Σ NU values on the SAME MILP (smoke
    # test: 6-9 unit spread on iML1515-class TFBA).
    #
    # The mathematically clean architecture is per-reaction-witness:
    # workers add F_WIT_r and R_WIT_r constraints ONLY for the
    # specific reaction r they're probing, then remove them. This caps
    # the cumulative tolerance leakage at one ε-coefficient per probe
    # instead of ~1500 globally. Master witness solve and pool prepass
    # become tolerance-clean.
    #
    # The `use_activity_witness_in_scan` flag is preserved for
    # back-compat but no longer drives anything at this site — the
    # per-reaction add/remove happens unconditionally in the workers.
    if use_activity_witness_in_scan:
        logger.info(
            "Activity-witness: per-reaction (added by each probe worker, "
            "scoped to single reaction). Master witness solve & pool "
            "prepass run without global witness — eliminates the "
            "config-dependent gray zone observed when ~1500 ε-coefficients "
            "compete with FeasibilityTol."
        )
    else:
        logger.info(
            "Activity-witness disabled entirely (use_activity_witness_in_scan=False). "
            "Lean scan: master solves cleanly; per-reaction probes also skip "
            "the witness — `optional` candidates may include ghost-FU witnesses, "
            "but this is sound for classification semantics."
        )

    # ========================================================================
    # Phase 1: MIN Classification
    # ========================================================================
    progress_state["phase"] = "phase_1"

    # Build objective: maximize sum of NU
    primary_obj_expr: dict[str, float] = {}
    for rxn_id in objective_reaction_ids:
        try:
            rxn = thermo_model.reactions.get_by_id(rxn_id)
            primary_obj_expr[rxn.not_use_variable_name] = 1.0
        except KeyError:
            logger.warning(f"Reaction '{rxn_id}' not found for NU objective.")

    master_problem.objective = OptimizationObjective(
        expression=primary_obj_expr, direction="max"
    )

    # Solve for Z* — the master witness solve. Two modes:
    #
    #   A) master_use_pool_prepass = False (default).
    #      Pure incumbent solve: one MILP, MIPFocus=1, no pool. Gives
    #      Z* + a single witness vector. Fast: 60–90 s on iML1515-class.
    #      Subsequent classification work is done by Phase 1 main scan
    #      (parallel per-reaction probes) and Phase 1-REFINE (sequential
    #      with optional pool prepass over the residual undefined set).
    #
    #   B) master_use_pool_prepass = True.
    #      Pool-enabled solve: PoolSearchMode=2 + PoolSolutions=N caps.
    #      One MILP gives Z* PLUS up to N alternative optimal-cardinality
    #      MOPHU witnesses. The pool is then mined to pre-classify
    #      reactions as `optional` whenever NU takes both 0 and 1 across
    #      pool entries. Adds ~master_pool_time_limit_sec of overhead
    #      (typically 300 s) but can short-circuit dozens of per-reaction
    #      probes. Empirical break-even on 18-worker setups is ~1029
    #      reactions classified — only worth it on hard instances where
    #      probes would otherwise dominate.
    #
    # Pool mining is NEVER applied at master when False — the residual
    # pool prepass at REFINE (gated separately on
    # min_refine_use_pool_prepass) is the cheaper substitute.
    solver = type(solver_prototype)()
    active_cfg = solver_config or DEFAULT_MILP_CONFIG
    solver.build_problem_from_abstract(master_problem, config=active_cfg)

    _pool_size = max(1, int(master_pool_size))
    _master_pool_tl = float(master_pool_time_limit_sec)
    # Common parameter contract for the master witness solve, applied in
    # both branches:
    #   • MIPFocus = 1 — incumbent emphasis. The master MILP is a pure
    #     witness solve (find ANY Σ NU = Z* assignment); incumbent-first
    #     B&B converges 2-4× faster than balanced default on iML1515-class.
    #   • TimeLimit = _master_pool_tl — caps wall-clock regardless of pool.
    #     Without this, both branches would inherit
    #     active_cfg.time_limit_sec (= DEFAULT_MILP_CONFIG's 7200 s default
    #     in the standard MIN call path), which would let a hard master
    #     MILP chew up to 2 hours before falling through to refine. The
    #     accept-incumbent logic below handles non-`optimal` exits when
    #     the cap fires.
    #   • Threads = full machine budget. The master MILP is sequential —
    #     it runs alone in the main process before any parallel scan
    #     worker spawns. active_cfg.solver_specific_params["gurobi"]
    #     ["Threads"] is the PER-WORKER quota the caller pinned for the
    #     parallel scan pool (typically 4 with 18 workers on a 72-core
    #     box, or 4×3=12 on a 12-core laptop). Inheriting that here
    #     starves the master at 4 threads on 72-core hardware, which on
    #     iML1515-class TFBA at MIPGap=1e-6 + NumericFocus=2 routinely
    #     hits the 300 s TimeLimit at non-`optimal` status. Mirrors the
    #     same fix applied to the REFINE phase.
    #
    # Pool branch additionally sets:
    #   • PoolSearchMode=2, PoolSolutions=N, PoolGap=1e-4, MIPGap=0 —
    #     systematic n-best enumeration at the optimal cardinality.
    #
    # Smoke test (post-55443c8) showed `MIPFocus=1` alone gives the same
    # Σ NU* as `MIPFocus=1 + Heuristics=0.5` on iML1515-class TFBA without
    # the global activity-witness. Dropping the explicit Heuristics
    # override — Gurobi's default is fine.
    try:
        from stoika.utils.threads import (
            get_sequential_thread_budget,
        )

        _master_threads = int(get_sequential_thread_budget())
    except Exception:
        _master_threads = 0  # 0 = let solver decide (full machine on Gurobi)
    try:
        solver.set_parameter("MIPFocus", 1)
        solver.set_parameter("TimeLimit", _master_pool_tl)
        if _master_threads > 0:
            solver.set_parameter("Threads", _master_threads)
    except Exception as _e:
        logger.warning(
            "[%s MASTER] Could not set MIPFocus/TimeLimit/Threads (%s); "
            "using solver/active_cfg defaults — master may run up to "
            "active_cfg.time_limit_sec (typically STRICT's 7200s) and "
            "may be starved at the per-worker thread quota.",
            scan_label,
            _e,
        )

    if master_use_pool_prepass:
        try:
            solver.set_parameter("PoolSearchMode", 2)
            solver.set_parameter("PoolSolutions", _pool_size)
            # PoolGap=1e-4 is intentionally TIGHT. Our objective is
            # integer-valued (Σ NU is a sum of binaries), so the next-best
            # integer Σ NU is 1.0 below Z* — far outside the 1e-4 fractional
            # gap. The setting therefore retains ONLY entries at Z* (the
            # optimal cardinality) rather than admitting near-optima.
            solver.set_parameter("PoolGap", 1e-4)
            # MIPGap=0 explicitly for PoolSearchMode=2. Per Gurobi docs
            # ("Optimality Gap" subsection of Solution Pool): a non-zero
            # MIPGap means the solver is allowed to declare the n-best
            # solutions found "the best" even when there might be better
            # ones within the gap. For our integer-cardinality MILP the
            # integer-step gap dominates so MIPGap=1e-6 is *effectively*
            # zero — but we set MIPGap=0 explicitly to (a) follow the
            # documented best practice for PoolSearchMode=2, and (b) make
            # the n-best semantics unambiguous in the cache contract.
            solver.set_parameter("MIPGap", 0.0)
        except Exception as _e:
            logger.warning(
                "[%s MASTER+POOL] Could not set pool params (%s); falling back "
                "to single-incumbent solve.",
                scan_label,
                _e,
            )
            _pool_size = 1
        logger.info(
            "[%s MASTER+POOL] config: PoolSearchMode=2, PoolSolutions=%d, "
            "PoolGap=1e-4, MIPGap=0, MIPFocus=1, TimeLimit=%.0fs, "
            "Threads=%s (sequential — full machine budget)",
            scan_label,
            _pool_size,
            _master_pool_tl,
            _master_threads if _master_threads > 0 else "solver-default",
        )
        update_progress("Solving primary NU optimization (pool-enabled) for Z*...")
    else:
        # Quick master solve — no pool. MIPFocus=1 + TimeLimit set above;
        # no further pool params. Pool mining (if requested) is deferred
        # to the refine phase where the residual undefined set is small
        # enough for pool overhead to pay off.
        # Reset pool size so downstream diagnostics show "no pool".
        _pool_size = 1
        logger.info(
            "[%s MASTER] config: MIPFocus=1, TimeLimit=%.0fs, "
            "Threads=%s (sequential — full machine budget), no pool "
            "(master_use_pool_prepass=False). Refine pool prepass "
            "(min_refine_use_pool_prepass) will run on the residual "
            "undefined set after Phase 1 main scan.",
            scan_label,
            _master_pool_tl,
            _master_threads if _master_threads > 0 else "solver-default",
        )
        update_progress("Solving primary NU optimization (quick master) for Z*...")
    sol_master = solver.optimize()

    # Accept the master+pool solve when it returned a feasible incumbent,
    # regardless of whether Gurobi proved optimality. The downstream MIN
    # scan only needs a valid Z* (a witness MOPHU at the optimal
    # cardinality polytope) — the proof of optimality is nice-to-have but
    # not essential. On iML1515-class TFBA at MIPGap=1e-6 / IntFeasTol=
    # 1e-9, time-limited incumbents are typically within 0.1% of the true
    # optimum (LP relaxation bound).
    #
    # Status-name coordination contract (post 2026-05-13 audit cycle in
    # gurobi_interface.py): the interface re-labels Gurobi's raw
    # ``TIME_LIMIT`` status based on whether a feasible incumbent exists:
    #
    #   • ``"time_limit_feasible"`` — TimeLimit hit AND ``SolCount > 0``
    #     (Gurobi found at least one feasible incumbent). This is the
    #     "usable incumbent, optimality not proven" case — the downstream
    #     MIN scan can use the incumbent's Z* and proceed.
    #   • ``"time_limit"``           — TimeLimit hit AND ``SolCount == 0``
    #     (no feasible incumbent at all). This is a true search failure;
    #     the MIN scan cannot proceed.
    #
    # The accepted-list must therefore include ``"time_limit_feasible"``
    # (has incumbent) and exclude bare ``"time_limit"`` (no incumbent).
    # We also accept ``"suboptimal"`` (warm-start exit) and
    # ``"objective_limit"`` (BestObjStop hit) which are also well-defined
    # incumbent-with-bound returns.
    #
    # The ``objective_value is None`` belt-and-braces check below is the
    # safety net for any future status-name change in the interface: if a
    # status not listed here somehow makes it through with a None
    # objective, we still refuse rather than silently feed garbage to the
    # MIN scan.
    _accepted = (
        "optimal",
        "suboptimal",
        "objective_limit",
        "time_limit_feasible",  # TimeLimit hit with usable incumbent
        "interrupted",  # SIGINT after a feasible solution
    )
    if sol_master.status not in _accepted or sol_master.objective_value is None:
        # Disambiguate failure mode in the error message so the user
        # knows whether to increase the budget, fix the model, or chase
        # an interface status-mapping regression.
        if sol_master.objective_value is None:
            _why = "no feasible incumbent was found"
        elif sol_master.status == "time_limit":
            _why = (
                "TimeLimit hit and Gurobi reported zero feasible incumbents "
                "(`SolCount == 0`)"
            )
        else:
            _why = (
                f"status {sol_master.status!r} is not in the accepted list "
                f"{_accepted!r} — possible status-name mismatch between the "
                "solver interface relabel and this accept-list"
            )
        raise RuntimeError(
            f"Primary NU optimization failed: {_why}. Either (a) increase "
            f"master_pool_time_limit_sec from the current "
            f"{_master_pool_tl:.0f}s, or (b) inspect the model for "
            "infeasibility (TFBA may have become infeasible after DIME-mask "
            "+ zero-flux removal), or (c) verify VVA bound-tightening has "
            "been applied on the union-constrained model."
        )

    # P1.3 RC1. The accept-list above admits `time_limit_feasible` and
    # `suboptimal`, so an UNCERTIFIED INCUMBENT becomes z* and every
    # classification on the resulting face inherits that. Measured on the
    # stored iML1515 M9 eta=0.90 leaf: the artifact records z* = 998, while the
    # same conditioned face solved to proof returns 1006 (optimal, gap 0, 151 s)
    # — an 8-unit shortfall accepted as the parsimony optimum, with only a
    # warning to mark it.
    #
    # The incumbent is still ACCEPTED here: screening is allowed to run on it,
    # and forbidding that would break the fast path for no gain. What changes
    # is that the face now carries its own certificate state, so a publication
    # consumer can refuse what a screening consumer may use.
    from stoika.analysis.activity_certification import (
        master_certificate_state as _master_certificate_state,
    )

    _bound_for_proof = getattr(sol_master, "best_bound", None)
    _master_state, _master_proof, _master_detail = _master_certificate_state(
        status=sol_master.status,
        incumbent=sol_master.objective_value,
        best_bound=_bound_for_proof,
        residuals_ok=True,   # the master's own residual audit lives in P1.3's certifier
    )
    master_certificate = {
        "master_certificate_state": _master_state,
        "master_certificate_method": _master_proof,
        "master_certificate_detail": _master_detail,
        "master_solver_status": sol_master.status,
        "master_incumbent": sol_master.objective_value,
        "master_best_bound": _bound_for_proof,
        "master_time_limit_sec": _master_pool_tl,
        "classification_universe_size": len(objective_reaction_ids),
        "objective_term_count": len(primary_obj_expr),
    }
    # Persisted, not merely logged. A log is overwritable and is exactly where
    # the earlier `[TIMEOUT-DEFAULTED]` marker went to die; a consumer that has
    # to decide whether a face is publishable needs the record on disk.
    if cache_dir is not None:
        try:
            _cert_path = Path(cache_dir) / "master_certificate.json"
            _cert_path.parent.mkdir(parents=True, exist_ok=True)
            _cert_path.write_text(json.dumps(master_certificate, indent=1, default=str))
        except Exception as _exc:      # never fail a scan over bookkeeping
            logger.warning("could not persist master certificate: %s", _exc)

    if _master_state != "certified":
        logger.error(
            "[MIN-SCAN] MASTER NOT CERTIFIED: %s. z*=%s is an INCUMBENT, not a "
            "proven parsimony optimum, so every classification derived from it "
            "is screening-only and not publication eligible. %s",
            _master_state,
            sol_master.objective_value,
            _master_detail,
        )

    # If we accepted a non-"optimal" status, log the MIP gap loudly so
    # the user can judge solution quality. The downstream MIN scan
    # will use this Z* as the optimality threshold T = Z* − slack —
    # if Z* is even slightly off, the per-reaction probes are testing
    # against the wrong polytope.
    if sol_master.status != "optimal":
        _bb = getattr(sol_master, "best_bound", None)
        _gap_str = "n/a"
        if _bb is not None and sol_master.objective_value is not None:
            _gap = abs(_bb - sol_master.objective_value) / max(
                abs(sol_master.objective_value), 1.0
            )
            _gap_str = f"{_gap:.2e}"
        logger.warning(
            "[%s MASTER+POOL] Accepting non-optimal status=%s with "
            "feasible incumbent objective=%.4f (best_bound=%s, MIP gap=%s). "
            "Downstream MIN scan uses this Z*; the proof-of-optimality "
            "would have been ideal but is not required for correctness. "
            "If the gap looks large, increase master_pool_time_limit_sec.",
            scan_label,
            sol_master.status,
            sol_master.objective_value,
            f"{_bb:.4f}" if _bb is not None else "n/a",
            _gap_str,
        )

    # ====================================================================
    # Defensive binary-integrality check (v8 2026-05-11).
    #
    # Gurobi's presolve can substitute a binary variable out of the
    # solved problem via a structural equality like ``USE_SUM: NU + FU +
    # BU = 1``; in degenerate regimes (e.g., where the activity-witness
    # ε-coupling carries no LP signal), the reconstructed value at
    # un-presolve time can land at ``-1`` or ``+2`` while the *presolved*
    # problem is solved at proven optimality. The validator's
    # ``binary_var_tolerance`` check would miss this when the suspect
    # binary's value satisfies ``val > binary_var_tolerance`` from the
    # other side (e.g., FU=-1 sits below zero, not above). See the
    # 2026-05-10 investigation of the FVA snap floor and binary values, and
    # the ``MasterIncumbentRejected`` docstring for the failure pathway.
    #
    # The FVA-snap-floor fix (v8 2026-05-10) closes the EAR180x pathway
    # but cannot prove the artefact never resurfaces on a different
    # reaction at a different yield/medium combination, so the check
    # stays as belt-and-braces. Applied only on non-`optimal` status to
    # avoid paying the iteration cost on the common proven-optimal path,
    # since the substitution artefact has only been observed when Gurobi
    # exits at ``time_limit`` with a presolve-reconstructed incumbent.
    if sol_master.status != "optimal":
        _binary_tol = float(
            getattr(active_cfg, "milp_integer_feasibility_tolerance", None) or 1e-9
        )
        _bin_violations = _check_master_incumbent_binary_integrality(
            sol_master.primals,
            thermo_model,
            tol=_binary_tol,
            scan_label=scan_label,
        )
        if _bin_violations:
            raise MasterIncumbentRejected(
                f"Master witness incumbent has {len(_bin_violations)} "
                f"NU/FU/BU binary variable(s) outside [0, 1] ± "
                f"{_binary_tol:.1e} (Gurobi presolve-substitution "
                f"artefact). Sample: "
                + ", ".join(
                    f"{v['variable_name']}={v['value']:+.6f}"
                    for v in _bin_violations[:3]
                )
                + ". The downstream Phase 1 MIN classification cannot "
                "trust this incumbent. Inspect the FVA snap floor "
                "(see analysis.variability_analysis.application."
                "ACTIVITY_THRESHOLD) — sub-activity-threshold reactions "
                "whose USE_SUM block survives the FVA pass are the "
                "typical trigger. Alternatively, retry with "
                "`Presolve=0` to disable Gurobi's substitution."
            )

    # Validate baseline solution
    is_valid_master, master_violations = validate_solution_feasibility(
        sol_master,
        master_problem,
        thermo_model,
        DEFAULT_VALIDATION_FEASIBILITY_TOLERANCE,
        DEFAULT_BINARY_VAR_TOLERANCE,
        DEFAULT_FLUX_ACTIVITY_VALIDATION_THRESHOLD,
    )

    if not is_valid_master:
        logger.critical(
            "Primary NU solution failed validation with %d violation(s).",
            len(master_violations),
        )
        try:
            with tempfile.NamedTemporaryFile(suffix=".lp", delete=False) as tf:
                solver.write_to_file(tf.name)
                logger.critical("Wrote invalid primary NU problem to %s", tf.name)
        except Exception:
            pass
        raise RuntimeError("Primary NU optimization solution did not pass validation.")

    z_star = float(sol_master.objective_value)
    warm_start_basis = solver.get_warm_start()
    logger.info(
        "Primary problem solved. Z* (Max NU Sum) = %.6f. (status=%s, "
        "best_bound=%s, mip_gap=%s)",
        z_star,
        sol_master.status,
        f"{getattr(sol_master, 'best_bound', None)}"
        if getattr(sol_master, "best_bound", None) is not None
        else "n/a",
        f"{abs(z_star - getattr(sol_master, 'best_bound', z_star)) / max(abs(z_star), 1.0):.2e}"
        if getattr(sol_master, "best_bound", None) is not None
        else "n/a",
    )

    # Pool-completeness diagnostic — Gurobi-only, only when master
    # used pool. Logs three quantities that together describe whether
    # the n-best pool enumeration is complete:
    #   - SolCount       : how many distinct solutions Gurobi retained.
    #   - PoolObjBound   : bound on UNDISCOVERED solutions' objectives.
    #                      For maximisation: any solution NOT in the pool
    #                      has objective ≤ PoolObjBound. With
    #                      PoolSearchMode=2, this is at least as tight as
    #                      ObjBound (and usually strictly tighter).
    #   - pool_complete  : True iff PoolObjBound == Z* — meaning every
    #                      undiscovered solution is no better than Z*,
    #                      so the entries we have ARE the true n-best.
    #                      False iff PoolObjBound > Z* — there could be
    #                      undiscovered solutions BETTER than the worst
    #                      pool entry but still ≤ Z* (only on time_limit;
    #                      not possible with status=optimal).
    # Per Gurobi docs (Solution Pool > Retrieving Solutions): "any
    # solutions having objective values that are at least as good as
    # PoolObjBound are among the best."
    # For the pool-mining classification (mark a reaction `optional` iff
    # its NU takes both 0 and 1 across pool entries), pool_complete=False
    # is OK — every retained entry is still a valid Σ NU = Z* witness;
    # we just may be missing some. The diagnostic warns the user so
    # they can decide whether to rerun with a larger PoolSolutions.
    if master_use_pool_prepass and solver.get_solver_name().lower() == "gurobi":
        try:
            _gp_m = solver._solver_problem  # type: ignore[attr-defined]
            _solcount = int(getattr(_gp_m, "SolCount", 0))
            _pool_obj_bound = float(getattr(_gp_m, "PoolObjBound", float("nan")))
            # For a MAXIMISATION objective at integer cardinality:
            # "complete" iff PoolObjBound ≤ Z* (the integer rounding
            # of `≤` is "next integer below Z*", i.e. Z* − 1 + ε; we
            # check against Z* − 0.5 to absorb solver float drift).
            _pool_complete = _pool_obj_bound <= z_star + 1e-9
            logger.info(
                "[%s MASTER+POOL] Pool stats: SolCount=%d, PoolObjBound=%.6f, "
                "Z*=%.6f, pool_complete=%s%s",
                scan_label,
                _solcount,
                _pool_obj_bound,
                z_star,
                _pool_complete,
                ""
                if _pool_complete
                else (
                    f" (gap to Z*: {_pool_obj_bound - z_star:.4f} — "
                    "undiscovered solutions exist between Z* and "
                    "PoolObjBound; raise master_pool_time_limit_sec "
                    "or PoolSolutions if completeness matters for your run)"
                ),
            )
        except Exception as _diag_err:  # noqa: BLE001
            logger.debug(
                "[%s MASTER+POOL] Could not read Pool diagnostics (%s); "
                "skipping (non-fatal).",
                scan_label,
                _diag_err,
            )

    # ========================================================================
    # POOL MINING — pre-classify optionals from the master+pool solve.
    #
    # The pool contains up to N optimal-cardinality witnesses. For each
    # objective_reaction r, collect the set of NU_r values across pool
    # entries; if {0, 1} ⊆ states[r], r is provably OPTIONAL (witnesses
    # for both states found at the same Z*). Reactions classified here
    # bypass the per-reaction probe loop entirely.
    #
    # Pool can ONLY classify as `optional` (never as backbone) — absence
    # of one state in the pool isn't proof of always-present /
    # always-absent (PoolSearchMode=2 is exhaustive within optimality but
    # may have stopped at PoolSolutions or TimeLimit). Backbone
    # classification still requires per-reaction probes.
    # ========================================================================
    pool_pre_optional: set[str] = set()
    pool_n_entries = 0
    if master_use_pool_prepass and solver.get_solver_name().lower() == "gurobi":
        try:
            import gurobipy as gp  # noqa: F401

            m = solver._solver_problem  # type: ignore[attr-defined]
            pool_n_entries = int(getattr(m, "SolCount", 0))
            if pool_n_entries > 1:
                # Mine NU values across pool entries.
                states_per_rid: dict[str, set[int]] = {
                    rid: set() for rid in objective_reaction_ids
                }
                kept = 0
                for s_idx in range(pool_n_entries):
                    m.Params.SolutionNumber = s_idx
                    obj_s = m.PoolObjVal
                    if obj_s < z_star - 0.5:
                        continue
                    kept += 1
                    for rid in objective_reaction_ids:
                        try:
                            v = m.getVarByName(f"NU_{rid}")
                            if v is not None:
                                states_per_rid[rid].add(int(round(v.Xn)))
                        except Exception:
                            pass
                pool_pre_optional = {
                    rid for rid, s in states_per_rid.items() if 0 in s and 1 in s
                }
                logger.info(
                    "[%s MASTER+POOL] Mined %d / %d Z*-optimal pool entries; "
                    "pre-classified %d / %d objective reactions as `optional` "
                    "(Σ NU witnesses for both states found).",
                    scan_label,
                    kept,
                    pool_n_entries,
                    len(pool_pre_optional),
                    len(objective_reaction_ids),
                )
            else:
                logger.info(
                    "[%s MASTER+POOL] SolCount = %d (≤ 1 entry); pool mining "
                    "yields no pre-classification. Per-reaction probes will "
                    "see the full scan pool.",
                    scan_label,
                    pool_n_entries,
                )
        except Exception as e:
            logger.warning(
                "[%s MASTER+POOL] Pool mining failed (%s); continuing without "
                "pre-classification.",
                scan_label,
                e,
            )
    else:
        logger.info(
            "[%s MASTER] Master pool prepass disabled "
            "(master_use_pool_prepass=%s, solver=%s); pool prepass deferred "
            "to refine phase (gated on min_refine_use_pool_prepass=%s).",
            scan_label,
            master_use_pool_prepass,
            solver.get_solver_name(),
            min_refine_use_pool_prepass,
        )

    # ========================================================================
    # Topology preprocessing (optional): null-space analysis to (a) flag
    # structurally blocked reactions as always_absent with zero MILPs, and
    # (b) collapse enzyme subsets so only one representative per coupled
    # group is scanned. Classifications are propagated to all members after
    # Phase 1 completes.
    # ========================================================================
    topology_result = None
    scan_pool_ids: list[str] = list(objective_reaction_ids)
    if use_topology_preprocessing:
        from .topology_preprocessing import preprocess_topology

        update_progress("Running null-space topology preprocessing...")
        logger.info("=" * 70)
        logger.info("TOPOLOGY PREPROCESSING (null-space analysis)")
        logger.info("=" * 70)
        topology_result = preprocess_topology(thermo_model, objective_reaction_ids)
        scan_pool_ids = list(topology_result.scan_pool_ids)
        logger.info(topology_result.summary_string())
        logger.info("=" * 70)

    # ====================================================================
    # FVA-envelope pre-classification: reactions whose FVA range is
    # *strictly* on one side of zero are decisively `always_present` with
    # directionality already proven (FU=1 if range > 0, BU=1 if range < 0).
    # No MILP needed — neither for Phase 1 (MIN) nor Phase 2 (FU/BU).
    # Reactions whose FVA range straddles zero stay in the scan pool.
    #
    # Pre-classifications survive only when the upstream pipeline ran an
    # FVA pass and stored `fva_flux_min/max` in `rxn.thermo` (the typical
    # path: tighten_flux_bounds_via_fva on the yield-constrained model OR
    # the per-DIME FVA in `_apply_variability_bounds`). When neither has
    # been run, this step is without effect and the full pool goes to the MILP
    # scan as before.
    # ====================================================================
    fva_pre_present_fwd: set[str] = set()
    fva_pre_present_rev: set[str] = set()
    fva_pre_absent: set[str] = set()
    try:
        from .topology_preprocessing import classify_from_fva_envelope

        update_progress("FVA-envelope pre-classification...")
        logger.info("=" * 70)
        logger.info("FVA-ENVELOPE PRE-CLASSIFICATION (strict-sign)")
        logger.info("=" * 70)
        fva_pre = classify_from_fva_envelope(thermo_model, scan_pool_ids)
        fva_pre_present_fwd = set(fva_pre.forward_only_present)
        fva_pre_present_rev = set(fva_pre.reverse_only_present)
        fva_pre_absent = set(fva_pre.always_absent)

        if fva_pre.num_pre_classified > 0:
            n_before = len(scan_pool_ids)
            excluded = fva_pre_present_fwd | fva_pre_present_rev | fva_pre_absent
            scan_pool_ids = [r for r in scan_pool_ids if r not in excluded]
            logger.info(
                "[FVA-PRE] Scan pool reduced %d -> %d reactions "
                "(%d FVA-pre-classified, no MILPs needed: "
                "%d always_present_forward, %d always_present_reverse, "
                "%d always_absent).",
                n_before,
                len(scan_pool_ids),
                fva_pre.num_pre_classified,
                len(fva_pre_present_fwd),
                len(fva_pre_present_rev),
                len(fva_pre_absent),
            )
        else:
            logger.info(
                "[FVA-PRE] No FVA-strict-sign pre-classifications "
                "(undecided=%d, no_fva_data=%d).",
                len(fva_pre.undecided),
                len(fva_pre.no_fva_data),
            )
        logger.info("=" * 70)
    except Exception as e:
        logger.warning(
            "[FVA-PRE] Pre-classification failed (%s); continuing with full "
            "scan pool. This is not fatal but means the MILP scan will "
            "redundantly re-classify reactions FVA already proved.",
            e,
        )

    # ====================================================================
    # POOL-pre-classification — remove reactions the master+pool solve
    # already proved optional. They go directly into optional_ids; no
    # per-reaction MILP needed. Mirror the FVA-PRE pattern.
    # ====================================================================
    pool_pre_classified_in_pool: set[str] = set()
    if pool_pre_optional:
        n_before = len(scan_pool_ids)
        pool_pre_classified_in_pool = pool_pre_optional & set(scan_pool_ids)
        scan_pool_ids = [
            r for r in scan_pool_ids if r not in pool_pre_classified_in_pool
        ]
        logger.info("=" * 70)
        logger.info(
            "[POOL-PRE] Scan pool reduced %d -> %d reactions "
            "(%d POOL-pre-classified, no per-reaction MILPs needed: "
            "all classified `optional` from master+pool witness mining).",
            n_before,
            len(scan_pool_ids),
            len(pool_pre_classified_in_pool),
        )
        logger.info("=" * 70)

    # ====================================================================
    # OPTIONAL: subsample the scan pool for fast diagnostic / debug runs
    # ====================================================================
    # When `max_scan_reactions` is set (typically via the YAML
    # `max_min_scan_reactions` knob), randomly sample at most that
    # many reactions from the residual pool. The non-sampled reactions
    # are NOT probed and will not appear in any output bucket — the
    # final classification is partial and downstream consumers MUST
    # treat it as such (the soundness gate in min.py only fires on
    # `undefined`, so sampling will not trigger it; callers that need
    # full coverage should leave this knob unset).
    if (
        max_scan_reactions is not None
        and max_scan_reactions > 0
        and len(scan_pool_ids) > max_scan_reactions
    ):
        import random as _random

        _rng = _random.Random(sampling_seed)
        n_before = len(scan_pool_ids)
        scan_pool_ids = sorted(_rng.sample(scan_pool_ids, max_scan_reactions))
        logger.warning(
            "[SAMPLING] MIN scan pool subsampled %d -> %d reactions "
            "(seed=%d). Non-sampled reactions are NOT probed; final "
            "classification is partial. This is intended for diagnostic "
            "runs only.",
            n_before,
            len(scan_pool_ids),
            sampling_seed,
        )

    # Phase 1 header
    logger.info("=" * 70)
    logger.info("PHASE 1: MIN CLASSIFICATION (Feasibility at Z*)")
    logger.info("=" * 70)
    logger.info("Reactions to classify: %d", len(scan_pool_ids))
    if topology_result is not None:
        logger.info(
            "  (reduced from %d via topology preprocessing: %d blocked, %d enzyme-subset members folded)",
            len(objective_reaction_ids),
            len(topology_result.blocked_reactions),
            sum(len(s) - 1 for s in topology_result.subsets),
        )
    logger.info("Z* (optimal NU sum): %.4f", z_star)
    logger.info("Cardinality slack: %d", cardinality_optimality_gap)
    logger.info("Chunk size: %d", chunk_size)
    logger.info(
        "Group testing (Dorfman): %s",
        "enabled" if use_dorfman_group_testing else "disabled",
    )
    logger.info("=" * 70)

    update_progress("Phase 1: Starting MIN classification...")

    # Witness NU assignment via the shared strict decoder. The status /
    # objective-value guard above guarantees a feasible incumbent (every
    # variable, including every NU, carries a primal), so a missing NU here
    # is anomalous and must NOT be silently defaulted to 0 (active): that
    # would seed both the no-good cut below and the downstream MIN scan with
    # a phantom-active reaction. Refuse instead (IncompletePrimalsError).
    # The reaction → NU-variable-name map is built once and reused for the
    # no-good cut so the cut and the witness can never drift.
    nu_var_name = {
        rid: thermo_model.reactions.get_by_id(rid).not_use_variable_name
        for rid in objective_reaction_ids
    }
    nu_witness = decode_nu_solution(sol_master, nu_var_name, require_complete=True)

    optimize_memory_usage()

    # Serialize model for workers
    main_process_log_level = logging.getLogger("stoika").getEffectiveLevel()
    tmp_model_filepath = ""

    try:
        from stoika.analysis.variability_analysis.utils import (
            choose_optimal_model_format,
        )

        model_format = choose_optimal_model_format(
            len(master_problem.variables), len(master_problem.constraints)
        )
        with tempfile.NamedTemporaryFile(
            suffix=f".{model_format}", delete=False
        ) as tmp_file:
            tmp_model_filepath = tmp_file.name

        solver.build_problem_from_abstract(master_problem, config=active_cfg)
        solver.write_to_file(tmp_model_filepath)
        logger.info(f"Constrained master problem written to {tmp_model_filepath}")

        # Add no-good cut for witness.
        #
        # Form: Σ_{i∈S1} NU_i − Σ_{i∈S0} NU_i ≤ |S1| − 1
        # where S1 = {i: witness NU_i = 1}, S0 = {i: witness NU_i = 0}.
        #
        # At the witness, LHS = |S1| > |S1| − 1 → witness excluded.
        # At Hamming-distance-1 from witness, LHS = |S1| − 1 (equality)
        # → admitted within Gurobi's FeasibilityTol. This is what we
        # want: with non-zero `cardinality_optimality_gap`, Hamming-1
        # alternatives are valid optimal-set solutions and must not be
        # cut off. (Earlier code subtracted 10·feas_tol as a "safety
        # margin," which silently pushed the RHS below the H-1 LHS by
        # more than FeasibilityTol and rejected those alternatives.)
        # Build S1/S0 from the SAME decoded witness (nu_witness) rather than
        # re-reading raw primals with a second threshold. Decode-once means
        # the cut and the witness agree by construction, and it avoids the
        # old `>= bin_tol` test which could misclassify a 0-binary sitting
        # near IntFeasTol into S1. S1 = {NU_i = 1}, S0 = {NU_i = 0}.
        expr_map: dict[str, float] = {}
        s1_count = 0
        for rid in objective_reaction_ids:
            vname = nu_var_name[rid]
            if nu_witness[rid] == 1:  # S1
                expr_map[vname] = expr_map.get(vname, 0.0) + 1.0
                s1_count += 1
            else:  # S0
                expr_map[vname] = expr_map.get(vname, 0.0) - 1.0

        solver.add_constraint(
            name=f"min_nogood_{len(master_problem.constraints) + 1}",
            expression_map=expr_map,
            lb=-float("inf"),
            ub=s1_count - 1.0,
            update_problem=True,
        )

        # Phase 1 checkpoint handling
        phase1_ckpt_dir = cache_dir or Path.cwd() / "min_scan_cache"
        phase1_ckpt_path = phase1_ckpt_dir / "phase1_checkpoint.json"

        # Content-hash of the current model's flux bounds. This captures
        # changes in target_growth_rate, yield_efficiency, medium
        # (uptake/secretion bounds), bounds_overrides, FVA tightening,
        # and zero-flux removal that would otherwise be invisible to a
        # cache-key built only on (z_star, scan_pool_ids, slack). The
        # failure mode this guards against: two configurations that
        # happen to share Z* and the same scan pool — easy on small
        # models — but reflect physiologically distinct regimes (e.g.
        # H2-open vs H2-closed Geobacter at different µ pins). Without
        # the bounds_hash the OLD MIN classification gets silently
        # reused on the NEW model state, propagating bogus
        # `always_absent` labels onto reactions that are bound-forced
        # active in the new regime.
        def _model_bounds_hash(model) -> str:
            import hashlib

            # Sort by reaction id so the hash is stable across
            # iteration-order non-determinism in the model object.
            triples = sorted(
                (
                    str(r.id),
                    float(r.lower_bound),
                    float(r.upper_bound),
                )
                for r in model.reactions
            )
            payload = json.dumps(triples, sort_keys=True).encode()
            return hashlib.sha256(payload).hexdigest()

        current_bounds_hash = _model_bounds_hash(thermo_model)

        always_present_ids: set[str] = set()
        always_absent_ids: set[str] = set()
        optional_ids: set[str] = set()
        undefined_ids: set[str] = set()

        loaded_from_ckpt = False

        # Try loading from checkpoint
        try:
            if phase1_ckpt_path.exists():
                with open(phase1_ckpt_path) as f:
                    ckpt = json.load(f)

                ckpt_total = int(ckpt.get("counts", {}).get("total", -1))
                ckpt_z_star = float(ckpt.get("z_star", float("nan")))
                ckpt_gap = int(ckpt.get("cardinality_optimality_gap", -999))
                ckpt_sets = ckpt.get("sets", {})
                ckpt_bounds_hash = ckpt.get("bounds_hash", None)
                # With topology preprocessing the checkpoint stores scan-pool
                # classifications (expansion to subset members happens after
                # load); compare ID sets against scan_pool_ids in that case.
                curr_ids = set(scan_pool_ids)
                all_ckpt_ids = set().union(
                    ckpt_sets.get("always_present", []),
                    ckpt_sets.get("always_absent", []),
                    ckpt_sets.get("optional", []),
                    ckpt_sets.get("undefined", []),
                )
                ids_match = all_ckpt_ids == curr_ids
                z_close = abs(ckpt_z_star - z_star) <= 1e-6
                bounds_match = ckpt_bounds_hash == current_bounds_hash

                if not bounds_match:
                    logger.info(
                        "[%s PHASE 1] Checkpoint bounds_hash mismatch "
                        "(checkpoint=%s, current=%s); model bounds have "
                        "changed since the checkpoint was written — "
                        "recomputing classifications.",
                        scan_label,
                        (ckpt_bounds_hash or "<absent>")[:12],
                        current_bounds_hash[:12],
                    )
                if (
                    ckpt_total == len(scan_pool_ids)
                    and ids_match
                    and ckpt_gap == int(cardinality_optimality_gap)
                    and z_close
                    and bounds_match
                ):
                    always_present_ids = set(ckpt_sets.get("always_present", []))
                    always_absent_ids = set(ckpt_sets.get("always_absent", []))
                    optional_ids = set(ckpt_sets.get("optional", []))
                    undefined_ids = set(ckpt_sets.get("undefined", []))

                    ckpt_witness = ckpt.get("nu_witness", None)
                    if isinstance(ckpt_witness, dict) and ckpt_witness:
                        nu_witness = {
                            rid: int(ckpt_witness.get(rid, 0))
                            for rid in objective_reaction_ids
                        }

                    loaded_from_ckpt = True
                    logger.info(
                        "[%s PHASE 1] Loaded classification from checkpoint: %s",
                        scan_label,
                        phase1_ckpt_path,
                    )
                    logger.info(
                        "[%s PHASE 1] Checkpoint counts -> present=%d, absent=%d, optional=%d, undefined=%d",
                        scan_label,
                        len(always_present_ids),
                        len(always_absent_ids),
                        len(optional_ids),
                        len(undefined_ids),
                    )
                else:
                    logger.info(
                        "[%s PHASE 1] Checkpoint exists but does not match current run. Will recompute.",
                        scan_label,
                    )
        except Exception as e:
            logger.warning(
                "[%s PHASE 1] Failed to read checkpoint (%s). Will recompute.",
                scan_label,
                e,
            )

        if loaded_from_ckpt:
            progress_state["phase_1_completed"] = len(scan_pool_ids)
            update_progress("Phase 1: Loaded from checkpoint.")
        else:
            # Run MIN feasibility scan
            phase1_tracker = MINProgressTracker(len(scan_pool_ids))

            def phase1_progress_wrapper(progress_fraction):
                completed = int(progress_fraction * len(scan_pool_ids))
                phase1_tracker.update(completed)
                progress_state["phase_1_completed"] = completed
                if callable(update_progress):
                    update_progress(
                        f"Phase 1: Classifying {completed}/{len(scan_pool_ids)} reactions"
                    )

            if use_dorfman_group_testing:
                # ------------------------------------------------------------
                # Dorfman group-testing path (single-process, one MILP per
                # group instead of 2n per-reaction MILPs). Falls back to the
                # legacy single-reaction scan for reactions that end up
                # undefined at group level.
                # ------------------------------------------------------------
                from .group_testing import dorfman_group_scan
                from .topology_preprocessing import order_by_metabolite_jaccard

                # Reorder the scan pool so that reactions sharing
                # substrate-specific metabolites land in adjacent positions.
                # Dorfman partitions positionally (`scan_pool_ids[i:i+G]`),
                # so this is the lever that turns "every group is a random
                # mix of pathways" into "groups are biologically coherent
                # clusters" — homogeneous groups get a decisive group-MILP
                # verdict in one shot instead of recursing to singletons.
                # This change is purely a permutation of `scan_pool_ids`;
                # if scipy is unavailable or clustering fails the helper
                # returns the input order, so the workflow is robust.
                update_progress(
                    "Reordering scan pool by metabolite-Jaccard similarity..."
                )
                ordered_pool = order_by_metabolite_jaccard(thermo_model, scan_pool_ids)
                # Sanity: reordering must preserve the set of IDs.
                if set(ordered_pool) == set(scan_pool_ids) and len(ordered_pool) == len(
                    scan_pool_ids
                ):
                    scan_pool_ids = ordered_pool
                else:
                    logger.warning(
                        "[Jaccard-Order] Reordering changed the scan-pool ID set "
                        "(%d -> %d); falling back to original order to be safe.",
                        len(scan_pool_ids),
                        len(ordered_pool),
                    )

                logger.info(
                    "[%s PHASE 1] Starting Dorfman group-testing scan "
                    "(initial_group_size=%d, n=%d, num_processes=%d)...",
                    scan_label,
                    dorfman_initial_group_size,
                    len(scan_pool_ids),
                    dorfman_num_processes,
                )

                dorfman_classifications, dorfman_undefined = dorfman_group_scan(
                    scan_pool_ids,
                    model_filepath=tmp_model_filepath,
                    solver_name=solver.get_solver_name(),
                    # Honor the caller's solver_config (Threads, NumericFocus, etc.)
                    # — this used to default to BINARY_MILP_CONFIG (Threads=1) which
                    # silently overrode whatever sequential-witness config the
                    # strategy runner passed in. See backbone_by_probing.
                    solver_config=active_cfg,
                    nu_witness=nu_witness,
                    z_star=z_star,
                    optimality_slack=float(cardinality_optimality_gap),
                    initial_group_size=dorfman_initial_group_size,
                    num_processes=dorfman_num_processes,
                    log_level=main_process_log_level,
                )

                nu_scan_results = dict(dorfman_classifications)

                # Fall back to the legacy per-reaction scan for reactions that
                # the group-test pass could not resolve (undefined at group
                # level). This should be small in practice.
                if dorfman_undefined:
                    logger.info(
                        "[%s PHASE 1] Dorfman left %d reactions undefined; "
                        "falling back to single-reaction scan for those.",
                        scan_label,
                        len(dorfman_undefined),
                    )
                    fallback_results = _run_scan_with_optset_feasibility(
                        reaction_ids_to_scan=dorfman_undefined,
                        tmp_model_filepath=tmp_model_filepath,
                        solver_name=solver.get_solver_name(),
                        # Honor caller's config — see note on first BINARY_MILP_CONFIG fix above.
                        solver_config=active_cfg,
                        processes=processes,
                        chunk_size=chunk_size,
                        log_level=main_process_log_level,
                        nu_witness=nu_witness,
                        z_star=z_star,
                        optimality_slack=float(cardinality_optimality_gap),
                        progress_callback=phase1_progress_wrapper,
                        cancellation_event=cancellation_event,
                        per_probe_time_limit_sec=per_probe_time_limit_sec,
                        min_scan_strategy=min_scan_strategy,
                        proof_phase_time_limit_sec=proof_phase_time_limit_sec,
                        incumbent_phase_time_limit_sec=incumbent_phase_time_limit_sec,
                        worker_log_file_template=worker_log_file_template,
                        concurrent_mip_count=concurrent_mip_count,
                        scan_label=scan_label,
                    )
                    nu_scan_results.update(fallback_results)

                # Reflect completion in the progress tracker
                phase1_progress_wrapper(1.0)

            else:
                logger.info("[%s PHASE 1] Starting MIN feasibility scan...", scan_label)

                nu_scan_results = _run_scan_with_optset_feasibility(
                    reaction_ids_to_scan=scan_pool_ids,
                    tmp_model_filepath=tmp_model_filepath,
                    solver_name=solver.get_solver_name(),
                    # Honor caller's config — see note on first BINARY_MILP_CONFIG fix above.
                    solver_config=active_cfg,
                    processes=processes,
                    chunk_size=chunk_size,
                    log_level=main_process_log_level,
                    nu_witness=nu_witness,
                    z_star=z_star,
                    optimality_slack=float(cardinality_optimality_gap),
                    progress_callback=phase1_progress_wrapper,
                    cancellation_event=cancellation_event,
                    per_probe_time_limit_sec=per_probe_time_limit_sec,
                    min_scan_strategy=min_scan_strategy,
                    proof_phase_time_limit_sec=proof_phase_time_limit_sec,
                    incumbent_phase_time_limit_sec=incumbent_phase_time_limit_sec,
                    worker_log_file_template=worker_log_file_template,
                    concurrent_mip_count=concurrent_mip_count,
                    scan_label=scan_label,
                )

            phase1_tracker.final_report()
            logger.info("[%s PHASE 1] MIN feasibility scan complete", scan_label)

            # Partition results over the scan pool
            for rid in scan_pool_ids:
                cls = nu_scan_results.get(rid)
                if cls == "always_present":
                    always_present_ids.add(rid)
                elif cls == "always_absent":
                    always_absent_ids.add(rid)
                elif cls == "optional":
                    optional_ids.add(rid)
                else:
                    undefined_ids.add(rid)

            # Save checkpoint (scan-pool classifications; subset expansion is
            # re-applied after load, so this snapshot is the minimal unit).
            # `bounds_hash` is a content hash of the model's flux bounds at
            # the time of compute; the load-time match check requires it to
            # equal the current model's hash so the cache invalidates when
            # any bound-affecting parameter (target_growth_rate, η, medium,
            # bounds_overrides, FVA tightening, zero-flux removal) changes.
            phase1_payload = {
                "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
                "z_star": z_star,
                "cardinality_optimality_gap": int(cardinality_optimality_gap),
                "bounds_hash": current_bounds_hash,
                "counts": {
                    "always_present": len(always_present_ids),
                    "always_absent": len(always_absent_ids),
                    "optional": len(optional_ids),
                    "undefined": len(undefined_ids),
                    "total": len(scan_pool_ids),
                },
                "sets": {
                    "always_present": sorted(always_present_ids),
                    "always_absent": sorted(always_absent_ids),
                    "optional": sorted(optional_ids),
                    "undefined": sorted(undefined_ids),
                },
                "nu_witness": {
                    rid: int(nu_witness.get(rid, 0)) for rid in objective_reaction_ids
                },
            }

            try:
                save_json_atomic(phase1_ckpt_path, phase1_payload)
                logger.info(
                    "[%s PHASE 1] Checkpoint saved at: %s", scan_label, phase1_ckpt_path
                )
            except Exception as e:
                logger.warning(
                    "[%s PHASE 1] Failed to save checkpoint: %s", scan_label, e
                )

        # Refinement pass for undefined reactions
        if undefined_ids:
            logger.info(
                "[%s PHASE 1-REFINE] Starting refinement over %d undefined reactions...",
                scan_label,
                len(undefined_ids),
            )

            from stoika.analysis.persistent_scan_worker import (
                _min_refine_undefined_chunk_worker,
                _run_aggregate_certificate,
                _run_directed_batch_witness,
                _run_pool_prepass,
            )
            from stoika.solvers.config import SolverConfig
            from stoika.utils.threads import (
                get_sequential_thread_budget,
            )

            # Refine is intentionally SEQUENTIAL with the full thread budget
            # to one MILP at a time. Rationale: refine targets the small
            # tail of reactions that came back `undefined` from the main
            # parallel scan (where each chunk worker had Threads=N/W). An
            # `undefined` outcome means the prior MILP didn't prove
            # existence or non-existence in the per-probe time limit.
            # Splitting threads further across parallel refine workers
            # would just reproduce the same starvation that produced the
            # `undefined` in the first place; giving every refine MILP
            # the entire thread budget is the proven path to closure.
            #
            # NOTE: active_cfg["gurobi"]["Threads"] is the PER-WORKER quota
            # the caller picked for the parallel scan pool (e.g. 4, with
            # 3 workers → 12 cores total on a 12-core box). For a
            # sequential refine with a single worker, the right interpretation
            # is the *whole-machine* budget, not the per-worker slice. We
            # use get_sequential_thread_budget() (= os.cpu_count()) directly
            # and ignore active_cfg's value for thread sizing.
            n_undef = len(undefined_ids)
            num_processes_ref = 1

            _refine_threads_per_worker = max(1, get_sequential_thread_budget())
            _threads_source = "get_sequential_thread_budget"
            # `_active_total_threads` retained as a label for the log line
            # below; with one worker it equals threads-per-worker.
            _active_total_threads = _refine_threads_per_worker

            # One chunk containing all undefined ids — sequential single
            # worker handles them in order, each MILP at full thread power.
            ref_chunks = [sorted(list(undefined_ids))]
            total_ref_chunks = 1

            # Phase budgets for refine — see persistent_variable_scan signature.
            #
            # Empirical observation on iML1515-class TFBA: every reaction in
            # refine resolves in one of three regimes:
            #
            #   (a) instant `infeasible` — provably backbone, classified in
            #       < 0.05 s (e.g. medium-blocked exchange dependents).
            #   (b) `objective_limit` via BestObjStop — witness ≥ T found
            #       during proof phase, classified `optional` typically in
            #       95–220 s.
            #   (c) `time_limit` on both phases — neither proof nor
            #       incumbent search converges. These are LIPID
            #       COMBINATORICS or ALTERNATIVE-CARBON-SUBSTITUTION
            #       reactions whose LP relaxation is genuinely loose.
            #       In iML1515 these are biologically optional almost
            #       universally (substitutable chain lengths, alternative
            #       carbon entry points).
            #
            # Old refine used 400s + 300s = 700s per probe, which on 26
            # undefined reactions was 5+ hours of wall-clock with the
            # vast majority returning "still undefined" → no actual
            # classification gain. The new defaults (30 + 60 = 90 s) are
            # tight enough to catch (a) and most of (b), and will time
            # out fast on (c) — which we then default to "optional" via
            # the heuristic below.
            _refine_proof_tl = float(min_refine_proof_time_limit_sec)
            _refine_incumbent_tl = float(min_refine_incumbent_time_limit_sec)
            _refine_total_tl = _refine_proof_tl + _refine_incumbent_tl

            refine_cfg = SolverConfig(
                time_limit_sec=_refine_total_tl,
                milp_gap_relative=1e-6,
                lp_feasibility_tolerance=1e-9,
                lp_optimality_tolerance=1e-9,
                milp_integer_feasibility_tolerance=1e-9,
                solver_specific_params={
                    "gurobi": {
                        "Threads": _refine_threads_per_worker,
                        "FeasibilityTol": 1e-9,  # MUST MATCH EPSILON
                        "IntFeasTol": 1e-9,
                        "OptimalityTol": 1e-9,
                        # MIPFocus / Heuristics / Cutoff are set per-phase
                        # inside the worker (proof vs incumbent), not here.
                        "Presolve": 2,  # Aggressive Presolve (Detects blocked lipids fast)
                        "NumericFocus": 2,  # 11-decade matrix range (Big-M witness)
                        "IntegralityFocus": 1,  # guard against Big-M trickle flow
                        "Cuts": -1,  # Default cuts (let Gurobi decide)
                    }
                },
            )

            fixed_present_ids = set(always_present_ids)
            fixed_absent_ids = set(always_absent_ids)
            logger.info(
                "[%s PHASE 1-REFINE] %d undefined rxns | sequential (1 worker × "
                "%d threads, source=%s) | strategy=%s, P1 %.0fs + P2 %.0fs "
                "(per MILP) | timeout-default=%s | pool-prepass=%s | "
                "batch-witness=%s",
                scan_label,
                n_undef,
                _refine_threads_per_worker,
                _threads_source,
                min_refine_strategy,
                _refine_proof_tl,
                _refine_incumbent_tl,
                "optional" if min_refine_treat_undefined_as_optional else "undefined",
                f"yes (pool={min_refine_pool_size}, "
                f"TL={min_refine_pool_time_limit_sec:.0f}s)"
                if min_refine_use_pool_prepass
                else "no",
                f"yes (TL={min_refine_batch_witness_time_limit_sec:.0f}s/dir)"
                if min_refine_use_batch_witness
                else "no",
            )
            refined_results: dict[str, str] = {}

            # ---------------------------------------------------------------
            # PHASE 1-REFINE.POOL — Solution-pool prepass over the residual
            # undefined set. Runs ONE MILP with PoolSearchMode=2 to
            # enumerate up to N optimal-cardinality MOPHU witnesses,
            # then mines the pool: reactions whose NU takes both 0 and 1
            # across pool entries are provably `optional`. Cheap on the
            # small refine pool (typically 20–100 reactions on iML1515)
            # because Gurobi gets the full thread budget on a much smaller
            # active variable set than the master witness solve.
            #
            # Pool can ONLY classify as `optional` (witnesses for both
            # states found). `always_present` / `always_absent` still
            # require the per-reaction probes in REFINE.B.
            #
            # Gated on min_refine_use_pool_prepass; supersedes the
            # earlier merged master+pool path (which was disabled when
            # master_use_pool_prepass=False).
            # ---------------------------------------------------------------
            if (
                min_refine_use_pool_prepass
                and min_refine_pool_time_limit_sec > 0
                and undefined_ids
                and solver.get_solver_name().lower() == "gurobi"
            ):
                _pp_t0 = time.time()
                try:
                    _pp_results = _run_pool_prepass(
                        model_filepath=tmp_model_filepath,
                        solver_name=solver.get_solver_name(),
                        solver_config=refine_cfg,
                        nu_witness=nu_witness,
                        z_star=z_star,
                        optimality_slack=float(cardinality_optimality_gap),
                        fixed_present_ids=fixed_present_ids,
                        fixed_absent_ids=fixed_absent_ids,
                        undefined_ids=set(undefined_ids),
                        pool_size=int(min_refine_pool_size),
                        pool_time_limit_sec=float(min_refine_pool_time_limit_sec),
                        log_level=main_process_log_level,
                        scan_label=scan_label,
                    )
                except Exception as _pp_err:
                    logger.warning(
                        "[%s PHASE 1-REFINE.POOL] Pool prepass raised %s; "
                        "skipping and falling through to batch-witness / "
                        "per-reaction probes.",
                        scan_label,
                        _pp_err,
                    )
                    _pp_results = {}

                if _pp_results:
                    refined_results.update(_pp_results)
                    _pp_classified = set(_pp_results.keys())
                    undefined_ids = undefined_ids - _pp_classified
                    optional_ids |= _pp_classified
                    logger.info(
                        "[%s PHASE 1-REFINE.POOL] Pool prepass classified %d / %d "
                        "undefined → optional in %.1fs. "
                        "Remaining undefined: %d.",
                        scan_label,
                        len(_pp_classified),
                        len(_pp_classified) + len(undefined_ids),
                        time.time() - _pp_t0,
                        len(undefined_ids),
                    )
                else:
                    logger.info(
                        "[%s PHASE 1-REFINE.POOL] Pool prepass classified 0 "
                        "undefined → optional in %.1fs. Remaining undefined: %d.",
                        scan_label,
                        time.time() - _pp_t0,
                        len(undefined_ids),
                    )

                # Re-chunk for downstream sub-phases.
                ref_chunks = [sorted(list(undefined_ids))] if undefined_ids else []
                total_ref_chunks = len(ref_chunks)
                n_undef = len(undefined_ids)

            # ---------------------------------------------------------------
            # PHASE 1-REFINE.A — Directed batch witness (two MILPs, one per
            # direction, focused on the undefined set). Cheap classifier
            # that mines reactions provably optional via two extreme
            # MOPHU witnesses on the optimal-cardinality polytope. Reactions
            # not classified here fall through to the per-reaction probes
            # below (Phase 1-REFINE.B).
            # ---------------------------------------------------------------
            if (
                min_refine_use_batch_witness
                and min_refine_batch_witness_time_limit_sec > 0
                and undefined_ids
                and solver.get_solver_name().lower() == "gurobi"
            ):
                _bw_t0 = time.time()
                try:
                    _bw_results = _run_directed_batch_witness(
                        model_filepath=tmp_model_filepath,
                        solver_name=solver.get_solver_name(),
                        solver_config=refine_cfg,
                        nu_witness=nu_witness,
                        z_star=z_star,
                        optimality_slack=float(cardinality_optimality_gap),
                        fixed_present_ids=fixed_present_ids,
                        fixed_absent_ids=fixed_absent_ids,
                        undefined_ids=set(undefined_ids),
                        time_limit_per_direction_sec=float(
                            min_refine_batch_witness_time_limit_sec
                        ),
                        log_level=main_process_log_level,
                        scan_label=scan_label,
                    )
                except Exception as _bw_err:
                    logger.warning(
                        "[%s PHASE 1-REFINE.A] Batch-witness raised %s; "
                        "skipping and falling through to per-reaction probes.",
                        scan_label,
                        _bw_err,
                    )
                    _bw_results = {}

                if _bw_results:
                    refined_results.update(_bw_results)
                    _bw_classified = set(_bw_results.keys())
                    undefined_ids = undefined_ids - _bw_classified
                    optional_ids |= _bw_classified
                    logger.info(
                        "[%s PHASE 1-REFINE.A] Batch-witness classified %d / %d "
                        "undefined → optional in %.1fs. "
                        "Per-reaction probe set: %d remaining.",
                        scan_label,
                        len(_bw_classified),
                        len(_bw_classified) + len(undefined_ids),
                        time.time() - _bw_t0,
                        len(undefined_ids),
                    )
                else:
                    logger.info(
                        "[%s PHASE 1-REFINE.A] Batch-witness classified 0 "
                        "undefined → optional in %.1fs. "
                        "Per-reaction probe set: %d.",
                        scan_label,
                        time.time() - _bw_t0,
                        len(undefined_ids),
                    )

                # Re-chunk and refresh the size for the per-reaction phase
                # so the probe loop only sees what batch-witness left
                # undecided. If the batch witness emptied the undefined
                # set entirely, skip the whole probe loop.
                ref_chunks = [sorted(list(undefined_ids))] if undefined_ids else []
                total_ref_chunks = len(ref_chunks)
                n_undef = len(undefined_ids)

            # ---- REFINE.C: aggregate certificate ----------------------------
            # The two prepasses above can only ever ADD `optional` — they mine
            # witnesses. Proving the negative (always_absent / always_present)
            # was left entirely to the per-reaction probe, and on hard instances
            # that probe cannot make partial progress: its dual bound sits one
            # unit on the wrong side of T and never moves (measured at eta=0.80
            # on LB: 31.7M nodes, 5400 s, 72 threads, bound flat at 1100.000
            # against T=1099). The aggregate certificate replaces that cliff
            # with a descent — see _run_aggregate_certificate for the argument
            # and the soundness proof. It runs BEFORE the probes so the probes
            # only see what it could not decide.
            if undefined_ids and min_refine_use_aggregate_certificate:
                _ac_t0 = time.time()
                _n_before = len(undefined_ids)
                logger.info(
                    "[%s PHASE 1-REFINE.C] Aggregate certificate over %d "
                    "undefined (chunk=%d, TL=%.0fs/group)...",
                    scan_label,
                    _n_before,
                    int(min_refine_aggregate_chunk_size),
                    float(min_refine_aggregate_time_limit_sec),
                )
                try:
                    _ac_results = _run_aggregate_certificate(
                        model_filepath=tmp_model_filepath,
                        solver_name=solver.get_solver_name(),
                        solver_config=refine_cfg,
                        nu_witness=nu_witness,
                        z_star=z_star,
                        optimality_slack=float(cardinality_optimality_gap),
                        fixed_present_ids=fixed_present_ids,
                        fixed_absent_ids=fixed_absent_ids,
                        undefined_ids=set(undefined_ids),
                        chunk_size=int(min_refine_aggregate_chunk_size),
                        time_limit_sec=float(min_refine_aggregate_time_limit_sec),
                        log_level=main_process_log_level,
                        scan_label=scan_label,
                    )
                except Exception as _ac_err:
                    logger.warning(
                        "[%s PHASE 1-REFINE.C] Aggregate certificate raised %s; "
                        "skipping and falling through to per-reaction probes.",
                        scan_label,
                        _ac_err,
                    )
                    _ac_results = {}

                if _ac_results:
                    refined_results.update(_ac_results)
                    for _rid, _cls in _ac_results.items():
                        if _cls == "always_absent":
                            always_absent_ids.add(_rid)
                        elif _cls == "always_present":
                            always_present_ids.add(_rid)
                        else:
                            optional_ids.add(_rid)
                    undefined_ids = undefined_ids - set(_ac_results)
                    ref_chunks = [sorted(list(undefined_ids))] if undefined_ids else []
                    total_ref_chunks = len(ref_chunks)
                    n_undef = len(undefined_ids)
                logger.info(
                    "[%s PHASE 1-REFINE.C] Aggregate certificate resolved "
                    "%d / %d undefined in %.1fs. Per-reaction probe set: %d.",
                    scan_label,
                    len(_ac_results),
                    _n_before,
                    time.time() - _ac_t0,
                    len(undefined_ids),
                )

            if not undefined_ids:
                logger.info(
                    "[%s PHASE 1-REFINE.B] Skipping per-reaction probes — "
                    "undefined set fully classified by the earlier sub-phases "
                    "(pool prepass / batch witness / aggregate certificate).",
                    scan_label,
                )
                # Fall-through to the merge / log block below; the
                # ProcessPoolExecutor below handles an empty fut2chunk.

            with _spawn_executor(
                max_workers=num_processes_ref
            ) as ex:
                fut2chunk = {
                    ex.submit(
                        _min_refine_undefined_chunk_worker,
                        chunk,
                        model_filepath=tmp_model_filepath,
                        solver_name=solver.get_solver_name(),
                        solver_config=refine_cfg,
                        nu_witness=nu_witness,
                        z_star=z_star,
                        optimality_slack=float(cardinality_optimality_gap),
                        fixed_present_ids=fixed_present_ids,
                        fixed_absent_ids=fixed_absent_ids,
                        proof_phase_time_limit_sec=_refine_proof_tl,
                        incumbent_phase_time_limit_sec=_refine_incumbent_tl,
                        treat_undefined_as_optional=(
                            min_refine_treat_undefined_as_optional
                        ),
                        strategy=min_refine_strategy,
                        log_level=main_process_log_level,
                        chunk_index=i,
                        total_chunks=total_ref_chunks,
                        scan_label=scan_label,
                    ): (chunk, i)
                    for i, chunk in enumerate(ref_chunks)
                }

                for fut in concurrent.futures.as_completed(fut2chunk):
                    chunk, idx = fut2chunk[fut]
                    try:
                        out = fut.result()
                        for rid, cls in out:
                            refined_results[rid] = cls
                    except Exception as e:
                        # A worker crash (e.g. a serialisation round-trip
                        # failure) must NOT silently drop its reactions: that
                        # corrupts the classification (counts no longer sum to
                        # the total) and can collapse an entire DiME/MIN span
                        # to empty without erroring. Keep the chunk's reactions
                        # UNDEFINED so they flow to Phase 1-STRICT (sequential,
                        # in-process — no file round-trip) or are surfaced
                        # loudly downstream, never dropped.
                        logger.error(
                            "[%s PHASE 1-REFINE] Chunk %d failed: %s — keeping "
                            "its %d reaction(s) UNDEFINED (not dropped).",
                            scan_label,
                            idx + 1,
                            e,
                            len(chunk),
                            exc_info=True,
                        )
                        for rid in chunk:
                            refined_results.setdefault(rid, "undefined")

            # Merge refined classifications
            newly_present = {
                r for r, c in refined_results.items() if c == "always_present"
            }
            newly_absent = {
                r for r, c in refined_results.items() if c == "always_absent"
            }
            newly_optional = {r for r, c in refined_results.items() if c == "optional"}
            still_undef = {r for r, c in refined_results.items() if c == "undefined"}

            always_present_ids |= newly_present
            always_absent_ids |= newly_absent
            optional_ids |= newly_optional
            undefined_ids = still_undef

            if still_undef:
                logger.warning(
                    "[%s PHASE 1-REFINE] Results: +present=%d, +absent=%d, "
                    "+optional=%d, still_undefined=%d (these will be retried "
                    "by Phase 1-STRICT if enabled)",
                    scan_label,
                    len(newly_present),
                    len(newly_absent),
                    len(newly_optional),
                    len(still_undef),
                )
            else:
                logger.info(
                    "[%s PHASE 1-REFINE] Results: +present=%d, +absent=%d, "
                    "+optional=%d, still_undefined=0",
                    scan_label,
                    len(newly_present),
                    len(newly_absent),
                    len(newly_optional),
                )

        # ====================================================================
        # PHASE 1-STRICT: last-resort sequential classification.
        # By default no reaction is allowed to remain undefined after this
        # phase — paper-grade runs must produce fully-classified results. Each
        # remaining undefined reaction gets the full thread budget, a long
        # wall-clock cap (default 30 min), and Gurobi's ConcurrentMIP-seeded
        # races to bound the seed-variance failure mode.
        #
        # Toggle via `min_strict_classification` (config or CLI).
        # ====================================================================
        # If the heuristic timeout-default is on, refine has already
        # converted any leftover undefined to optional (with the
        # [TIMEOUT-DEFAULTED] log marker). STRICT would just see an
        # empty undefined set and be without effect. Skip it explicitly to
        # avoid the empty-pass overhead and the misleading log line.
        # The heuristic-default IS the modelling decision — STRICT is
        # only useful when treat_undefined_as_optional=False.
        _strict_should_run = (
            bool(undefined_ids)
            and min_strict_classification
            and not bool(min_refine_treat_undefined_as_optional)
        )
        if undefined_ids and not _strict_should_run:
            logger.info(
                "[%s PHASE 1-STRICT] SKIPPED (treat_undefined_as_optional=%s, "
                "min_strict_classification=%s). %d reaction(s) classified by "
                "the timeout-default heuristic; no STRICT pass needed.",
                scan_label,
                min_refine_treat_undefined_as_optional,
                min_strict_classification,
                len(undefined_ids),
            )
        if undefined_ids and _strict_should_run:
            if True:  # preserve diff structure; condition above gates entry
                strict_time_limit = float(min_strict_time_limit_sec)
                strict_concurrent_mip = int(min_strict_concurrent_mip)
                _active_total_threads_strict = int(
                    (active_cfg.solver_specific_params or {})
                    .get("gurobi", {})
                    .get("Threads", 1)
                )

                logger.warning(
                    "[%s PHASE 1-STRICT] Starting strict sequential pass over %d "
                    "still-undefined reactions (per-probe: %.0f s, %d threads, "
                    "ConcurrentMIP=%d). Will RAISE on residual undefined.",
                    scan_label,
                    len(undefined_ids),
                    strict_time_limit,
                    _active_total_threads_strict,
                    strict_concurrent_mip,
                )

                from stoika.analysis.persistent_scan_worker import (
                    _min_strict_classify_undefined_sequential,
                )

                strict_results = _min_strict_classify_undefined_sequential(
                    sorted(list(undefined_ids)),
                    model_filepath=tmp_model_filepath,
                    solver_name=solver.get_solver_name(),
                    base_solver_config=active_cfg,
                    nu_witness=nu_witness,
                    z_star=z_star,
                    optimality_slack=float(cardinality_optimality_gap),
                    fixed_present_ids=set(always_present_ids),
                    fixed_absent_ids=set(always_absent_ids),
                    time_limit_sec=strict_time_limit,
                    threads=_active_total_threads_strict,
                    concurrent_mip=strict_concurrent_mip,
                    raise_on_undefined=True,
                    log_level=main_process_log_level,
                    scan_label=scan_label,
                )

                # Merge strict classifications back
                strict_present = {
                    r for r, c in strict_results.items() if c == "always_present"
                }
                strict_absent = {
                    r for r, c in strict_results.items() if c == "always_absent"
                }
                strict_optional = {
                    r for r, c in strict_results.items() if c == "optional"
                }
                always_present_ids |= strict_present
                always_absent_ids |= strict_absent
                optional_ids |= strict_optional
                # Strict either resolves everything or raises; nothing is left
                undefined_ids = set()

                logger.warning(
                    "[%s PHASE 1-STRICT] Resolved all undefined: +present=%d, "
                    "+absent=%d, +optional=%d.",
                    scan_label,
                    len(strict_present),
                    len(strict_absent),
                    len(strict_optional),
                )
            else:
                logger.warning(
                    "[%s PHASE 1-STRICT] DISABLED via config "
                    "(min_strict_classification=False). %d reaction(s) remain "
                    "undefined. Downstream tools may silently drop them — set "
                    "min_strict_classification=true for paper-grade runs.",
                    scan_label,
                    len(undefined_ids),
                )

        # ====================================================================
        # Topology expansion: if preprocessing was used, propagate
        # representative classifications to every coupled-subset member, and
        # add structurally blocked reactions to always_absent.
        # ====================================================================
        if topology_result is not None:
            from .topology_preprocessing import expand_subset_classifications

            # IMPORTANT: merge the FVA-pre-classified reactions into the
            # classification sets BEFORE building rep_classification for
            # subset expansion. If we don't, any FVA-pre reaction that is
            # also a topology subset representative has `cls = None` in
            # `expand_subset_classifications` (because it never went
            # through the MILP scan), which causes the function to skip
            # propagation and leaves the rep's coupled subset members
            # ORPHANED — neither always_present, always_absent, nor
            # optional. Downstream `limit_exchanges_to_dime` then closes
            # the orphan (it isn't in the active set), but the orphan is
            # null-space-proportional to its rep so closing it forces the
            # rep to also have zero flux, breaking the always_present
            # guarantee and rendering the model TFBA-infeasible. This
            # showed up as off-by-N in the final classification count
            # (e.g. 23 + 309 + 4 = 336 ≠ 337) and as "Skipped m_0/dime_1:
            # Infeasible (growth=None)" in the per-DIME step.
            if fva_pre_present_fwd or fva_pre_present_rev or fva_pre_absent:
                n_pre = (
                    len(fva_pre_present_fwd)
                    + len(fva_pre_present_rev)
                    + len(fva_pre_absent)
                )
                always_present_ids |= fva_pre_present_fwd
                always_present_ids |= fva_pre_present_rev
                always_absent_ids |= fva_pre_absent
                logger.info(
                    "[FVA-PRE] Merged %d FVA-pre-classified reactions into "
                    "rep classification BEFORE topology expansion (so "
                    "subset members of FVA-pre-classified reps are "
                    "propagated correctly).",
                    n_pre,
                )

            # Also merge POOL-pre-classified optionals BEFORE topology
            # expansion, same reason: subset members of pool-classified
            # reps must inherit the `optional` label.
            if pool_pre_classified_in_pool:
                optional_ids |= pool_pre_classified_in_pool
                logger.info(
                    "[POOL-PRE] Merged %d pool-pre-classified `optional` "
                    "reps into classification BEFORE topology expansion.",
                    len(pool_pre_classified_in_pool),
                )

            # Build rep-keyed classification dict from current sets
            # (now including the FVA-pre-classified reactions).
            rep_classification: dict[str, str] = {}
            for rid in always_present_ids:
                rep_classification[rid] = "always_present"
            for rid in always_absent_ids:
                rep_classification[rid] = "always_absent"
            for rid in optional_ids:
                rep_classification[rid] = "optional"
            for rid in undefined_ids:
                rep_classification[rid] = "undefined"

            expanded = expand_subset_classifications(
                rep_classification, topology_result
            )

            # Rebuild the four sets from expanded classifications.
            always_present_ids = {
                r for r, c in expanded.items() if c == "always_present"
            }
            always_absent_ids = {r for r, c in expanded.items() if c == "always_absent"}
            optional_ids = {r for r, c in expanded.items() if c == "optional"}
            undefined_ids = {r for r, c in expanded.items() if c == "undefined"}

            logger.info(
                "[PHASE 1-EXPAND] Topology expansion: +%d blocked → absent, "
                "%d subsets propagated to %d total members.",
                len(topology_result.blocked_reactions),
                len(topology_result.subsets),
                sum(len(s) for s in topology_result.subsets),
            )

        # No topology preprocessing — still merge FVA-pre into the
        # final sets (no rep-classification dict to worry about).
        elif fva_pre_present_fwd or fva_pre_present_rev or fva_pre_absent:
            n_pre = (
                len(fva_pre_present_fwd)
                + len(fva_pre_present_rev)
                + len(fva_pre_absent)
            )
            always_present_ids |= fva_pre_present_fwd
            always_present_ids |= fva_pre_present_rev
            always_absent_ids |= fva_pre_absent
            logger.info(
                "[FVA-PRE] Merged %d FVA-pre-classified reactions into "
                "final sets (no topology preprocessing was used).",
                n_pre,
            )

        logger.info(
            "Phase 1 complete. Found: %d always-present, %d always-absent, %d undefined, %d optional.",
            len(always_present_ids),
            len(always_absent_ids),
            len(undefined_ids),
            len(optional_ids),
        )

        # ====================================================================
        # Phase 1.5: Post-hoc witness validation of `optional` reactions
        # (only when scan was run WITHOUT activity-witness indicators).
        #
        # Without witness indicators, an `optional` classification could
        # in principle be a false positive — the scan probe found a
        # feasible alternative where NU_i flipped, but maybe that
        # alternative has FU=1 with F=0 (a "ghost" activity that the
        # witness indicators would have ruled out). To stay rigorous we
        # re-validate each `optional` classification with the witness-
        # equipped formulation; any reaction that fails reverts to its
        # witness value (always_present if witness=NU=0, always_absent
        # if witness=NU=1).
        # ====================================================================
        if not use_activity_witness_in_scan and optional_ids:
            logger.info(
                "[PHASE 1.5] Validating %d `optional` classifications with "
                "witness-equipped formulation (lean scan was used).",
                len(optional_ids),
            )
            from .alternative_states import create_activity_witness_constraints

            try:
                # Build a witness-equipped version of the master problem.
                witness_master = master_problem.copy()
                witness_rows = create_activity_witness_constraints(
                    thermo_model, objective_reaction_ids
                )
                witness_master.constraints.extend(witness_rows)

                # Persist for worker reuse.
                with tempfile.NamedTemporaryFile(
                    suffix=f".{model_format}", delete=False
                ) as wf:
                    witness_model_filepath = wf.name
                witness_solver = _make_fresh_solver(solver_prototype)
                witness_solver.build_problem_from_abstract(
                    witness_master, config=active_cfg
                )
                witness_solver.write_to_file(witness_model_filepath)

                reverted_to_present = 0
                reverted_to_absent = 0
                confirmed_optional = 0
                for rid in sorted(optional_ids):
                    # Re-probe: fix NU_rid to the OPPOSITE of its witness
                    # value and check if Z* is still reachable. Same logic
                    # as the lean scan, but now with witness indicators.
                    probe_solver = _make_fresh_solver(solver_prototype)
                    probe_solver.build_problem_from_file(
                        witness_model_filepath, config=active_cfg
                    )
                    try:
                        probe_solver.set_parameter("LogToConsole", 0)
                        probe_solver.set_parameter("BestObjStop", z_star)
                    except Exception:
                        pass

                    rxn = thermo_model.reactions.get_by_id(rid)
                    nu_var = rxn.not_use_variable_name
                    fix_to = 1.0 - float(nu_witness.get(rid, 0))
                    # Width = 2·1e-8 = 20·IntFeasTol; 2·IntFeasTol = 2e-9
                    # is at the boundary and can cause spurious infeasibility.
                    probe_solver.add_constraint(
                        name=f"VAL_FIX_NU_{rid}",
                        expression_map={nu_var: 1.0},
                        lb=fix_to - 1e-8,
                        ub=fix_to + 1e-8,
                        update_problem=True,
                    )
                    probe_solver.set_objective_from_dict(
                        {f"NU_{k}": 1.0 for k in nu_witness}, direction="max"
                    )
                    sol = probe_solver.optimize()
                    inc = getattr(sol, "objective_value", None)
                    if inc is not None and inc >= z_star - 1e-6:
                        confirmed_optional += 1
                    else:
                        # Witness validation failed -> revert to witness value
                        optional_ids.discard(rid)
                        if int(nu_witness.get(rid, 0)) == 1:
                            always_absent_ids.add(rid)
                            reverted_to_absent += 1
                        else:
                            always_present_ids.add(rid)
                            reverted_to_present += 1

                logger.info(
                    "[PHASE 1.5] Witness validation complete. "
                    "Confirmed optional: %d | Reverted to always_present: %d "
                    "| Reverted to always_absent: %d.",
                    confirmed_optional,
                    reverted_to_present,
                    reverted_to_absent,
                )
            except Exception as e:
                logger.warning(
                    "[PHASE 1.5] Witness validation failed (%s). "
                    "Keeping lean-scan classifications as-is — be aware "
                    "they were not witness-validated.",
                    e,
                )
            finally:
                try:
                    if witness_model_filepath and os.path.exists(
                        witness_model_filepath
                    ):
                        os.remove(witness_model_filepath)
                except Exception:
                    pass

        # ====================================================================
        # Optional early exit: skip Phase 2 (FU/BU directionality scan)
        # ====================================================================
        # Callers that only need NU classification (always_present /
        # always_absent / optional / undefined) — e.g. backbone-
        # identification strategies that map those to {positive_backbone,
        # negative_backbone, flexible} — don't need directionality info.
        # Phase 2 runs 2 MILPs per active reaction (FU + BU bound scan)
        # with a 7200s/reaction time limit by default; skipping it avoids
        # potentially hours of work that the caller would discard.
        #
        # When skip_directionality_scan=True, build the result dicts from
        # Phase-1 classifications alone, with placeholder status-only
        # values (no fwd_possible / bwd_possible flags). Downstream
        # consumers that care about directionality MUST leave this False
        # (the default) — passing it True silently strips that data.
        if skip_directionality_scan:
            logger.info(
                "[skip_directionality_scan=True] Skipping Phase 2 "
                "(FU/BU directionality scan). Returning Phase-1 NU "
                "classifications only: %d always-present, %d always-absent, "
                "%d optional, %d undefined.",
                len(always_present_ids),
                len(always_absent_ids),
                len(optional_ids),
                len(undefined_ids),
            )
            optimize_memory_usage()
            elapsed = time.time() - progress_state["start_time"]
            update_progress(f"Analysis complete (NU only)! Total: {elapsed:.1f}s")
            # PAPER-GRADE GATE (plan P1.2): an unresolved label must not reach
            # the compiled object. Until 2026-08-12 the only consequence of
            # leaving reactions `undefined` was a warning, and downstream
            # readers silently dropped them -- so a run could report a clean
            # core/optional split that rested on reactions nothing had
            # classified. `min_strict_classification` already makes PHASE
            # 1-STRICT either resolve everything or raise; this closes the
            # remaining path, where STRICT was disabled or skipped.
            if undefined_ids and min_strict_classification:
                raise RuntimeError(
                    f"[{scan_label}] {len(undefined_ids)} reaction(s) remain "
                    f"undefined after Phase 1, refinement and STRICT, but "
                    f"min_strict_classification=True requires every label to be "
                    f"resolved. These reactions have NOT been shown to be "
                    f"present, absent or optional; reporting a classification "
                    f"that omits them would overstate what was proven. "
                    f"Sample: {sorted(undefined_ids)[:10]}. "
                    f"Set min_strict_classification=false to accept an "
                    f"incomplete classification explicitly."
                )

            # Provenance: how each label was decided, not merely what it is.
            # See _build_label_provenance -- on iML1515/M9 roughly 41 % of MIN
            # labels are never probed, and nothing on disk used to say which.
            _final_labels = {}
            for _rid in always_present_ids:
                _final_labels[_rid] = "always_present"
            for _rid in always_absent_ids:
                _final_labels[_rid] = "always_absent"
            for _rid in optional_ids:
                _final_labels[_rid] = "optional"
            for _rid in undefined_ids:
                _final_labels[_rid] = "undefined"

            _prov = _build_label_provenance(
                scan_pool_ids=scan_pool_ids,
                topology_result=topology_result,
                fva_pre_present_fwd=fva_pre_present_fwd,
                fva_pre_present_rev=fva_pre_present_rev,
                fva_pre_absent=fva_pre_absent,
                undefined_ids=undefined_ids,
                treat_undefined_as_optional=bool(
                    min_refine_treat_undefined_as_optional
                ),
                final_labels=_final_labels,
            )

            # Log the certification breakdown once. `pending_p1_3` is the
            # intentional handoff to activity-witness certification, not a
            # defect; the zero counts are printed deliberately so a reader can
            # see the pipeline looked for them.
            from stoika.analysis.classification_provenance import (
                summarize_provenance,
            )

            _summary = summarize_provenance(_prov)
            logger.info(
                "[%s PROVENANCE] %d labels | by state %s | probed=%d "
                "undefined=%d timeout_defaulted=%d worker_failed=%d "
                "screening_only=%d pending_p1_3=%d",
                scan_label,
                _summary["n_records"],
                _summary["by_certificate_state"],
                _summary["n_probed"],
                _summary["n_undefined"],
                _summary["n_default_applied"],
                _summary["n_worker_failed"],
                _summary["n_screening_only"],
                _summary["n_pending_p1_3"],
            )

            def _entry(r_id: str, status: str) -> dict:
                rec = _prov.get(r_id)
                return {"status": status, **(rec.to_dict() if rec else {})}

            return (
                {r_id: _entry(r_id, "always_present") for r_id in always_present_ids},
                {r_id: _entry(r_id, "always_absent") for r_id in always_absent_ids},
                {r_id: _entry(r_id, "optional") for r_id in optional_ids},
                {r_id: _entry(r_id, "undefined") for r_id in undefined_ids},
                z_star,
            )

        # ====================================================================
        # Phase 2: Directionality (FU/BU) on present+optional
        # ====================================================================
        # The FVA-strict-sign pre-classified reactions ALSO have their
        # directionality proven (FU=1 for forward-only, BU=1 for
        # reverse-only). We exclude them from the Phase-2 MILP scan and
        # inject their known FU/BU values directly into the results dict
        # below — saves 2 MILPs per reaction.
        fva_pre_classified_for_phase2 = fva_pre_present_fwd | fva_pre_present_rev
        reactions_for_directionality_scan = sorted(
            (always_present_ids | optional_ids) - fva_pre_classified_for_phase2
        )

        fixed_present_ids = set(always_present_ids)
        fixed_absent_ids = set(always_absent_ids)

        progress_state["phase"] = "phase_2"
        progress_state["phase_2_total_reactions"] = len(
            reactions_for_directionality_scan
        )
        progress_state["total_chunks_phase_2_fu"] = len(
            list(chunked(reactions_for_directionality_scan, chunk_size))
        )
        progress_state["total_chunks_phase_2_bu"] = progress_state[
            "total_chunks_phase_2_fu"
        ]

        if not reactions_for_directionality_scan:
            logger.info("No reactions require directionality scan. Finishing.")
            update_progress("Analysis complete (no Phase 2 needed).")
            if undefined_ids:
                logger.warning(
                    "[SCAN] Returning %d undefined reactions in their own "
                    "bucket (Phase 2 was skipped). Sample (up to 10): %s",
                    len(undefined_ids),
                    sorted(undefined_ids)[:10],
                )
            return (
                {},
                {r_id: {"status": "always_absent"} for r_id in always_absent_ids},
                {},
                {r_id: {"status": "undefined"} for r_id in undefined_ids},
                z_star,
            )

        update_progress(
            f"Phase 2: Starting directionality scan for {len(reactions_for_directionality_scan)} reactions..."
        )

        phase2_fu_progress_callback = create_enhanced_progress_callback(
            progress_state,
            "Phase 2: FU scan",
            len(reactions_for_directionality_scan),
            "phase_2_fu",
        )
        phase2_fu_progress_callback.update_progress = update_progress

        phase2_bu_progress_callback = create_enhanced_progress_callback(
            progress_state,
            "Phase 2: BU scan",
            len(reactions_for_directionality_scan),
            "phase_2_bu",
        )
        phase2_bu_progress_callback.update_progress = update_progress

        # Cache handling for FU/BU
        fu_scan_results, bu_scan_results = {}, {}
        fu_cache_file = bu_cache_file = None

        if cache_dir:
            fu_cache_file = cache_dir / "fu_scan_results.json"
            bu_cache_file = cache_dir / "bu_scan_results.json"

        if (
            fu_cache_file
            and fu_cache_file.exists()
            and bu_cache_file
            and bu_cache_file.exists()
        ):
            try:
                with open(fu_cache_file) as f:
                    fu_cached = json.load(f)
                with open(bu_cache_file) as f:
                    bu_cached = json.load(f)
                current_params = {
                    "z_star": z_star,
                    "num_phase2_reactions": len(reactions_for_directionality_scan),
                    "always_present_count": len(always_present_ids),
                    "optional_count": len(optional_ids),
                }
                if (
                    fu_cached.get("_cache_params", {}) == current_params
                    and bu_cached.get("_cache_params", {}) == current_params
                ):
                    fu_scan_results = fu_cached.get("scan_results", {})
                    bu_scan_results = bu_cached.get("scan_results", {})
                    if fu_scan_results and bu_scan_results:
                        progress_state["phase_2_fu_completed"] = len(
                            reactions_for_directionality_scan
                        )
                        progress_state["phase_2_bu_completed"] = len(
                            reactions_for_directionality_scan
                        )
                        update_progress("Phase 2: Loaded FU/BU from cache.")
                else:
                    logger.info("Phase 2 cache mismatch; recomputing FU/BU.")
            except Exception as e:
                logger.warning(f"Failed to load FU/BU caches: {e}")

        if not fu_scan_results or not bu_scan_results:
            update_progress("Phase 2: Running concurrent FU and BU scans...")
            fu_scan_results, bu_scan_results = _run_concurrent_scans(
                reactions_for_directionality_scan,
                tmp_model_filepath,
                solver.get_solver_name(),
                # Honor caller's config — see note on first BINARY_MILP_CONFIG fix above.
                active_cfg,
                warm_start_basis,
                processes,
                chunk_size,
                main_process_log_level,
                phase2_fu_progress_callback,
                phase2_bu_progress_callback,
                cancellation_event,
                all_nu_ids=objective_reaction_ids,
                fixed_present_ids=fixed_present_ids,
                fixed_absent_ids=fixed_absent_ids,
                z_star=z_star,
                optimality_slack=float(cardinality_optimality_gap),
                directionality_strategy=directionality_strategy,
                proof_phase_time_limit_sec=proof_phase_time_limit_sec,
                incumbent_phase_time_limit_sec=incumbent_phase_time_limit_sec,
                concurrent_mip_count=concurrent_mip_count,
            )

            if fu_cache_file and bu_cache_file:
                try:
                    cache_params = {
                        "z_star": z_star,
                        "num_phase2_reactions": len(reactions_for_directionality_scan),
                        "always_present_count": len(always_present_ids),
                        "optional_count": len(optional_ids),
                    }
                    with open(fu_cache_file, "w") as f:
                        json.dump(
                            {
                                "_cache_params": cache_params,
                                "scan_results": fu_scan_results,
                            },
                            f,
                            indent=2,
                        )
                    with open(bu_cache_file, "w") as f:
                        json.dump(
                            {
                                "_cache_params": cache_params,
                                "scan_results": bu_scan_results,
                            },
                            f,
                            indent=2,
                        )
                except Exception as e:
                    logger.warning(f"Could not write Phase 2 caches: {e}")

        # Inject FVA-pre-classified directionality into the results dict.
        # forward_only ⇒ FU=1, BU=0 (proven by FVA min > 0).
        # reverse_only ⇒ FU=0, BU=1 (proven by FVA max < 0).
        # `compile_results_batch` thresholds at 0.5 so these flags will be
        # picked up correctly regardless of the exact float used.
        for rid in fva_pre_present_fwd:
            fu_scan_results[rid] = {"max_fu": 1.0, "min_fu": 1.0}
            bu_scan_results[rid] = {"max_bu": 0.0, "min_bu": 0.0}
        for rid in fva_pre_present_rev:
            fu_scan_results[rid] = {"max_fu": 0.0, "min_fu": 0.0}
            bu_scan_results[rid] = {"max_bu": 1.0, "min_bu": 1.0}

        if fva_pre_classified_for_phase2:
            logger.info(
                "[FVA-PRE] Injected directionality for %d FVA-pre-classified "
                "reactions (saved %d Phase-2 MILPs).",
                len(fva_pre_classified_for_phase2),
                2 * len(fva_pre_classified_for_phase2),  # FU + BU
            )

        # Validate and compile final outputs
        expected_reactions_set = set(reactions_for_directionality_scan)
        if not validate_scan_results(fu_scan_results, expected_reactions_set, "FU"):
            logger.warning("FU scan validation failed, continuing...")
        if not validate_scan_results(bu_scan_results, expected_reactions_set, "BU"):
            logger.warning("BU scan validation failed, continuing...")

        update_progress("Compiling final results...")
        final_always_present = compile_results_batch(
            always_present_ids, fu_scan_results, bu_scan_results, "always_present"
        )
        final_always_absent = {
            r_id: {"status": "always_absent"} for r_id in always_absent_ids
        }
        final_optional = compile_results_batch(
            optional_ids, fu_scan_results, bu_scan_results, "optional"
        )
        # Surface `undefined` reactions explicitly. These are reactions
        # whose per-reaction MILP probe terminated without proving
        # feasibility OR infeasibility (typically a solver time-limit
        # without an incumbent). Returning them in their own bucket
        # forces downstream consumers to make an explicit decision —
        # the alternative (silently merging them into another bucket)
        # is unsound and produced a real bug earlier in this codebase.
        final_undefined = {r_id: {"status": "undefined"} for r_id in undefined_ids}

        optimize_memory_usage()
        progress_state["overall_progress"] = 1.0
        elapsed = time.time() - progress_state["start_time"]
        update_progress(f"Analysis complete! Total time: {elapsed:.1f}s")

        logger.info(f"Persistent scan completed in {elapsed:.1f}s")
        logger.info(
            "Final results: %d always-present, %d always-absent, "
            "%d optional, %d undefined",
            len(final_always_present),
            len(final_always_absent),
            len(final_optional),
            len(final_undefined),
        )
        if final_undefined:
            sample = sorted(final_undefined)[:10]
            logger.warning(
                "[SCAN] %d reactions returned `undefined` — their per-"
                "reaction MILP probes did not prove feasibility or "
                "infeasibility within the time limit. Sample (up to 10): "
                "%s. Downstream code MUST decide explicitly how to handle "
                "these (e.g., raise, retry with longer time limit, "
                "exclude from MOPHU); they are NOT safe to silently merge "
                "into always_absent or optional.",
                len(final_undefined),
                sample,
            )

        return (
            final_always_present,
            final_always_absent,
            final_optional,
            final_undefined,
            z_star,
        )

    finally:
        if tmp_model_filepath and os.path.exists(tmp_model_filepath):
            try:
                os.remove(tmp_model_filepath)
            except OSError as e:
                logger.warning(f"Could not remove temp file {tmp_model_filepath}: {e}")
