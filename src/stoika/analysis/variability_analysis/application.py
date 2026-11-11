# File: src/stoika/analysis/variability_analysis/application.py
"""
Variable Variability Analysis (VVA) Results Application Module

This module handles applying VVA results to models in a clean, standalone way.
Keeps VVA logic separate from the core model classes.
"""

import json
import re
import logging
import time
import traceback
from pathlib import Path
from typing import Dict, Literal, Any, Optional, TYPE_CHECKING, Union

import pandas as pd

if TYPE_CHECKING:
    from stoika.core.base_metabolic_model import BaseMetabolicModel
    from stoika.core.thermo_model import ThermoModel
    from stoika.solvers import SolverInterface
    from stoika.solvers.config import SolverConfig

logger = logging.getLogger(__name__)


# Biological activity threshold — the manuscript's commitment about the
# minimum biologically meaningful flux. A reaction whose flux is below
# this magnitude (mmol gDW⁻¹ h⁻¹) is treated as inactive. Used as the
# floor for FVA-snap-to-zero so an FVA span that lands in the
# sub-1e-8 region is collapsed to exact zero (= biologically inactive)
# rather than retained as a tightly-pinned LP-precision bound (which
# pushes downstream MILPs into a numerical regime where summed
# expressions can exceed the validator's 1e-8 absolute tolerance via
# pure round-off). Aligned with
# ``DEFAULT_ACTIVITY_WITNESS_EPSILON`` in
# ``analysis/persistent_scan_worker.py:51`` and the ``1e-8`` constraint /
# binary tolerances in ``analysis/reaction_activity/validation.py:37,40``
# — three constants, same biological role, kept in sync at 1e-8.
ACTIVITY_THRESHOLD = 1e-8


# ============================================================================
# Public helper: FVA-based flux-bound tightening (one-shot)
# ============================================================================


def tighten_flux_bounds_via_fva(
    model: "ThermoModel",
    solver_prototype: "SolverInterface",
    *,
    solver_config: Optional["SolverConfig"] = None,
    fraction_of_optimum: float = 0.0,
    tolerance: float = 1e-9,
    bound_buffer: Optional[float] = None,
    on_failure: Literal["raise", "warn"] = "warn",
    processes: Optional[int] = None,
    exchange_spans_output_path: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """
    Tighten reaction (net-flux) bounds in-place using flux variability analysis.

    This is the "redGEM ±60" trick (Ataman & Hatzimanikatis, 2017)
    operationalized: intersect the model-defined ``[lb, ub]`` of every
    reaction with its buffered FVA envelope under the current constraints
    (yield, growth target, medium, thermo). Tightening happens **in place**
    on ``model``; nothing is returned beyond a stats dict.

    Why this matters for indicator-based MIN
    ------------------------------------------
    Native indicator constraints (``FU == 1 ⇒ F >= ε``) are reformulated by
    the solver as Big-M during root-node processing, where M is the variable's
    own upper bound. So:

    - With ``UB_F = 1000`` (the default ``BIGM`` fallback) the *effective*
      Big-M is 1000, and the LP relaxation is just as loose as a hand-rolled
      Big-M formulation would have been.
    - After this helper runs, ``UB_F`` collapses to whatever the FVA actually
      permits (typically 1–10× the achievable flux), which **tightens the
      LP relaxation by 100–1000×** without touching the modelling layer.

    Buffering (sign-preserving, tolerance-aligned)
    ----------------------------------------------
    A small ``bound_buffer`` is added to each FVA value before assigning,
    to reduce sensitivity to the solver tolerances FVA was solved under.
    This buffer never widens the current reaction bounds. Two invariants:

    1. **Auto-derive when not specified.** If ``bound_buffer`` is left at
       ``None``, the resolved value is
       ``min(max(10 × solver.lp_feasibility_tolerance, 1e-9), 1e-8)``.
       With ``DEFAULT_MILP_CONFIG`` (lp_feas = 1e-9) this gives ``1e-8`` —
       one decade above the LP feasibility tolerance and equal to
       ``DEFAULT_ACTIVITY_WITNESS_EPSILON``. The ceiling at the witness
       epsilon prevents Big-M trickle: reverse flux above the buffer
       threshold would otherwise be permitted without firing the BU
       witness in downstream MILPs. Pass an explicit value to override.
    2. **Sign-preserving.** A reaction whose FVA min is exactly ``0``
       (forward-only at the optimum) keeps ``new_lb = 0`` rather than
       being shifted to a tiny negative value that would re-introduce a
       reverse-direction coupling row in every TFBA build downstream.
       Same on the upper side for reverse-only reactions. LP-noise
       values within ``lp_feasibility_tolerance`` of zero are first
       snapped to exact zero before the buffer is applied.

    Parameters
    ----------
    model : ThermoModel
        The model whose reaction bounds will be tightened in place.
    solver_prototype : SolverInterface
        Solver to use for the FVA.
    solver_config : SolverConfig, optional
        Solver configuration (default: DEFAULT_MILP_CONFIG).
    fraction_of_optimum : float, optional
        FVA optimality fraction (default: 0.0 — full variability under
        whatever extra constraints the model already carries; 1.0 would
        force the FVA to respect the current objective optimum, which is
        usually NOT what you want here because the yield/growth constraints
        are already in the model as hard rows).
    tolerance : float, optional
        Numerical rounding tolerance passed through to
        :func:`apply_variability_results` (default: 1e-9, matching
        DEFAULT_MILP_CONFIG's FeasibilityTol).
    bound_buffer : float, optional
        Slack added on each side of the FVA envelope before applying as the
        new bound. Default ``None`` triggers auto-derive from
        ``solver_config.lp_feasibility_tolerance`` (typically resolves to
        ``1e-8`` with DEFAULT_MILP_CONFIG). Sign-preserving in either case
        — see the "Buffering" section above.
    on_failure : {"raise", "warn"}, optional
        Behaviour if the FVA itself fails. ``"warn"`` (default) logs a
        warning and leaves bounds untouched; ``"raise"`` re-raises.
    processes : int, optional
        Number of parallel FVA worker processes. Default ``None`` defers
        to ``flux_variability_analysis``'s adaptive ``calculate_optimal_processes``.
        Set explicitly when you need to coordinate worker count with a
        per-worker ``Threads`` setting on ``solver_config`` — otherwise
        the adaptive default may pick more workers than there are
        threads-per-core to feed them.
    exchange_spans_output_path : str or Path, optional
        When provided, the exchange-reaction subset of the FVA dataframe
        is written to this path as JSON before the tightening pass
        applies the buffered bounds. Schema: a top-level object mapping
        each exchange reaction id to ``{"min_flux", "max_flux",
        "is_thermo_aware"}``. ``is_thermo_aware`` is hard-coded ``True``
        because :func:`flux_variability_analysis` builds a TFBA problem
        by default — callers that bypass thermodynamics should reflect
        that in a wrapper. Used by the v8 Fig. 2a TFVA exchange-span
        panel so the figure is one notebook hop away with no re-runs.
        Persists the **raw** (un-snapped, un-buffered) FVA values: the
        buffer is a numerical-stability device for re-applying the
        bounds, not a property of the variability envelope itself.

    Returns
    -------
    dict
        ``{"variables_processed", "variables_updated", "variables_skipped",
        "variables_missing", "elapsed_sec", "fva_status"}``.
        ``fva_status`` is one of ``"ok"``, ``"failed"``, ``"empty"``.
    """
    from stoika.analysis.variability_analysis.core import (
        flux_variability_analysis,
    )
    from stoika.solvers.config import DEFAULT_MILP_CONFIG

    if solver_config is None:
        solver_config = DEFAULT_MILP_CONFIG

    t0 = time.time()
    stats: Dict[str, Any] = {
        "variables_processed": 0,
        "variables_updated": 0,
        "variables_skipped": 0,
        "variables_missing": 0,
        "elapsed_sec": 0.0,
        "fva_status": "ok",
        "bounds_snapped_to_zero": 0,
        "resolved_bound_buffer": None,
    }

    # 1. Run FVA
    try:
        fva_kwargs: Dict[str, Any] = {
            "fraction_of_optimum": fraction_of_optimum,
            "solver_interface_prototype": solver_prototype,
            "solver_config": solver_config,
        }
        if processes is not None:
            fva_kwargs["processes"] = processes
        fva_df = flux_variability_analysis(model, **fva_kwargs)
    except Exception as e:
        stats["fva_status"] = "failed"
        stats["elapsed_sec"] = time.time() - t0
        msg = f"FVA-based bound tightening failed: {e}"
        if on_failure == "raise":
            raise RuntimeError(msg) from e
        logger.warning(msg)
        return stats

    if fva_df is None or fva_df.empty:
        stats["fva_status"] = "empty"
        stats["elapsed_sec"] = time.time() - t0
        logger.warning(
            "FVA returned no rows; flux bounds left untouched. "
            "Check that the model is feasible and has flux variables."
        )
        return stats

    # 1b. Optional: persist the exchange-reaction subset of the raw FVA
    # envelope. This snapshots the thermo-aware variability of every
    # exchange under the yield-constrained model — the data Fig. 2a in
    # PLAN_v8 plots — before the buffer/snap pass mutates the dataframe
    # for bound application. Caller is expected to ensure the parent
    # directory exists (the workflow passes config.output_dir, which is
    # already mkdir'd).
    if exchange_spans_output_path is not None:
        try:
            out_path = Path(exchange_spans_output_path)
            exchange_ids = {
                rxn.id for rxn in model.reactions if rxn.is_exchange
            }
            present = [rid for rid in fva_df.index if rid in exchange_ids]
            payload: Dict[str, Dict[str, Any]] = {
                str(rid): {
                    "min_flux": float(fva_df.loc[rid, "minimum"]),
                    "max_flux": float(fva_df.loc[rid, "maximum"]),
                    "is_thermo_aware": True,
                }
                for rid in present
            }
            out_path.parent.mkdir(parents=True, exist_ok=True)
            with out_path.open("w") as f:
                json.dump(payload, f, indent=2, sort_keys=True)
            stats["exchange_spans_path"] = str(out_path)
            stats["exchange_spans_count"] = len(payload)
            logger.info(
                "Persisted thermo-aware FVA exchange spans: "
                "%d reactions → %s",
                len(payload), out_path,
            )
        except Exception as e:
            logger.warning(
                "Failed to persist FVA exchange spans to %s: %s",
                exchange_spans_output_path, e,
            )

    # 2. Buffer the envelope so we do not push the LP into infeasibility at
    #    the new bounds. Sign-preserving + tolerance-aligned (see the
    #    "Buffering" section in the docstring above).
    buffered, buf_stats = snap_and_buffer_fva_envelope(
        fva_df,
        solver_config=solver_config,
        bound_buffer=bound_buffer,
    )
    buffer = buf_stats["resolved_bound_buffer"]

    stats["bounds_snapped_to_zero"] = buf_stats["bounds_snapped_to_zero"]
    stats["resolved_bound_buffer"] = buffer

    # 3. Apply (in place)
    apply_stats = apply_variability_results(
        model=model,
        vva_results=buffered,
        variable_type="flux",
        tolerance=tolerance,
        missing_variable_action="warn",
        submodel_mode=False,
        debug_mode=False,
        flux_bound_policy="tighten",
    )
    stats.update(apply_stats)
    # apply_stats may not carry the buffer keys we set above — re-attach
    # so the caller can read them back.
    stats["bounds_snapped_to_zero"] = buf_stats["bounds_snapped_to_zero"]
    stats["resolved_bound_buffer"] = buffer
    stats["elapsed_sec"] = time.time() - t0

    # 4. Friendly summary
    n_total = stats["variables_processed"]
    n_updated = stats["variables_updated"]
    if n_total:
        pct = 100.0 * n_updated / n_total
        logger.info(
            f"FVA-tightened flux bounds: {n_updated}/{n_total} reactions "
            f"updated ({pct:.1f}%) in {stats['elapsed_sec']:.1f}s "
            f"(buffer = {buffer:.1e}, sign-preserving; "
            f"{stats['bounds_snapped_to_zero']} bounds snapped to zero, "
            f"fraction_of_optimum = {fraction_of_optimum:.2f})."
        )

    return stats


def apply_variability_results(
    model: "BaseMetabolicModel",
    vva_results: pd.DataFrame,
    variable_type: Literal["flux", "log_concentration", "dg_actual", "dg_std"] = "flux",
    tolerance: float = 1e-9,
    missing_variable_action: Literal["skip", "warn", "error"] = "warn",
    submodel_mode: bool = False,
    debug_mode: bool = False,
    *,
    flux_bound_policy: Literal["tighten", "replace"] = "tighten",
) -> Dict[str, int]:
    """
    Apply variability analysis results to a model with enhanced error handling.

    Flux results tighten existing reaction bounds by default: the normalized
    result interval is intersected with the current interval. An empty
    intersection is warned about and skipped, leaving both bounds and stored
    flux metadata unchanged. To deliberately replace an interval, including
    widening it, pass ``flux_bound_policy="replace"``. Stored ``fva_flux_min``
    and ``fva_flux_max`` describe the bounds actually applied; the input
    dataframe is not modified. The existing numerical normalization and
    update tolerance still apply, so this operation is not a feasibility
    certificate or a check that the results came from the current model.

    This policy concerns flux bounds only. Concentration and actual-Gibbs
    application retain their existing storage semantics. Standard-Gibbs
    (``dg_std``) writeback is unsupported: nonempty input raises
    ``NotImplementedError`` before changing the model. A variability interval
    must not overwrite the scientific mean and standard deviation or shift
    a shared-uncertainty coupling. Calculating standard-Gibbs variability
    remains supported; an empty, correctly shaped dataframe is without effect.

    Args:
        model: The metabolic model to apply results to
        vva_results: DataFrame with 'minimum' and 'maximum' columns, indexed by variable names
        variable_type: Type of variables in the results
        tolerance: Numerical tolerance for bound comparisons
        flux_bound_policy: For flux results, intersect with current bounds
            ("tighten", default) or deliberately overwrite them ("replace").
            "replace" is rejected for other variable types.
        missing_variable_action: What to do when variables in results don't exist in current model
        submodel_mode: Whether to handle this as application to a submodel (more lenient)
        debug_mode: Enable detailed debugging output

    Returns:
        Dictionary with counts of changes

    Raises:
        NotImplementedError: Nonempty standard-Gibbs results cannot currently
            be applied without changing the underlying uncertainty model.

    """
    # Enhanced input validation with detailed error messages
    try:
        if flux_bound_policy not in ("tighten", "replace"):
            raise ValueError(f"Invalid flux_bound_policy '{flux_bound_policy}'.")
        if variable_type != "flux" and flux_bound_policy != "tighten":
            raise ValueError("flux_bound_policy='replace' only applies to flux results.")
        if not isinstance(vva_results, pd.DataFrame):
            raise TypeError(
                f"vva_results must be a pandas DataFrame, got {type(vva_results)}"
            )

        required_columns = {"minimum", "maximum"}
        if not required_columns.issubset(vva_results.columns):
            missing_cols = required_columns - set(vva_results.columns)
            available_cols = list(vva_results.columns)
            raise ValueError(
                f"vva_results missing required columns: {missing_cols}. "
                f"Available columns: {available_cols}"
            )

        if vva_results.empty:
            logger.info("Empty VVA results provided, no changes made.")
            return {
                "variables_processed": 0,
                "variables_updated": 0,
                "variables_skipped": 0,
                "variables_missing": 0,
            }

        # Validate variable_type
        valid_types = ["flux", "log_concentration", "dg_actual", "dg_std"]
        if variable_type not in valid_types:
            raise ValueError(
                f"Invalid variable_type '{variable_type}'. Must be one of: {valid_types}"
            )

        # Debug info
        if debug_mode:
            logger.info(f"=== VVA APPLICATION DEBUG INFO ===")
            logger.info(f"Model ID: {model.id}")
            logger.info(f"Model Type: {type(model).__name__}")
            logger.info(f"Variable Type: {variable_type}")
            logger.info(f"VVA Results Shape: {vva_results.shape}")
            logger.info(f"VVA Results Index Type: {type(vva_results.index)}")
            logger.info(f"Sample VVA variable names: {list(vva_results.index[:5])}")
            logger.info(
                f"Model has {len(model.reactions)} reactions, {len(model.metabolites)} metabolites"
            )

    except Exception as e:
        logger.error(f"Input validation failed: {e}")
        logger.error(f"Exception type: {type(e).__name__}")
        logger.error(f"Traceback: {traceback.format_exc()}")
        raise

    # Initialize counters
    stats = {
        "variables_processed": len(vva_results),
        "variables_updated": 0,
        "variables_skipped": 0,
        "variables_missing": 0,
    }

    logger.info(
        f"Applying {variable_type} variability results to model '{model.id}' "
        f"({len(vva_results)} variables, submodel_mode={submodel_mode}, debug_mode={debug_mode})"
    )

    try:
        # Dispatch to appropriate handler with enhanced error context
        if variable_type == "flux":
            stats.update(
                _apply_flux_variability_results(
                    model,
                    vva_results,
                    tolerance,
                    missing_variable_action,
                    submodel_mode,
                    debug_mode,
                    flux_bound_policy,
                )
            )
        elif variable_type == "log_concentration":
            stats.update(
                _apply_log_concentration_variability_results(
                    model,
                    vva_results,
                    tolerance,
                    missing_variable_action,
                    submodel_mode,
                    debug_mode,
                )
            )
        elif variable_type == "dg_actual":
            stats.update(
                _apply_dg_actual_variability_results(
                    model,
                    vva_results,
                    tolerance,
                    missing_variable_action,
                    submodel_mode,
                    debug_mode,
                )
            )
        elif variable_type == "dg_std":
            stats.update(
                _apply_dg_std_variability_results(
                    model,
                    vva_results,
                    tolerance,
                    missing_variable_action,
                    submodel_mode,
                    debug_mode,
                )
            )
        else:
            raise ValueError(f"Unsupported variable_type: {variable_type}")

        # Log summary
        logger.info(
            f"Applied {variable_type} variability results: "
            f"{stats['variables_updated']} updated, "
            f"{stats['variables_skipped']} skipped, "
            f"{stats['variables_missing']} missing"
        )

        return stats

    except Exception as e:
        logger.error(f"Failed to apply variability results for {variable_type}: {e}")
        logger.error(f"Exception type: {type(e).__name__}")
        logger.error(f"Full traceback: {traceback.format_exc()}")

        raise


def _round_to_tolerance(value: float, tolerance: float) -> float:
    """
    Round values to tolerance to avoid floating-point precision artifacts.

    Args:
        value: The value to round
        tolerance: The tolerance threshold

    Returns:
        Rounded value
    """
    if abs(value) < tolerance:
        return 0.0
    return value


def snap_and_buffer_fva_envelope(
    fva_df: pd.DataFrame,
    *,
    solver_config: "SolverConfig",
    bound_buffer: Optional[float] = None,
) -> tuple[pd.DataFrame, Dict[str, Any]]:
    """Sign-preserving, tolerance-aligned snap + buffer of an FVA envelope.

    Wraps the LP-noise-snap and bound-buffer transformation that
    :func:`tighten_flux_bounds_via_fva` applies inline, so the same
    transformation can be reused before pasting an already-computed FVA
    envelope onto a model (e.g. the per-DIME `_apply_variability_bounds`
    pass in a separate workflow, which previously pasted
    raw VVA min/max and could push large yeast-class joint problems
    marginally infeasible by stacking ~1500 reactions' worth of
    per-reaction LP-tolerance noise).

    Two invariants:

    1. **Snap sub-activity-threshold values to exact zero**,
       sign-preserving. Values within ``snap_tol`` of zero (= the larger
       of ``solver_config.lp_feasibility_tolerance`` and the biological
       activity threshold ``ACTIVITY_THRESHOLD = 1e-8``) are snapped to
       ``0.0`` before buffering. Two roles in one snap:
         (a) Eliminate LP-noise — a structurally forward-only reaction
             whose FVA min comes back as ``-1e-15`` does not survive
             as ``-1e-15 - buffer`` (which would re-introduce a reverse
             coupling row downstream).
         (b) Eliminate sub-activity-threshold bounds — a reaction whose
             FVA span lands at e.g. 5e-9 is biologically inactive per
             the manuscript's 1e-8 activity floor, and pinning the
             downstream master MILP at sub-1e-8 bounds pushes its
             solutions into a numerical regime where summed-expression
             residuals exceed the validator's 1e-8 absolute tolerance
             via pure round-off (yesterday's MIN-scan validator
             diagnostic surfaced exactly this).
    2. **Sign-preserving buffer.** Each side of the envelope is shifted
       outward by ``bound_buffer`` (resolved via :func:`_resolve_bound_buffer`,
       default ``min(max(10·lp_feas_tol, 1e-9), 1e-8)``), with the buffer
       clipped at zero on the side that was ``≥0`` (resp. ``≤0``) before
       buffering — so forward-only stays forward-only and reverse-only
       stays reverse-only.

    Returns
    -------
    (buffered, stats)
        ``buffered`` is a copy of ``fva_df`` with the transformation
        applied. ``stats`` carries ``"resolved_bound_buffer"`` and
        ``"bounds_snapped_to_zero"``.
    """
    buffer = _resolve_bound_buffer(bound_buffer, solver_config)
    # v8 (2026-05-10): snap floor anchored at biological activity threshold
    # per DJ memo. Previously this used ``lp_feasibility_tolerance`` (1e-9)
    # which is an engineering precision floor; an FVA span just above LP
    # precision (e.g., 5e-9) would survive snap and pin a reaction at
    # sub-activity-threshold bounds, which downstream MILPs then satisfy
    # at LP precision and produce summed-expression residuals just above
    # the validator's 1e-8 absolute tolerance. Snapping at the activity
    # threshold instead means: any FVA span below 1e-8 (= biologically
    # inactive) is collapsed to exact zero, leaving the LP free to work
    # at the activity-threshold bound regime where its precision is
    # comfortable. The ``max`` keeps snap_tol >= LP precision if a
    # future config raises ``lp_feasibility_tolerance`` above 1e-8.
    lp_feas_tol = float(
        getattr(solver_config, "lp_feasibility_tolerance", None) or 1e-9
    )
    snap_tol = max(lp_feas_tol, ACTIVITY_THRESHOLD)
    buffered = fva_df.copy()

    # (a) Snap LP-noise values near structural zero down to exact 0 BEFORE
    #     buffering, so e.g. fva_min = 1e-15 doesn't survive as
    #     -1e-15 - buffer when the reaction is structurally forward-only.
    n_snapped_min = int((buffered["minimum"].abs() < snap_tol).sum())
    n_snapped_max = int((buffered["maximum"].abs() < snap_tol).sum())
    buffered["minimum"] = buffered["minimum"].apply(
        lambda v: _round_to_tolerance(v, snap_tol)
    )
    buffered["maximum"] = buffered["maximum"].apply(
        lambda v: _round_to_tolerance(v, snap_tol)
    )

    # (b) Sign-preserving buffer.
    #     min >= 0  → floor new_lb at 0  (forward-only stays forward-only)
    #     max <= 0  → cap   new_ub at 0  (reverse-only stays reverse-only)
    #     mixed     → buffer freely on both sides
    #
    # Zero-zero reactions (post-snap min == 0 AND max == 0) deliberately
    # collapse to ``[0, 0]`` here: ``remove_zero_flux_reactions`` deletes
    # them in the very next workflow step, and any non-zero bound we pasted
    # would re-introduce a directionality coupling row downstream that
    # would just have to be torn down again.
    new_min = buffered["minimum"] - buffer
    new_max = buffered["maximum"] + buffer
    new_min = new_min.where(buffered["minimum"] < 0, new_min.clip(lower=0.0))
    new_max = new_max.where(buffered["maximum"] > 0, new_max.clip(upper=0.0))
    buffered["minimum"] = new_min
    buffered["maximum"] = new_max

    return buffered, {
        "resolved_bound_buffer": buffer,
        "bounds_snapped_to_zero": n_snapped_min + n_snapped_max,
    }


def _resolve_bound_buffer(
    bound_buffer: Optional[float], solver_config: "SolverConfig"
) -> float:
    """Pick a sign-preserving FVA-envelope buffer aligned with solver tolerance.

    Floor   : 10 × ``solver_config.lp_feasibility_tolerance`` — well above
              the LP solver's structural zero, so the LP at the new
              bound is not made marginally infeasible by FVA-side
              numerical noise.
    Ceiling : 1e-8 (= ``DEFAULT_ACTIVITY_WITNESS_EPSILON``). Above this
              the buffer would let reverse flux trickle past the
              activity-witness threshold without firing the BU witness
              in downstream MILPs (Big-M trickle).

    With ``DEFAULT_MILP_CONFIG`` (lp_feas = 1e-9) the resolved buffer is
    ``1e-8``. Pass an explicit ``bound_buffer`` to override.
    """
    if bound_buffer is not None:
        return float(bound_buffer)
    feas = getattr(solver_config, "lp_feasibility_tolerance", None)
    feas_f = float(feas) if feas is not None else 1e-9
    return min(max(10.0 * feas_f, 1e-9), 1e-8)


def _ensure_bound_consistency(
    lower: float, upper: float, tolerance: float
) -> tuple[float, float]:
    """
    Ensure bound consistency after rounding, maintaining lower < upper relationship.

    Args:
        lower: Lower bound
        upper: Upper bound
        tolerance: Numerical tolerance

    Returns:
        Tuple of (consistent_lower, consistent_upper) with proper separation
    """
    # Round both bounds
    rounded_lower = _round_to_tolerance(lower, tolerance)
    rounded_upper = _round_to_tolerance(upper, tolerance)

    # If bounds are equal or too close after rounding, add separation
    if abs(rounded_lower - rounded_upper) <= tolerance:
        # Add small separation: lower - tol, upper + tol
        rounded_lower = rounded_lower - tolerance
        rounded_upper = rounded_upper + tolerance
        return rounded_lower, rounded_upper

    # If lower > upper after rounding, adjust and add separation
    if rounded_lower > rounded_upper:
        # Choose the midpoint and add separation around it
        midpoint = (lower + upper) / 2.0
        rounded_lower = midpoint - tolerance
        rounded_upper = midpoint + tolerance

    return rounded_lower, rounded_upper


def _apply_flux_variability_results(
    model: "BaseMetabolicModel",
    vva_results: pd.DataFrame,
    tolerance: float,
    missing_variable_action: str,
    submodel_mode: bool,
    debug_mode: bool = False,
    flux_bound_policy: Literal["tighten", "replace"] = "tighten",
) -> Dict[str, int]:
    """Apply flux variability results to reaction bounds AND store in thermo attributes."""
    stats = {"variables_updated": 0, "variables_skipped": 0, "variables_missing": 0}

    if debug_mode:
        logger.info(f"=== FLUX VVA APPLICATION DEBUG ===")
        logger.info(f"Processing {len(vva_results)} flux variables")
        logger.info(f"Model has {len(model.reactions)} reactions")
        logger.info(f"Tolerance for rounding: {tolerance}")

    processed_count = 0
    for var_id_obj, row in vva_results.iterrows():
        processed_count += 1
        var_id = str(var_id_obj)

        try:
            if debug_mode and processed_count <= 5:  # Show first 5 for debugging
                logger.info(
                    f"Processing flux variable {processed_count}: '{var_id}' = [{row['minimum']}, {row['maximum']}]"
                )

            # Check if reaction exists in current model
            if var_id not in model.reactions:
                stats["variables_missing"] += 1
                _handle_missing_variable(
                    var_id,
                    missing_variable_action,
                    submodel_mode,
                    "reaction",
                    debug_mode,
                )
                continue

            rxn = model.reactions.get_by_id(var_id)
            raw_min_flux, raw_max_flux = row["minimum"], row["maximum"]

            # Enhanced validation with detailed error info
            if pd.isna(raw_min_flux) or pd.isna(raw_max_flux):
                stats["variables_skipped"] += 1
                logger.warning(
                    f"Skipping {var_id}: NaN values (min={raw_min_flux}, max={raw_max_flux})"
                )
                continue

            if raw_min_flux > raw_max_flux + tolerance:
                stats["variables_skipped"] += 1
                logger.warning(
                    f"Skipping {var_id}: Invalid bounds min={raw_min_flux:.6g} > max={raw_max_flux:.6g}"
                )
                continue

            # Apply tolerance-based rounding to VVA bounds
            new_min_flux, new_max_flux = _ensure_bound_consistency(
                raw_min_flux, raw_max_flux, tolerance
            )

            if debug_mode and processed_count <= 5:
                if (new_min_flux != raw_min_flux) or (new_max_flux != raw_max_flux):
                    logger.info(
                        f"  Raw VVA bounds: [{raw_min_flux:.12g}, {raw_max_flux:.12g}]"
                    )
                    logger.info(
                        f"  Rounded VVA bounds: [{new_min_flux:.12g}, {new_max_flux:.12g}]"
                    )

            # Buffering/rounding may reach beyond a medium or objective pin.
            # Tightening must preserve that existing constraint; deliberate
            # replacement is a separate, explicitly requested operation.
            current_lb, current_ub = rxn.lower_bound, rxn.upper_bound
            if flux_bound_policy == "tighten":
                final_lb = max(current_lb, new_min_flux)
                final_ub = min(current_ub, new_max_flux)
            else:
                final_lb, final_ub = new_min_flux, new_max_flux

            if debug_mode and processed_count <= 5:
                logger.info(f"  Current bounds: [{current_lb:.6g}, {current_ub:.6g}]")
                logger.info(f"  Final bounds: [{final_lb:.6g}, {final_ub:.6g}]")

            # Even a sub-tolerance inverted intersection is empty. Do not
            # pass it to reaction setters that could swap/coerce the bounds.
            if final_lb > final_ub:
                stats["variables_skipped"] += 1
                logger.warning(
                    f"Inconsistent bounds for {var_id}: "
                    f"current=[{current_lb:.6g}, {current_ub:.6g}], "
                    f"VVA=[{new_min_flux:.6g}, {new_max_flux:.6g}], "
                    f"final=[{final_lb:.6g}, {final_ub:.6g}]"
                )
                continue

            # Apply bounds if they actually change
            bounds_updated = (
                abs(current_lb - final_lb) > tolerance
                or abs(current_ub - final_ub) > tolerance
            )
            if bounds_updated:
                # Set the pair atomically: explicit replacement can move an
                # interval entirely beyond its former endpoints.
                rxn.bounds = (final_lb, final_ub)

            # Preserve the applied interval, not an unclipped candidate that
            # could later reopen an existing bound during model preparation.
            if not hasattr(rxn, "thermo") or rxn.thermo is None:
                rxn.thermo = {}

            rxn.thermo["fva_flux_min"] = rxn.lower_bound
            rxn.thermo["fva_flux_max"] = rxn.upper_bound

            if bounds_updated:
                stats["variables_updated"] += 1
                if debug_mode:
                    logger.info(
                        f"Updated flux bounds for {var_id}: [{final_lb:.6g}, {final_ub:.6g}]"
                    )

        except Exception as e:
            stats["variables_skipped"] += 1
            logger.error(f"Error processing flux variable '{var_id}': {e}")
            logger.error(f"Row data: {row.to_dict()}")
            logger.error(f"Traceback: {traceback.format_exc()}")

    if debug_mode:
        logger.info(f"Flux VVA application completed: {stats}")

    return stats


def _apply_log_concentration_variability_results(
    model: "BaseMetabolicModel",
    vva_results: pd.DataFrame,
    tolerance: float,
    missing_variable_action: str,
    submodel_mode: bool,
    debug_mode: bool = False,
) -> Dict[str, int]:
    """Apply log concentration variability results to metabolite thermo data."""
    from stoika.core.thermo_model import ThermoModel

    if not isinstance(model, ThermoModel):
        error_msg = (
            f"Log concentration VVA requires ThermoModel, got {type(model).__name__}"
        )
        logger.error(error_msg)
        raise ValueError(error_msg)

    stats = {"variables_updated": 0, "variables_skipped": 0, "variables_missing": 0}

    if debug_mode:
        logger.info(f"=== LOG CONCENTRATION VVA APPLICATION DEBUG ===")
        logger.info(f"Processing {len(vva_results)} LC variables")
        logger.info(f"Model has {len(model.metabolites)} metabolites")
        logger.info(f"Tolerance for rounding: {tolerance}")

    processed_count = 0
    for var_id_obj, row in vva_results.iterrows():
        processed_count += 1
        var_id = str(var_id_obj)

        try:
            if debug_mode and processed_count <= 5:
                logger.info(
                    f"Processing LC variable {processed_count}: '{var_id}' = [{row['minimum']}, {row['maximum']}]"
                )

            # Extract metabolite ID from LC variable name
            met_id_match = re.match(r"LC_(.+)", var_id)
            if not met_id_match:
                stats["variables_skipped"] += 1
                logger.warning(
                    f"Invalid LC variable name format: '{var_id}' (expected LC_<metabolite_id>)"
                )
                continue

            met_id = met_id_match.group(1)

            if debug_mode and processed_count <= 5:
                logger.info(f"  Extracted metabolite ID: '{met_id}'")

            # Check if metabolite exists in current model
            if met_id not in model.metabolites:
                stats["variables_missing"] += 1
                _handle_missing_variable(
                    met_id,
                    missing_variable_action,
                    submodel_mode,
                    "metabolite",
                    debug_mode,
                )
                continue

            met = model.metabolites.get_by_id(met_id)
            raw_min_lc, raw_max_lc = row["minimum"], row["maximum"]

            # Enhanced validation
            if pd.isna(raw_min_lc) or pd.isna(raw_max_lc):
                stats["variables_skipped"] += 1
                logger.warning(
                    f"Skipping {met_id}: NaN LC values (min={raw_min_lc}, max={raw_max_lc})"
                )
                continue

            if raw_min_lc > raw_max_lc + tolerance:
                stats["variables_skipped"] += 1
                logger.warning(
                    f"Skipping {met_id}: Invalid LC bounds min={raw_min_lc:.6g} > max={raw_max_lc:.6g}"
                )
                continue

            # Apply tolerance-based rounding to LC bounds
            new_min_lc, new_max_lc = _ensure_bound_consistency(
                raw_min_lc, raw_max_lc, tolerance
            )

            if debug_mode and processed_count <= 5:
                if (new_min_lc != raw_min_lc) or (new_max_lc != raw_max_lc):
                    logger.info(
                        f"  Raw LC bounds: [{raw_min_lc:.12g}, {raw_max_lc:.12g}]"
                    )
                    logger.info(
                        f"  Rounded LC bounds: [{new_min_lc:.12g}, {new_max_lc:.12g}]"
                    )

            # Ensure thermo attribute exists
            if not hasattr(met, "thermo") or met.thermo is None:
                met.thermo = {}

            # ALWAYS OVERRIDE - No tightening check! (use rounded values)
            current_min = met.thermo.get("fva_lc_min")
            current_max = met.thermo.get("fva_lc_max")

            if debug_mode and processed_count <= 5:
                logger.info(f"  Current LC bounds: [{current_min}, {current_max}]")
                logger.info(f"  New LC bounds: [{new_min_lc:.6g}, {new_max_lc:.6g}]")

            # COMPLETE OVERRIDE - Always apply new bounds (rounded)
            met.thermo["fva_lc_min"] = new_min_lc
            met.thermo["fva_lc_max"] = new_max_lc

            stats["variables_updated"] += 1
            if debug_mode:
                logger.info(
                    f"Updated LC bounds for {met_id}: [{new_min_lc:.6g}, {new_max_lc:.6g}] (OVERRIDE)"
                )

        except Exception as e:
            stats["variables_skipped"] += 1
            logger.error(f"Error processing LC variable '{var_id}': {e}")
            logger.error(f"Row data: {row.to_dict()}")
            logger.error(f"Traceback: {traceback.format_exc()}")

    # Mark that solver problem needs rebuilding if any LC bounds changed
    if stats["variables_updated"] > 0:
        model._solver_problem_dirty = True
        if debug_mode:
            logger.info("Marked solver problem as dirty due to LC bound changes")

    if debug_mode:
        logger.info(f"LC VVA application completed: {stats}")

    return stats


def _apply_dg_actual_variability_results(
    model: "BaseMetabolicModel",
    vva_results: pd.DataFrame,
    tolerance: float,
    missing_variable_action: str,
    submodel_mode: bool,
    debug_mode: bool = False,
) -> Dict[str, int]:
    """Apply actual Gibbs energy variability results to reaction thermo data."""
    from stoika.core.thermo_model import ThermoModel

    if not isinstance(model, ThermoModel):
        error_msg = f"Gibbs energy VVA requires ThermoModel, got {type(model).__name__}"
        logger.error(error_msg)
        raise ValueError(error_msg)

    stats = {"variables_updated": 0, "variables_skipped": 0, "variables_missing": 0}

    if debug_mode:
        logger.info(f"=== DG ACTUAL VVA APPLICATION DEBUG ===")
        logger.info(f"Processing {len(vva_results)} DG variables")
        logger.info(f"Tolerance for rounding: {tolerance}")

    processed_count = 0
    for var_id_obj, row in vva_results.iterrows():
        processed_count += 1
        var_id = str(var_id_obj)

        try:
            if debug_mode and processed_count <= 5:
                logger.info(
                    f"Processing DG variable {processed_count}: '{var_id}' = [{row['minimum']}, {row['maximum']}]"
                )

            # Extract reaction ID from DG variable name
            rxn_id_match = re.match(r"DG_(.+)", var_id)
            if not rxn_id_match:
                stats["variables_skipped"] += 1
                logger.warning(
                    f"Invalid DG variable name format: '{var_id}' (expected DG_<reaction_id>)"
                )
                continue

            rxn_id = rxn_id_match.group(1)

            if debug_mode and processed_count <= 5:
                logger.info(f"  Extracted reaction ID: '{rxn_id}'")

            # Check if reaction exists in current model
            if rxn_id not in model.reactions:
                stats["variables_missing"] += 1
                _handle_missing_variable(
                    rxn_id,
                    missing_variable_action,
                    submodel_mode,
                    "reaction",
                    debug_mode,
                )
                continue

            rxn = model.reactions.get_by_id(rxn_id)
            raw_min_dg, raw_max_dg = row["minimum"], row["maximum"]

            # Enhanced validation
            if pd.isna(raw_min_dg) or pd.isna(raw_max_dg):
                stats["variables_skipped"] += 1
                logger.warning(
                    f"Skipping {rxn_id}: NaN DG values (min={raw_min_dg}, max={raw_max_dg})"
                )
                continue

            if raw_min_dg > raw_max_dg + tolerance:
                stats["variables_skipped"] += 1
                logger.warning(
                    f"Skipping {rxn_id}: Invalid DG bounds min={raw_min_dg:.6g} > max={raw_max_dg:.6g}"
                )
                continue

            # Apply tolerance-based rounding to DG bounds
            new_min_dg, new_max_dg = _ensure_bound_consistency(
                raw_min_dg, raw_max_dg, tolerance
            )

            if debug_mode and processed_count <= 5:
                if (new_min_dg != raw_min_dg) or (new_max_dg != raw_max_dg):
                    logger.info(
                        f"  Raw DG bounds: [{raw_min_dg:.12g}, {raw_max_dg:.12g}]"
                    )
                    logger.info(
                        f"  Rounded DG bounds: [{new_min_dg:.12g}, {new_max_dg:.12g}]"
                    )

            # Ensure thermo attribute exists
            if not hasattr(rxn, "thermo") or rxn.thermo is None:
                rxn.thermo = {}

            # ALWAYS OVERRIDE - No tightening check! (use rounded values)
            current_min = rxn.thermo.get("fva_dg_actual_min")
            current_max = rxn.thermo.get("fva_dg_actual_max")

            if debug_mode and processed_count <= 5:
                logger.info(f"  Current DG bounds: [{current_min}, {current_max}]")
                logger.info(f"  New DG bounds: [{new_min_dg:.6g}, {new_max_dg:.6g}]")

            # COMPLETE OVERRIDE - Always apply new bounds (rounded)
            rxn.thermo["fva_dg_actual_min"] = new_min_dg
            rxn.thermo["fva_dg_actual_max"] = new_max_dg

            stats["variables_updated"] += 1
            if debug_mode:
                logger.info(
                    f"Updated DG actual bounds for {rxn_id}: [{new_min_dg:.6g}, {new_max_dg:.6g}] (OVERRIDE)"
                )

        except Exception as e:
            stats["variables_skipped"] += 1
            logger.error(f"Error processing DG variable '{var_id}': {e}")
            logger.error(f"Row data: {row.to_dict()}")
            logger.error(f"Traceback: {traceback.format_exc()}")

    # Mark that solver problem needs rebuilding if any DG bounds changed
    if stats["variables_updated"] > 0:
        model._solver_problem_dirty = True
        if debug_mode:
            logger.info("Marked solver problem as dirty due to DG bound changes")

    if debug_mode:
        logger.info(f"DG actual VVA application completed: {stats}")

    return stats


def _apply_dg_std_variability_results(
    model: "BaseMetabolicModel",
    vva_results: pd.DataFrame,
    tolerance: float,
    missing_variable_action: str,
    submodel_mode: bool,
    debug_mode: bool = False,
) -> Dict[str, int]:
    """
    Reject unsupported DGSTD interval writeback without mutating the model.

    ``dG_prime_o_r_unc`` is a standard deviation, not an interval halfwidth.
    Even dividing a halfwidth by the builder's confidence factor would
    replace source estimates and, for correlated uncertainty, move the
    ``CC_DGSTD`` equality's mean while retaining the old shared basis.
    Safe interval tightening needs separate bound storage that preserves
    those inputs and participates in dependent DG/Big-M construction.
    """
    from stoika.core.thermo_model import ThermoModel

    if not isinstance(model, ThermoModel):
        error_msg = f"Standard Gibbs energy VVA requires ThermoModel, got {type(model).__name__}"
        logger.error(error_msg)
        raise ValueError(error_msg)

    error_msg = (
        "Standard-Gibbs (dg_std) variability writeback is unsupported: "
        "a DGSTD interval cannot safely replace the thermodynamic mean and "
        "standard deviation, especially with shared uncertainty. No model "
        "data were changed. Keep the results for analysis; a bound-only "
        "writeback contract preserving units, confidence scaling and shared "
        "couplings is not yet implemented."
    )
    raise NotImplementedError(error_msg)


def _handle_missing_variable(
    var_id: str,
    missing_variable_action: str,
    submodel_mode: bool,
    variable_entity_type: str,
    debug_mode: bool = False,
) -> None:
    """Handle missing variables according to the specified action."""
    from stoika.utils.exceptions import ModelError

    if debug_mode:
        logger.debug(
            f"Missing {variable_entity_type} '{var_id}' - action: {missing_variable_action}"
        )

    if missing_variable_action == "skip":
        return
    elif missing_variable_action == "warn":
        if submodel_mode:
            logger.debug(
                f"Submodel missing {variable_entity_type} '{var_id}' from VVA results (expected)"
            )
        else:
            logger.warning(
                f"{variable_entity_type.title()} '{var_id}' from VVA results not found in model"
            )
    elif missing_variable_action == "error":
        error_msg = f"{variable_entity_type.title()} '{var_id}' from VVA results not found in model"
        logger.error(error_msg)
        raise ModelError(error_msg)
    else:
        error_msg = f"Invalid missing_variable_action: {missing_variable_action}"
        logger.error(error_msg)
        raise ValueError(error_msg)


# Enhanced convenience functions with debug support
def apply_flux_vva_results(
    model: "BaseMetabolicModel",
    flux_results: pd.DataFrame,
    debug_mode: bool = False,
    **kwargs,
) -> Dict[str, int]:
    """Convenience function for applying flux VVA results with enhanced debugging."""
    return apply_variability_results(
        model, flux_results, variable_type="flux", debug_mode=debug_mode, **kwargs
    )


def apply_concentration_vva_results(
    model: "ThermoModel",
    concentration_results: pd.DataFrame,
    debug_mode: bool = False,
    **kwargs,
) -> Dict[str, int]:
    """Convenience function for applying log concentration VVA results with enhanced debugging."""
    return apply_variability_results(
        model,
        concentration_results,
        variable_type="log_concentration",
        debug_mode=debug_mode,
        **kwargs,
    )


def apply_gibbs_vva_results(
    model: "ThermoModel",
    gibbs_results: pd.DataFrame,
    debug_mode: bool = False,
    **kwargs,
) -> Dict[str, int]:
    """Convenience function for applying Gibbs energy VVA results with enhanced debugging."""
    return apply_variability_results(
        model, gibbs_results, variable_type="dg_actual", debug_mode=debug_mode, **kwargs
    )


def apply_submodel_vva_results(
    model: "BaseMetabolicModel",
    vva_results: pd.DataFrame,
    variable_type: Literal["flux", "log_concentration", "dg_actual", "dg_std"] = "flux",
    debug_mode: bool = False,
    **kwargs,
) -> Dict[str, int]:
    """Convenience function for applying VVA results to submodels with enhanced debugging."""
    return apply_variability_results(
        model,
        vva_results,
        variable_type=variable_type,
        missing_variable_action="skip",
        submodel_mode=True,
        debug_mode=debug_mode,
        **kwargs,
    )


# Diagnostic functions
def diagnose_vva_storage(model: "BaseMetabolicModel") -> Dict[str, int]:
    """Debug function to check if VVA data is stored in the model."""
    print("=== VVA Storage Diagnosis ===")

    # Check metabolites for LC bounds
    met_with_vva = 0
    met_vva_examples = []
    for met in model.metabolites:
        if hasattr(met, "thermo") and met.thermo:
            vva_keys = [k for k in met.thermo.keys() if k.startswith("fva_")]
            if vva_keys:
                met_with_vva += 1
                if len(met_vva_examples) < 3:  # Show first 3 examples
                    met_vva_examples.append(f"  {met.id}: {vva_keys}")

    # Check reactions for DG bounds
    rxn_with_vva = 0
    rxn_vva_examples = []
    for rxn in model.reactions:
        if hasattr(rxn, "thermo") and rxn.thermo:
            vva_keys = [k for k in rxn.thermo.keys() if k.startswith("fva_")]
            if vva_keys:
                rxn_with_vva += 1
                if len(rxn_vva_examples) < 3:  # Show first 3 examples
                    rxn_vva_examples.append(f"  {rxn.id}: {vva_keys}")

    print(f"Metabolites with VVA data: {met_with_vva}")
    for example in met_vva_examples:
        print(example)

    print(f"Reactions with VVA data: {rxn_with_vva}")
    for example in rxn_vva_examples:
        print(example)

    print("=========================")

    return {
        "metabolites_with_vva": met_with_vva,
        "reactions_with_vva": rxn_with_vva,
    }


# Additional debugging utilities
def diagnose_vva_application_issue(
    model: "BaseMetabolicModel",
    vva_results: pd.DataFrame,
    variable_type: str,
) -> Dict[str, Any]:
    """
    Diagnose potential issues with VVA application before attempting to apply.

    Returns detailed diagnostic information to help identify problems.
    """
    diagnosis = {
        "model_info": {
            "id": model.id,
            "type": type(model).__name__,
            "num_reactions": len(model.reactions),
            "num_metabolites": len(model.metabolites),
        },
        "vva_info": {
            "shape": vva_results.shape,
            "columns": list(vva_results.columns),
            "index_type": str(type(vva_results.index)),
            "variable_type": variable_type,
        },
        "issues": [],
        "warnings": [],
        "variable_analysis": {},
    }

    # Check DataFrame structure
    if vva_results.empty:
        diagnosis["issues"].append("VVA results DataFrame is empty")
        return diagnosis

    required_columns = {"minimum", "maximum"}
    missing_cols = required_columns - set(vva_results.columns)
    if missing_cols:
        diagnosis["issues"].append(f"Missing required columns: {missing_cols}")

    # Check for NaN values
    nan_count = vva_results.isna().sum().sum()
    if nan_count > 0:
        diagnosis["warnings"].append(f"Found {nan_count} NaN values in results")

    # Variable-specific analysis
    sample_variables = list(vva_results.index[:10])  # First 10 variables
    diagnosis["variable_analysis"]["sample_variables"] = sample_variables

    if variable_type == "flux":
        # Check if variables correspond to reaction IDs
        existing_reactions = []
        missing_reactions = []
        for var_id in sample_variables:
            if str(var_id) in model.reactions:
                existing_reactions.append(var_id)
            else:
                missing_reactions.append(var_id)

        diagnosis["variable_analysis"]["existing_reactions"] = existing_reactions
        diagnosis["variable_analysis"]["missing_reactions"] = missing_reactions

        if len(missing_reactions) == len(sample_variables):
            diagnosis["issues"].append(
                "None of the sample flux variables correspond to model reactions"
            )

    elif variable_type == "log_concentration":
        # Check LC variable format and corresponding metabolites
        valid_lc_vars = []
        invalid_lc_vars = []
        existing_metabolites = []
        missing_metabolites = []

        for var_id in sample_variables:
            var_str = str(var_id)
            met_match = re.match(r"LC_(.+)", var_str)
            if met_match:
                valid_lc_vars.append(var_id)
                met_id = met_match.group(1)
                if met_id in model.metabolites:
                    existing_metabolites.append(met_id)
                else:
                    missing_metabolites.append(met_id)
            else:
                invalid_lc_vars.append(var_id)

        diagnosis["variable_analysis"]["valid_lc_format"] = valid_lc_vars
        diagnosis["variable_analysis"]["invalid_lc_format"] = invalid_lc_vars
        diagnosis["variable_analysis"]["existing_metabolites"] = existing_metabolites
        diagnosis["variable_analysis"]["missing_metabolites"] = missing_metabolites

        if invalid_lc_vars:
            diagnosis["issues"].append(f"Invalid LC variable format: {invalid_lc_vars}")
        if len(missing_metabolites) == len(valid_lc_vars):
            diagnosis["issues"].append(
                "None of the LC variables correspond to model metabolites"
            )

    elif variable_type in ["dg_actual", "dg_std"]:
        # Check DG variable format and corresponding reactions
        prefix = "DG_" if variable_type == "dg_actual" else "DGSTD_"
        pattern = rf"{re.escape(prefix)}(.+)"

        valid_dg_vars = []
        invalid_dg_vars = []
        existing_reactions = []
        missing_reactions = []

        for var_id in sample_variables:
            var_str = str(var_id)
            rxn_match = re.match(pattern, var_str)
            if rxn_match:
                valid_dg_vars.append(var_id)
                rxn_id = rxn_match.group(1)
                if rxn_id in model.reactions:
                    existing_reactions.append(rxn_id)
                else:
                    missing_reactions.append(rxn_id)
            else:
                invalid_dg_vars.append(var_id)

        diagnosis["variable_analysis"]["valid_dg_format"] = valid_dg_vars
        diagnosis["variable_analysis"]["invalid_dg_format"] = invalid_dg_vars
        diagnosis["variable_analysis"]["existing_reactions"] = existing_reactions
        diagnosis["variable_analysis"]["missing_reactions"] = missing_reactions

        if invalid_dg_vars:
            diagnosis["issues"].append(
                f"Invalid {variable_type} variable format: {invalid_dg_vars}"
            )
        if len(missing_reactions) == len(valid_dg_vars):
            diagnosis["issues"].append(
                f"None of the {variable_type} variables correspond to model reactions"
            )

    # Check for invalid bounds
    if "minimum" in vva_results.columns and "maximum" in vva_results.columns:
        invalid_bounds = vva_results[vva_results["minimum"] > vva_results["maximum"]]
        if not invalid_bounds.empty:
            diagnosis["warnings"].append(
                f"Found {len(invalid_bounds)} variables with min > max"
            )
            diagnosis["variable_analysis"]["invalid_bounds_sample"] = list(
                invalid_bounds.index[:5]
            )

    # Model type compatibility
    from stoika.core.thermo_model import ThermoModel

    if variable_type in ["log_concentration", "dg_actual", "dg_std"]:
        if not isinstance(model, ThermoModel):
            diagnosis["issues"].append(
                f"Variable type '{variable_type}' requires ThermoModel, got {type(model).__name__}"
            )

    return diagnosis


def print_vva_diagnosis(diagnosis: Dict[str, Any]) -> None:
    """Print VVA diagnosis in a readable format."""
    print("=" * 60)
    print("VVA APPLICATION DIAGNOSIS")
    print("=" * 60)

    # Model info
    model_info = diagnosis["model_info"]
    print(f"Model: {model_info['id']} ({model_info['type']})")
    print(f"  Reactions: {model_info['num_reactions']}")
    print(f"  Metabolites: {model_info['num_metabolites']}")

    # VVA info
    vva_info = diagnosis["vva_info"]
    print(
        f"VVA Results: {vva_info['shape'][0]} variables x {vva_info['shape'][1]} columns"
    )
    print(f"  Variable Type: {vva_info['variable_type']}")
    print(f"  Columns: {vva_info['columns']}")

    # Issues
    if diagnosis["issues"]:
        print("\nISSUES:")
        for issue in diagnosis["issues"]:
            print(f"  ❌ {issue}")

    # Warnings
    if diagnosis["warnings"]:
        print("\nWARNINGS:")
        for warning in diagnosis["warnings"]:
            print(f"  ⚠️  {warning}")

    # Variable analysis
    var_analysis = diagnosis["variable_analysis"]
    if var_analysis:
        print("\nVARIABLE ANALYSIS:")
        for key, value in var_analysis.items():
            if isinstance(value, list) and len(value) <= 10:
                print(f"  {key}: {value}")
            elif isinstance(value, list):
                print(f"  {key}: {value[:5]}... ({len(value)} total)")
            else:
                print(f"  {key}: {value}")

    print("=" * 60)
