# File: src/stoika/analysis/variability_analysis/utils.py
"""
Utility functions and type definitions for Variable Variability Analysis.
"""

import logging
import time
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal, Union

import pandas as pd
import psutil

if TYPE_CHECKING:
    from stoika.core.base_metabolic_model import BaseMetabolicModel
    from stoika.core.metabolite import StoikaMetabolite
    from stoika.core.reaction import StoikaReaction
    from stoika.core.thermo_model import ThermoModel

logger = logging.getLogger(__name__)

# Type definitions for variable types
VariableType = Literal["flux", "log_concentration", "dg_actual", "dg_std", "custom"]
VariableTarget = Union[str, "StoikaReaction", "StoikaMetabolite"]


def get_model_complexity_metrics(thermo_model: "ThermoModel") -> dict[str, int]:
    """Get comprehensive model complexity metrics for better resource estimation"""
    metrics = {
        "num_reactions": len(thermo_model.reactions),
        "num_metabolites": len(thermo_model.metabolites),
        "num_variables": 0,
        "num_constraints": 0,
    }

    # Try to get more detailed metrics if available
    try:
        if hasattr(thermo_model, "variables"):
            metrics["num_variables"] = len(thermo_model.variables)
        if hasattr(thermo_model, "constraints"):
            metrics["num_constraints"] = len(thermo_model.constraints)
        if hasattr(thermo_model, "thermo_variables"):
            metrics["num_thermo_variables"] = len(thermo_model.thermo_variables)
    except Exception as e:
        logger.debug(f"Could not get detailed model metrics: {e}")

    return metrics


def choose_optimal_model_format(num_variables: int, num_constraints: int) -> str:
    """Choose the model serialisation format used by parallel-worker child
    processes that read the MILP from disk.

    Always returns ``"lp"``.

    Why not MPS? MPS format has an 8-character variable-name limit in
    "fixed" mode; Gurobi's writer is supposed to auto-fall-back to "free
    MPS" when names exceed that limit, but in practice (Gurobi 12 / TFBA
    models with NU_/FU_/BU_/LC_ prefixes plus multi-char reaction IDs)
    the writer silently truncates and renames colliding variables to
    placeholder names like ``C0(2)``, ``B5026(2)``, etc. After such a
    write, child workers reading the MPS file see only the placeholder
    names, and any subsequent ``set_objective_from_dict`` keyed by the
    original names (e.g. ``NU_ALATA_L``, ``NU_ALATA_D2``, ``NU_ALATA_L2``
    all sharing the 8-char prefix ``NU_ALATA``) raises
    ``Variable 'NU_X' not found in model for objective`` and the
    parallel-scan chunk dies. This is the failure mode that bricked
    *R. ferrireducens* MIN scans in the first community_remind_uranium
    run (every chunk failed identically with NU_ALATA_L not found).
    LP format has no name-length limit and round-trips names exactly,
    so MIN-scan / VVA workers always read the same names the master
    process wrote.

    The MPS speed advantage on small models is negligible compared to
    the cost of a silently broken parallel scan; LP is the safe choice
    for both workflows that call this function (persistent_variable_scan
    Phase-1 chunk workers and VVA flux/dG-prime workers).

    Parameters retained for signature stability with prior callers.
    """
    logger.debug(
        f"Using LP format ({num_variables} vars, {num_constraints} "
        "constraints); MPS fixed-format truncates long names to 8 chars "
        "and silently mangles them — see function docstring."
    )
    return "lp"


def calculate_optimal_processes(
    num_tasks: int,
    model_complexity: dict[str, int],
    memory_limit_gb: float | None = None,
    min_memory_per_task_gb: float = 0.1,
    max_memory_per_task_gb: float = 4.0,
) -> int:
    """Dynamically determine optimal process count based on task complexity and available resources."""
    import os

    cpu_count = os.cpu_count() or 1
    memory_info = psutil.virtual_memory()
    available_memory_gb = memory_info.available / (1024**3)

    # Auto-detect memory limit if not specified (use 75% of available, min 4GB)
    if memory_limit_gb is None:
        memory_limit_gb = max(4.0, available_memory_gb * 0.75)

    # Estimate memory per task based on model complexity
    complexity_score = (
        model_complexity.get("num_reactions", 0)
        + model_complexity.get("num_metabolites", 0) * 0.5
        + model_complexity.get("num_variables", 0) * 0.1
        + model_complexity.get("num_constraints", 0) * 0.1
    )

    # Scale memory estimation with complexity
    if complexity_score < 500:
        memory_per_task_gb = min_memory_per_task_gb
    elif complexity_score > 15000:  # Very large models
        memory_per_task_gb = min(max_memory_per_task_gb, complexity_score * 0.0003)
    else:
        memory_per_task_gb = min(max_memory_per_task_gb, complexity_score * 0.0002)

    # Calculate process limits
    max_processes_by_memory = max(1, int(memory_limit_gb / memory_per_task_gb))

    # Apply complexity-based recommendations
    if complexity_score < 500:  # Small models
        recommended_by_complexity = min(2, cpu_count // 2)
    elif complexity_score > 15000:  # Very large models
        recommended_by_complexity = min(cpu_count // 2, 6)
    elif complexity_score > 5000:  # Large models
        recommended_by_complexity = min(cpu_count // 2, 8)
    else:  # Medium models
        recommended_by_complexity = cpu_count

    # Final decision: most restrictive constraint wins
    optimal_processes = min(
        recommended_by_complexity,
        max_processes_by_memory,
        num_tasks,
        cpu_count,
    )

    logger.info(
        f"Process calculation: "
        f"CPU_cores={cpu_count}, "
        f"Available_memory={available_memory_gb:.1f}GB, "
        f"Memory_limit={memory_limit_gb:.1f}GB, "
        f"Model_complexity={complexity_score:.0f}, "
        f"Memory_per_task={memory_per_task_gb:.2f}GB, "
        f"Final_processes={optimal_processes}"
    )

    return optimal_processes


def analyze_vva_results(
    vva_df: pd.DataFrame, variable_type: VariableType, tolerance: float = 1e-6
) -> dict[str, Any]:
    """
    Analyze VVA results to identify key characteristics for different variable types.

    Args:
        vva_df: DataFrame with VVA results
        variable_type: Type of variables analyzed
        tolerance: Numerical tolerance for analysis

    Returns:
        Dictionary with analysis results specific to the variable type
    """
    if vva_df.empty:
        return {"error": "Empty VVA results"}

    valid_results = vva_df.dropna()
    ranges = (valid_results["maximum"] - valid_results["minimum"]).abs()

    base_analysis = {
        "variable_type": variable_type,
        "total_variables": len(vva_df),
        "valid_results": len(valid_results),
        "range_statistics": {
            "mean_range": ranges.mean(),
            "median_range": ranges.median(),
            "max_range": ranges.max(),
            "min_range": ranges.min(),
        },
    }

    if variable_type == "flux":
        # Traditional FVA analysis
        blocked_reactions = valid_results[
            (valid_results["minimum"].abs() < tolerance)
            & (valid_results["maximum"].abs() < tolerance)
        ].index.tolist()

        irreversible_forward = valid_results[
            (valid_results["minimum"] >= -tolerance)
            & (valid_results["maximum"] > tolerance)
        ].index.tolist()

        irreversible_backward = valid_results[
            (valid_results["minimum"] < -tolerance)
            & (valid_results["maximum"] <= tolerance)
        ].index.tolist()

        reversible_reactions = valid_results[
            (valid_results["minimum"] < -tolerance)
            & (valid_results["maximum"] > tolerance)
        ].index.tolist()

        base_analysis.update(
            {
                "blocked_reactions": {
                    "count": len(blocked_reactions),
                    "variables": blocked_reactions,
                },
                "irreversible_forward": {
                    "count": len(irreversible_forward),
                    "variables": irreversible_forward,
                },
                "irreversible_backward": {
                    "count": len(irreversible_backward),
                    "variables": irreversible_backward,
                },
                "reversible_reactions": {
                    "count": len(reversible_reactions),
                    "variables": reversible_reactions,
                },
            }
        )

    elif variable_type == "log_concentration":
        # Concentration-specific analysis
        very_low_conc = valid_results[
            valid_results["maximum"] < -5
        ].index.tolist()  # < 10^-5 M
        very_high_conc = valid_results[
            valid_results["minimum"] > -1
        ].index.tolist()  # > 0.1 M
        narrow_range = valid_results[ranges < 1].index.tolist()  # < 1 log unit range
        wide_range = valid_results[ranges > 3].index.tolist()  # > 3 log units range

        base_analysis.update(
            {
                "very_low_concentration": {
                    "count": len(very_low_conc),
                    "variables": very_low_conc,
                },
                "very_high_concentration": {
                    "count": len(very_high_conc),
                    "variables": very_high_conc,
                },
                "narrow_concentration_range": {
                    "count": len(narrow_range),
                    "variables": narrow_range,
                },
                "wide_concentration_range": {
                    "count": len(wide_range),
                    "variables": wide_range,
                },
            }
        )

    elif variable_type == "dg_actual":
        # Gibbs energy-specific analysis
        highly_favorable = valid_results[
            valid_results["maximum"] < -10
        ].index.tolist()  # ΔG < -10 kJ/mol
        highly_unfavorable = valid_results[
            valid_results["minimum"] > 10
        ].index.tolist()  # ΔG > 10 kJ/mol
        near_equilibrium = valid_results[
            (valid_results["minimum"] < 5) & (valid_results["maximum"] > -5)
        ].index.tolist()  # -5 < ΔG < 5 kJ/mol

        base_analysis.update(
            {
                "highly_favorable": {
                    "count": len(highly_favorable),
                    "variables": highly_favorable,
                },
                "highly_unfavorable": {
                    "count": len(highly_unfavorable),
                    "variables": highly_unfavorable,
                },
                "near_equilibrium": {
                    "count": len(near_equilibrium),
                    "variables": near_equilibrium,
                },
            }
        )

    elif variable_type == "dg_std":
        # Standard Gibbs energy-specific analysis
        highly_favorable_std = valid_results[
            valid_results["maximum"] < -50
        ].index.tolist()  # ΔG° < -50 kJ/mol
        highly_unfavorable_std = valid_results[
            valid_results["minimum"] > 50
        ].index.tolist()  # ΔG° > 50 kJ/mol
        moderate_range_std = valid_results[
            (valid_results["minimum"] < 25) & (valid_results["maximum"] > -25)
        ].index.tolist()  # -25 < ΔG° < 25 kJ/mol

        base_analysis.update(
            {
                "highly_favorable_std": {
                    "count": len(highly_favorable_std),
                    "variables": highly_favorable_std,
                },
                "highly_unfavorable_std": {
                    "count": len(highly_unfavorable_std),
                    "variables": highly_unfavorable_std,
                },
                "moderate_range_std": {
                    "count": len(moderate_range_std),
                    "variables": moderate_range_std,
                },
            }
        )

    return base_analysis


def export_vva_results(
    vva_df: pd.DataFrame,
    variable_type: VariableType,
    output_path: Path,
    include_analysis: bool = True,
    format: str = "csv",
) -> None:
    """
    Export VVA results to file with optional analysis.

    Args:
        vva_df: VVA results DataFrame
        variable_type: Type of variables analyzed
        output_path: Path to save results
        include_analysis: Whether to include analysis summary
        format: Output format ("csv", "excel", "json")
    """
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    if format.lower() == "csv":
        vva_df.to_csv(output_path)
        logger.info(f"Exported VVA results to {output_path}")

        if include_analysis:
            analysis = analyze_vva_results(vva_df, variable_type)
            analysis_path = output_path.with_suffix(".analysis.json")

            import json

            with open(analysis_path, "w") as f:
                json.dump(analysis, f, indent=2, default=str)
            logger.info(f"Exported VVA analysis to {analysis_path}")

    elif format.lower() == "excel":
        with pd.ExcelWriter(output_path, engine="openpyxl") as writer:
            vva_df.to_excel(writer, sheet_name="VVA_Results")

            if include_analysis:
                analysis = analyze_vva_results(vva_df, variable_type)
                analysis_df = pd.DataFrame([analysis])
                analysis_df.to_excel(writer, sheet_name="Analysis", index=False)

        logger.info(f"Exported VVA results to {output_path}")

    elif format.lower() == "json":
        result_dict = {
            "vva_results": vva_df.to_dict(orient="index"),
            "metadata": {
                "variable_type": variable_type,
                "num_variables": len(vva_df),
                "export_time": time.time(),
            },
        }

        if include_analysis:
            result_dict["analysis"] = analyze_vva_results(vva_df, variable_type)

        import json

        with open(output_path, "w") as f:
            json.dump(result_dict, f, indent=2, default=str)

        logger.info(f"Exported VVA results to {output_path}")

    else:
        raise ValueError(
            f"Unsupported format: {format}. Use 'csv', 'excel', or 'json'."
        )


def run_vva_with_profiling(
    thermo_model: "ThermoModel",
    variable_type: VariableType = "flux",
    targets: list[VariableTarget] | None = None,
    fraction_of_optimum: float = 1.0,
    processes: int | None = None,
    enable_cache: bool = True,
    detailed_logging: bool = True,
    **kwargs,
) -> dict[str, Any]:
    """
    Run VVA with comprehensive profiling and performance monitoring.

    Args:
        thermo_model: The model to analyze
        variable_type: Type of variables to analyze
        targets: Variables to analyze (None = all)
        fraction_of_optimum: Fraction of optimal objective value
        processes: Number of processes (None = auto-detect)
        enable_cache: Whether to use caching
        detailed_logging: Whether to enable detailed performance logging
        **kwargs: Additional arguments for variable_variability_analysis

    Returns:
        Dictionary containing VVA results and performance metrics
    """
    from .sessions import VVASession

    if detailed_logging:
        # Temporarily increase logging level
        original_level = logger.level
        logger.setLevel(logging.INFO)

    start_time = time.time()
    memory_start = psutil.virtual_memory().used / (1024**3)

    # Performance tracking
    performance_metrics = {
        "start_time": start_time,
        "memory_start_gb": memory_start,
        "model_complexity": get_model_complexity_metrics(thermo_model),
        "variable_type": variable_type,
    }

    try:
        with VVASession(
            thermo_model,
            enable_cache=enable_cache,
        ) as session:
            # Progress tracking with performance monitoring
            progress_times = []

            def profiling_progress_callback(fraction: float):
                current_time = time.time()
                elapsed = current_time - start_time
                memory_current = psutil.virtual_memory().used / (1024**3)

                progress_times.append(
                    {
                        "fraction": fraction,
                        "elapsed_time": elapsed,
                        "memory_usage_gb": memory_current,
                    }
                )

                if detailed_logging and fraction in [0.1, 0.25, 0.5, 0.75, 0.9, 1.0]:
                    eta = elapsed / fraction if fraction > 0 else 0
                    logger.info(
                        f"VVA Profiling: {fraction * 100:.0f}% | "
                        f"Elapsed: {elapsed / 60:.1f}min | "
                        f"ETA: {eta / 60:.1f}min | "
                        f"Memory: {memory_current:.1f}GB"
                    )

            # Run VVA with profiling
            results = session.run_vva(
                variable_type=variable_type,
                targets=targets,
                fraction_of_optimum=fraction_of_optimum,
                processes=processes,
                progress_callback=profiling_progress_callback,
                **kwargs,
            )

            # Collect final metrics
            end_time = time.time()
            memory_end = psutil.virtual_memory().used / (1024**3)

            performance_metrics.update(
                {
                    "end_time": end_time,
                    "total_time_minutes": (end_time - start_time) / 60,
                    "memory_end_gb": memory_end,
                    "memory_peak_gb": max(
                        [p["memory_usage_gb"] for p in progress_times] + [memory_end]
                    ),
                    "progress_timeline": progress_times,
                    "num_variables_analyzed": len(results) if not results.empty else 0,
                    "success_rate": (
                        len(results.dropna()) / len(results) if not results.empty else 0
                    ),
                    "session_memory_stats": session.get_memory_usage(),
                }
            )

            if detailed_logging:
                logger.info(
                    f"VVA Profiling Complete | "
                    f"Type: {variable_type} | "
                    f"Time: {performance_metrics['total_time_minutes']:.1f}min | "
                    f"Variables: {performance_metrics['num_variables_analyzed']} | "
                    f"Success: {performance_metrics['success_rate'] * 100:.1f}% | "
                    f"Peak Memory: {performance_metrics['memory_peak_gb']:.1f}GB | "
                )

    except Exception as e:
        logger.error(f"VVA profiling failed: {e}")
        performance_metrics["error"] = str(e)
        results = pd.DataFrame(columns=["minimum", "maximum"])

    finally:
        if detailed_logging:
            logger.setLevel(original_level)

    return {
        "results": results,
        "performance_metrics": performance_metrics,
    }
