from __future__ import annotations

from typing import Any

from .analyzer import analyze_iis_content
from .extractor import (
    perform_heuristic_iis_analysis,
    try_cplex_iis_extraction,
    try_gurobi_iis_extraction,
)
from .printer import print_enhanced_iis_diagnostics


def _pick_primary_conflict_type(iis_info: dict[str, Any]) -> str | None:
    if iis_info.get("primary_failure_mode"):
        return str(iis_info["primary_failure_mode"])

    categories = iis_info.get("constraint_categories", {}) or {}
    if not categories:
        return None
    return str(max(categories.items(), key=lambda item: int(item[1]))[0])


def _attach_medium_insights(iis_info: dict[str, Any]) -> None:
    """
    Backward-compatible summary expected by medium-optimizer scripts.

    The new analysis package stores structured fields directly on `iis_info`.
    Older medium-optimizer consumers still expect a nested
    `medium_optimization_insights` payload. Populate it here so all callers
    consume the same analysis backend.
    """
    medium_insights = iis_info.get("medium_insights", {}) or {}
    iis_info["medium_optimization_insights"] = {
        "primary_conflict_type": _pick_primary_conflict_type(iis_info),
        "limiting_metabolites": iis_info.get("limiting_metabolites", []) or [],
        "constraint_categories": iis_info.get("constraint_categories", {}) or {},
        "solubility_conflicts": medium_insights.get("solubility_issues", []) or [],
        "concentration_factor_issues": (
            medium_insights.get("concentration_issues", []) or []
        ),
        "mccormick_relaxation_conflicts": (
            iis_info.get("mccormick_conflicts", []) or []
        ),
        "safety_constraint_violations": (
            medium_insights.get("safety_violations", []) or []
        ),
        "actionable_recommendations": (
            iis_info.get("actionable_recommendations", []) or []
        ),
    }


def extract_iis_info(solver, problem):
    """
    Main entry point that tries all extraction methods and runs analysis.
    """
    iis_info = {
        "extraction_successful": False,
        "iis_constraints": [],
        "iis_variables": [],
        # ... init other keys ...
    }

    # 1. Extraction
    native_success = try_gurobi_iis_extraction(solver, iis_info) or try_cplex_iis_extraction(
        solver, iis_info
    )

    # 2. Analysis (if successful)
    if iis_info["extraction_successful"]:
        analyze_iis_content(iis_info, problem)
        _attach_medium_insights(iis_info)
    elif problem is not None:
        # Best-effort heuristic categorization even when the native IIS API is
        # unavailable; keep extraction_successful=False but expose structured
        # fields so callers can still inspect approximate causes.
        perform_heuristic_iis_analysis(problem, iis_info)
        _attach_medium_insights(iis_info)
        iis_info["heuristic_analysis_performed"] = True
        iis_info["native_extraction_successful"] = bool(native_success)

    return iis_info
