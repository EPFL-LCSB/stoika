# src/stoika/analysis/iis/analyzer.py
"""
Domain-specific analysis of IIS conflicts (Medium, TFA, Safety, Mass Balance).
Interprets raw constraints into biological insights with bound information.
"""

import logging
import re
from typing import Any, Optional

logger = logging.getLogger(__name__)


def analyze_iis_content(
    iis_info: dict[str, Any], problem: Optional["Any"] = None
) -> None:
    """
    Main orchestrator for analyzing extracted IIS data.
    """
    try:
        # Create lookup maps for fast access to problem objects if provided
        var_map = {v.name: v for v in problem.variables} if problem else {}
        constr_map = {c.name: c for c in problem.constraints} if problem else {}

        # Context object to pass down
        ctx = {"var_map": var_map, "constr_map": constr_map}

        # 1. General Classification
        _classify_all_constraints(iis_info)
        _identify_involved_metabolites(iis_info)

        # 2. Domain-Specific Analyses
        _analyze_tfa_conflicts(iis_info, ctx)
        _analyze_medium_conflicts(iis_info, ctx)
        _analyze_mccormick_conflicts(iis_info)
        _analyze_mass_balance_conflicts(iis_info)

        # 3. Synthesis
        _generate_actionable_recommendations(iis_info)

        # 4. Cleanup
        if "limiting_metabolites" in iis_info:
            iis_info["limiting_metabolites"] = sorted(
                list(set(iis_info["limiting_metabolites"]))
            )

    except Exception as e:
        logger.error(f"Error during IIS content analysis: {e}", exc_info=True)
        iis_info["analysis_error"] = str(e)


def _get_bound_info(name: str, ctx: dict) -> str:
    """Helper to fetch formatted bounds for a variable or constraint."""
    # Check variables
    if name in ctx["var_map"]:
        obj = ctx["var_map"][name]
        return f"[{obj.lb:.4g}, {obj.ub:.4g}]"

    # Check constraints
    if name in ctx["constr_map"]:
        obj = ctx["constr_map"][name]
        # Equality
        if abs(obj.lb - obj.ub) < 1e-9:
            return f"== {obj.lb:.4g}"
        return f"[{obj.lb:.4g}, {obj.ub:.4g}]"

    # If name implies a specific bound conflict (e.g. varname_LB)
    base_name = name.replace("_LB", "").replace("_UB", "")
    if base_name in ctx["var_map"]:
        obj = ctx["var_map"][base_name]
        if "_LB" in name:
            return f"LB = {obj.lb:.4g}"
        if "_UB" in name:
            return f"UB = {obj.ub:.4g}"

    return "Unknown Bounds"


def _classify_all_constraints(iis_info: dict[str, Any]) -> None:
    stats: dict[str, int] = {}
    for c_name in iis_info.get("iis_constraints", []):
        c_type = _classify_constraint_type(c_name)
        stats[c_type] = stats.get(c_type, 0) + 1
    iis_info["constraint_categories"] = stats


def _classify_constraint_type(name: str) -> str:
    name_lower = name.lower()
    if "net_flux_def" in name_lower:
        return "tfa_net_flux_definition"
    if "fu_coupling" in name_lower:
        return "tfa_forward_coupling"
    if "bu_coupling" in name_lower:
        return "tfa_backward_coupling"
    if "mass_balance" in name_lower:
        return "mass_balance"
    if re.search(r"(?:^|_)lc_", name_lower) or "log_conc" in name_lower:
        return "tfa_log_concentration"
    if "delta_g" in name_lower or "dg_" in name_lower:
        return "tfa_thermodynamics"
    if "biomass" in name_lower:
        return "biomass_requirement"
    if "mc_" in name_lower:
        return "mccormick_relaxation"
    if any(x in name_lower for x in ["osmolality", "ionic", "safe_", "solubility"]):
        return "safety_constraint"
    return "other"


def _identify_involved_metabolites(iis_info: dict[str, Any]) -> None:
    limiting = set()
    for c_name in iis_info.get("iis_constraints", []):
        met = _extract_metabolite_from_string(c_name)
        if met:
            limiting.add(met)
    for v_name in iis_info.get("iis_variables", []):
        met = _extract_metabolite_from_string(v_name)
        if met:
            limiting.add(met)
    iis_info["limiting_metabolites"] = list(limiting)


def _analyze_tfa_conflicts(iis_info: dict[str, Any], ctx: dict) -> None:
    tfa_conflicts = []
    constraints = iis_info.get("iis_constraints", [])
    variables = iis_info.get("iis_variables", [])

    # 1. Coupling
    coupling_constrs = [
        c for c in constraints if any(x in c.lower() for x in ["coupling", "net_flux"])
    ]
    for c in coupling_constrs:
        rxn_id = _extract_reaction_from_tfa_string(c)
        bounds = _get_bound_info(c, ctx)
        tfa_conflicts.append(
            {
                "type": "directionality",
                "constraint": c,
                "reaction": rxn_id,
                "bounds": bounds,
                "detail": "Thermodynamics vs. Biomass directionality conflict.",
            }
        )

    # 2. Log-Concentration Bounds
    lc_vars = [v for v in variables if "LC_" in v or "lc_" in v.lower()]
    for v in lc_vars:
        met_id = _extract_metabolite_from_string(v)
        bounds = _get_bound_info(v, ctx)
        tfa_conflicts.append(
            {
                "type": "concentration_bound",
                "variable": v,
                "metabolite": met_id,
                "bounds": bounds,
                "detail": f"Concentration bound {bounds} cannot be satisfied.",
            }
        )

    iis_info["tfa_conflicts"] = tfa_conflicts


def _analyze_medium_conflicts(iis_info: dict[str, Any], ctx: dict) -> None:
    """Analyzes conflicts related to media composition, solubility, and safety."""
    medium_insights = {
        "solubility_issues": [],
        "safety_violations": [],
        "concentration_issues": [],
    }

    constraints = iis_info.get("iis_constraints", [])
    variables = iis_info.get("iis_variables", [])
    metabolites = iis_info.get("limiting_metabolites", [])

    # 1. Solubility Checks (Precipitation)
    SOLUBILITY_PAIRS = {
        ("ca2", "pi"): "Calcium Phosphate precipitation",
        ("mg2", "pi"): "Magnesium Phosphate precipitation",
        ("ca2", "so4"): "Calcium Sulfate precipitation",
        ("fe2", "pi"): "Iron Phosphate precipitation",
    }

    for (m1, m2), issue in SOLUBILITY_PAIRS.items():
        if m1 in metabolites and m2 in metabolites:
            medium_insights["solubility_issues"].append(
                {
                    "pair": (m1, m2),
                    "issue": issue,
                    "recommendation": f"Reduce {m1} or {m2}, or check pH/chelators.",
                }
            )

    # 2. Safety Constraints
    safety_constrs = [
        c for c in constraints if _classify_constraint_type(c) == "safety_constraint"
    ]
    for c in safety_constrs:
        c_lower = c.lower()
        violation_type = "Unknown Safety Issue"
        if "osmolality" in c_lower:
            violation_type = "Osmolality Limit Exceeded (>350 mOsm)"
        elif "ionic" in c_lower:
            violation_type = "Ionic Strength Too High"

        medium_insights["safety_violations"].append(
            {"constraint": c, "issue": violation_type}
        )

    # 3. Concentration Variables (C_ vars)
    conc_vars = [v for v in variables if v.startswith("C_")]
    for v in conc_vars:
        met = _extract_metabolite_from_string(v)
        bounds = _get_bound_info(v, ctx)
        bound_type = "Lower Bound" if "_LB" in v else "Upper Bound"
        medium_insights["concentration_issues"].append(
            {
                "variable": v,
                "metabolite": met,
                "bounds": bounds,
                "issue": f"{bound_type} conflict",
                "detail": f"Solver cannot satisfy {bound_type} {bounds}.",
            }
        )

    iis_info["medium_insights"] = medium_insights


def _analyze_mccormick_conflicts(iis_info: dict[str, Any]) -> None:
    """Analyze McCormick relaxation-related conflicts (bilinear terms)."""
    mc_conflicts = []
    constraints = iis_info.get("iis_constraints", [])

    mc_constrs = [
        c for c in constraints if c.startswith("mc_") or "mccormick" in c.lower()
    ]

    for c in mc_constrs:
        # Heuristic to guess what kind of bilinear term
        term_type = "General Bilinear"
        if "alpha" in c and "n" in c:
            term_type = "Mixing (Alpha * n)"
        elif "oma" in c and "m" in c:
            term_type = "Mixing ((1-Alpha) * m)"

        mc_conflicts.append(
            {
                "constraint": c,
                "term_type": term_type,
                "issue": "Relaxation too tight",
                "recommendation": "Check concentration factor bounds (n, m) or mixing ratio (alpha).",
            }
        )

    iis_info["mccormick_conflicts"] = mc_conflicts


def _analyze_mass_balance_conflicts(iis_info: dict[str, Any]) -> None:
    mb_conflicts = []
    constraints = iis_info.get("iis_constraints", [])
    mb_constrs = [c for c in constraints if "mass_balance" in c.lower()]

    # If a significant % of IIS is mass balance, it's likely a global failure
    if len(mb_constrs) > 5 and len(mb_constrs) > 0.5 * len(constraints):
        iis_info["primary_failure_mode"] = (
            "Systemic Mass Balance Failure (Check Biomass equation)"
        )

    for c in mb_constrs:
        met = _extract_metabolite_from_string(c)
        mb_conflicts.append(
            {"constraint": c, "metabolite": met, "issue": "Mass balance violation"}
        )
    iis_info["mass_balance_conflicts"] = mb_conflicts


def _generate_actionable_recommendations(iis_info: dict[str, Any]) -> None:
    recs = []

    # TFA Recommendations
    if iis_info.get("tfa_conflicts"):
        recs.append(
            {
                "priority": "High",
                "area": "Thermodynamics",
                "text": "Check DeltaG values and directionality for highlighted reactions.",
            }
        )

    # Safety Recommendations
    safety_violations = iis_info.get("medium_insights", {}).get("safety_violations", [])
    if safety_violations:
        recs.append(
            {
                "priority": "Critical",
                "area": "Safety/Toxicity",
                "text": "Osmolality or Ionic strength limits exceeded.",
            }
        )

    # Solubility Recommendations
    sol_issues = iis_info.get("medium_insights", {}).get("solubility_issues", [])
    if sol_issues:
        recs.append(
            {
                "priority": "Medium",
                "area": "Solubility",
                "text": "Precipitation risks detected (e.g., Ca+Pi).",
            }
        )

    iis_info["actionable_recommendations"] = recs


def _extract_metabolite_from_string(name: str) -> str | None:
    """Extract metabolite name, handling ModelSEED (s_1234) and BiGG styles."""
    try:
        name_lower = name.lower()

        # 1. Standard prefixes
        match = re.search(
            r"(?:mass_balance_|c_|q_|r_|lc_)ex_([a-z0-9_]+)_e", name_lower
        )
        if match:
            return match.group(1).replace("_l", "")

        # 2. ModelSEED style simple variables (LC_s_0557, C_s_0557)
        match_seed = re.search(r"(?:lc_|c_)(s_\d+)(?:_|$)", name_lower)
        if match_seed:
            return match_seed.group(1)

        # 3. Mass balance
        match_mb = re.search(r"mass_balance_([a-z0-9_]+)_[ce]", name_lower)
        if match_mb:
            return match_mb.group(1)

        # 4. Fallback common names
        common = ["glc", "gln", "nh4", "lac", "pi", "so4", "ca2", "mg2", "o2"]
        for m in common:
            if f"_{m}_" in name_lower or name_lower.endswith(f"_{m}"):
                return m

        return None
    except Exception:
        return None


def _extract_reaction_from_tfa_string(name: str) -> str:
    base = name.replace("_LB", "").replace("_UB", "")
    prefixes = ["NET_FLUX_DEF_", "V_FU_COUPLING_", "V_BU_COUPLING_"]
    for pre in prefixes:
        if pre in base:
            return base.split(pre)[-1]
    return base
