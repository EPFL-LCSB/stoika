"""
Console reporting for IIS analysis.
Formats the dictionary output from the extractor and analyzer into
human-readable, actionable insights.
"""

from typing import Any


def print_enhanced_iis_diagnostics(iis_info: dict[str, Any]) -> None:
    """
    Prints a formatted report of the IIS analysis to the console.
    """
    if not iis_info.get("extraction_successful"):
        print("\n❌ IIS EXTRACTION FAILED")
        err = iis_info.get("extraction_error")
        if err:
            print(f"   Error: {err}")
        return

    # --- Header ---
    method = iis_info.get("extraction_method", "unknown")
    n_constrs = len(iis_info.get("iis_constraints", []))
    n_vars = len(iis_info.get("iis_variables", []))

    print(f"\n{'-' * 60}")
    print("🔍 IIS DIAGNOSTIC REPORT")
    print(f"{'-' * 60}")
    print(f"Method: {method}")
    print(f"Scope:  {n_constrs} constraints, {n_vars} variable bounds")

    # --- 1. Actionable Recommendations (High Priority) ---
    recommendations = iis_info.get("actionable_recommendations", [])
    if recommendations:
        print("\n💡 ACTIONABLE RECOMMENDATIONS:")
        for rec in recommendations:
            prio = rec.get("priority", "Medium")
            area = rec.get("area", "General")
            text = rec.get("text", "")

            priority_icon = "🔴" if prio in ["Critical", "High"] else "🟡"
            print(f"  {priority_icon} [{prio}] {area}")
            print(f"     → {text}")

    # --- 2. Thermodynamic & Coupling Conflicts ---
    tfa_conflicts = iis_info.get("tfa_conflicts", [])
    if tfa_conflicts:
        print("\n⚛️  THERMODYNAMIC & COUPLING CONFLICTS:")
        for conf in tfa_conflicts:
            c_type = conf.get("type", "unknown")
            detail = conf.get("detail", "No details available")

            if c_type == "directionality":
                rxn = conf.get("reaction", "Unknown")
                constr = conf.get("constraint", "Unknown")
                print(f"  • Reaction: {rxn}")
                print(f"    Constraint: {constr}")
                if "bounds" in conf:
                    print(f"    Bounds: {conf['bounds']}")
                print(f"    Issue: {detail}")

            elif c_type == "concentration_bound":
                met = conf.get("metabolite", "Unknown")
                var = conf.get("variable", "Unknown")
                print(f"  • Metabolite: {met}")
                print(f"    Variable: {var}")
                if "bounds" in conf:
                    print(f"    Bounds: {conf['bounds']}")
                print(f"    Issue: {detail}")

    # --- 3. Medium & Safety Insights ---
    medium_insights = iis_info.get("medium_insights", {})

    # Safety
    safety = medium_insights.get("safety_violations", [])
    if safety:
        print("\n🚨 SAFETY VIOLATIONS:")
        for item in safety:
            print(f"  • {item.get('issue', 'Unknown Issue')}")
            print(f"    Constraint: {item.get('constraint', 'Unknown')}")

    # Solubility
    solubility = medium_insights.get("solubility_issues", [])
    if solubility:
        print("\n💧 SOLUBILITY ISSUES:")
        for item in solubility:
            pair = item.get("pair", ("?", "?"))
            rec = item.get("recommendation", "")
            print(f"  • Precipitation risk: {pair[0]} + {pair[1]}")
            print(f"    {rec}")

    # Concentration Bounds
    conc_issues = medium_insights.get("concentration_issues", [])
    if conc_issues:
        print("\n🧪 CONCENTRATION BOUND CONFLICTS:")
        for item in conc_issues:
            met = item.get("metabolite", "Unknown")
            issue = item.get("issue", "Unknown")
            detail = item.get("detail", "")
            print(f"  • {met} ({issue})")
            if "bounds" in item:
                print(f"    Bounds: {item['bounds']}")
            print(f"    {detail}")

    # --- 4. McCormick / Relaxation ---
    mc_conflicts = iis_info.get("mccormick_conflicts", [])
    if mc_conflicts:
        print("\n🔧 MCCORMICK RELAXATION ISSUES:")
        for item in mc_conflicts:
            print(f"  • Type: {item.get('term_type', 'General')}")
            print(f"    Constraint: {item.get('constraint', 'Unknown')}")
            print(f"    Recommendation: {item.get('recommendation', '')}")

    # --- 5. Mass Balance ---
    mb_conflicts = iis_info.get("mass_balance_conflicts", [])
    if mb_conflicts:
        count = len(mb_conflicts)
        print(f"\n⚖️  MASS BALANCE CONFLICTS ({count} total):")

        mode = iis_info.get("primary_failure_mode")
        if mode:
            print(f"  ⚠️  {mode}")

        # Print top 5 specific metabolites
        for item in mb_conflicts[:5]:
            met = item.get("metabolite", "Unknown")
            constr = item.get("constraint", "Unknown")
            print(f"  • {met} ({constr})")

        if count > 5:
            print(f"    ... and {count - 5} more.")

    # --- 6. Stats Breakdown ---
    categories = iis_info.get("constraint_categories", {})
    if categories:
        print("\n📊 CONSTRAINT CATEGORY BREAKDOWN:")
        total = sum(categories.values())
        if total > 0:
            for cat, count in sorted(
                categories.items(), key=lambda x: x[1], reverse=True
            ):
                pct = (count / total) * 100
                print(f"  • {cat.replace('_', ' ').title()}: {count} ({pct:.1f}%)")

    print(f"{'-' * 60}\n")
