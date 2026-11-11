# src/stoika/analysis/iis/extractor.py

"""
Technical extraction logic for IIS (Irreducible Infeasible Set) from various solvers.

This module handles the interaction with the low-level solver APIs (Gurobi, CPLEX)
to identify conflicting constraints and variables. It does not perform high-level
biological analysis; it strictly retrieves the names of the conflicting elements.
"""

import logging
import re
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from stoika.optim import AbstractOptimizationProblem
    from stoika.solvers import SolverInterface

logger = logging.getLogger(__name__)


def try_gurobi_iis_extraction(
    solver: "SolverInterface", iis_info: dict[str, Any]
) -> bool:
    """
    Extract IIS using Gurobi's native functionality with FAST bulk attribute access.

    Args:
        solver: The wrapper containing the Gurobi model.
        iis_info: Dictionary to populate with extraction results.

    Returns:
        bool: True if extraction was successful, False otherwise.

    """
    try:
        if not hasattr(solver, "_solver_problem"):
            return False

        model = solver._solver_problem
        # Duck-typing check for Gurobi model
        if not hasattr(model, "computeIIS"):
            return False

        # Status 3=Infeasible, 4=Inf_or_Unbd
        # We cannot compute IIS on an optimal or feasible model.
        if model.Status not in [3, 4]:
            logger.warning(
                f"Gurobi model status is {model.Status} (not Infeasible). Skipping IIS."
            )
            return False

        logger.info("Attempting Gurobi IIS extraction...")

        # Handle INF_OR_UNBD (Status 4)
        # IIS can only be computed on Infeasible models. If Unbounded, we must distinguish.
        if model.Status == 4:
            logger.info("Status is INF_OR_UNBD. Retrying with DualReductions=0...")
            model.setParam("DualReductions", 0)
            model.optimize()
            if model.Status != 3:  # 3 = Infeasible
                logger.warning(
                    "Model is Unbounded, not Infeasible. Cannot compute IIS."
                )
                return False

        # Compute the IIS
        model.computeIIS()

        iis_constraints = []
        iis_variables = []

        # --- Bulk Extraction (The Fast Way) ---
        # Instead of iterating object-by-object in Python, we fetch boolean flags
        # from the C-kernel in one go.

        # 1. Linear Constraints
        constrs = model.getConstrs()
        if constrs:
            flags = model.getAttr("IISConstr", constrs)
            # zip is safe here as Gurobi guarantees order stability
            iis_constraints.extend(
                [c.ConstrName for c, f in zip(constrs, flags, strict=False) if f]
            )

        # 2. Quadratic Constraints (often missed in standard loops)
        qconstrs = model.getQConstrs()
        if qconstrs:
            flags = model.getAttr("IISQConstr", qconstrs)
            iis_constraints.extend(
                [qc.QCName for qc, f in zip(qconstrs, flags, strict=False) if f]
            )

        # 3. General Constraints (max, min, abs, or, and)
        genconstrs = model.getGenConstrs()
        if genconstrs:
            flags = model.getAttr("IISGenConstr", genconstrs)
            iis_constraints.extend(
                [
                    gc.GenConstrName
                    for gc, f in zip(genconstrs, flags, strict=False)
                    if f
                ]
            )

        # 4. SOS Constraints
        sos = model.getSOSs()
        if sos:
            flags = model.getAttr("IISSOS", sos)
            for i, (s, f) in enumerate(zip(sos, flags, strict=False)):
                if f:
                    # SOS objects often don't have names set by default
                    name = getattr(s, "SOSName", f"SOS_Constraint_{i}")
                    iis_constraints.append(name)

        # 5. Variable Bounds (LB/UB)
        # A conflict can come from a Variable's Lower Bound, Upper Bound, or both.
        vars_ = model.getVars()
        if vars_:
            lb_flags = model.getAttr("IISLB", vars_)
            ub_flags = model.getAttr("IISUB", vars_)

            # We append distinct tags for Lower vs Upper bound conflicts
            # This aids the Analyzer in giving specific advice (e.g. "Relax Upper Bound")
            iis_variables.extend(
                [v.VarName + "_LB" for v, f in zip(vars_, lb_flags, strict=False) if f]
            )
            iis_variables.extend(
                [v.VarName + "_UB" for v, f in zip(vars_, ub_flags, strict=False) if f]
            )

        # Store results
        iis_info["iis_constraints"] = iis_constraints
        iis_info["iis_variables"] = iis_variables
        iis_info["extraction_successful"] = True
        iis_info["extraction_method"] = "gurobi_iis"

        logger.info(
            f"Gurobi IIS: {len(iis_constraints)} constraints, {len(iis_variables)} variable bounds"
        )
        return True

    except Exception as e:
        logger.debug(f"Gurobi IIS extraction failed: {e}")
        return False


def try_cplex_iis_extraction(
    solver: "SolverInterface", iis_info: dict[str, Any]
) -> bool:
    """
    Try to extract IIS using CPLEX's native functionality.

    Args:
        solver: The wrapper containing the CPLEX model.
        iis_info: Dictionary to populate with extraction results.

    Returns:
        bool: True if extraction was successful, False otherwise.

    """
    try:
        if not hasattr(solver, "_solver_problem"):
            return False

        cplex_model = solver._solver_problem
        # Duck-typing check for CPLEX model
        if not hasattr(cplex_model, "conflict"):
            return False

        logger.info("Attempting CPLEX IIS extraction...")

        # Compute the conflict
        # refine_conflict() returns the conflict status or raises an error
        conflict_result = cplex_model.conflict.refine_conflict()

        # Iterate through constraints to check status
        iis_constraints = []
        constraint_conflict_status = cplex_model.conflict.constraint_status()
        constraint_names = cplex_model.linear_constraints.get_names()

        # CPLEX API requires matching indices
        for i, status in enumerate(constraint_conflict_status):
            if status == cplex_model.conflict.constraint_status_type.member:
                constraint_name = (
                    constraint_names[i]
                    if i < len(constraint_names)
                    else f"constraint_{i}"
                )
                iis_constraints.append(constraint_name)

        # Iterate through variables (Bounds)
        iis_variables = []
        var_lb_conflict = cplex_model.conflict.lower_bound_status()
        var_ub_conflict = cplex_model.conflict.upper_bound_status()
        variable_names = cplex_model.variables.get_names()

        for i, (lb_status, ub_status) in enumerate(
            zip(var_lb_conflict, var_ub_conflict, strict=False)
        ):
            is_lb = lb_status == cplex_model.conflict.bound_status_type.member
            is_ub = ub_status == cplex_model.conflict.bound_status_type.member

            if is_lb or is_ub:
                base_name = (
                    variable_names[i] if i < len(variable_names) else f"variable_{i}"
                )
                if is_lb:
                    iis_variables.append(f"{base_name}_LB")
                if is_ub:
                    iis_variables.append(f"{base_name}_UB")

        if not iis_constraints and not iis_variables:
            # Sometimes CPLEX returns success but empty conflict if problem is actually feasible
            return False

        # Store results
        iis_info["iis_constraints"] = iis_constraints
        iis_info["iis_variables"] = iis_variables
        iis_info["extraction_successful"] = True
        iis_info["extraction_method"] = "cplex_iis"

        logger.info(
            f"CPLEX IIS: {len(iis_constraints)} constraints, {len(iis_variables)} variable bounds"
        )
        return True

    except Exception as e:
        logger.debug(f"CPLEX IIS extraction failed: {e}")
        return False


def perform_heuristic_iis_analysis(
    problem: "AbstractOptimizationProblem", iis_info: dict[str, Any]
) -> None:
    """
    Perform heuristic IIS analysis when native solver methods fail.

    This scans the abstract problem definition to categorize constraints and
    guess potential limiting factors (e.g., tight bounds, mass balance).

    Args:
        problem: The abstract optimization problem object.
        iis_info: Dictionary to populate with extraction results.

    """
    try:
        logger.info("Performing heuristic IIS analysis (Solver IIS unavailable)...")

        constraint_categories = {}
        potential_limiting_metabolites = set()

        # 1. Analyze Constraints
        for constraint in problem.constraints:
            constraint_name = constraint.name.lower()

            # Categorize
            if "mass_balance" in constraint_name:
                category = "mass_balance"
                metabolite = _extract_metabolite_from_string(constraint.name)
                if metabolite:
                    potential_limiting_metabolites.add(metabolite)
            elif "stoich" in constraint_name:
                category = "stoichiometric"
            elif "biomass" in constraint_name:
                category = "biomass"
            elif "net_flux" in constraint_name or "coupling" in constraint_name:
                category = "thermodynamic_coupling"
            elif "link" in constraint_name:
                category = "variable_linking"
            elif "tfba" in constraint_name or "thermo" in constraint_name:
                category = "thermodynamic"
            else:
                category = "other"

            constraint_categories[category] = constraint_categories.get(category, 0) + 1

        # 2. Analyze Variables (look for Concentration variables)
        for variable in problem.variables:
            var_name = variable.name.lower()
            if var_name.startswith(("c_", "q_", "lc_")):
                metabolite = _extract_metabolite_from_string(variable.name)
                if metabolite:
                    potential_limiting_metabolites.add(metabolite)

        # Store results
        iis_info["constraint_categories"] = constraint_categories
        iis_info["limiting_metabolites"] = list(potential_limiting_metabolites)
        iis_info["extraction_successful"] = True
        iis_info["extraction_method"] = "heuristic_fallback"

        iis_info["detailed_analysis"] = {
            "total_constraints": len(problem.constraints),
            "total_variables": len(problem.variables),
            "constraint_breakdown": constraint_categories,
            "potential_limiting_metabolites_count": len(potential_limiting_metabolites),
        }

    except Exception as e:
        iis_info["extraction_error"] = f"Heuristic analysis failed: {e!s}"
        logger.error(f"Heuristic IIS analysis failed: {e}")


def _extract_metabolite_from_string(name: str) -> str | None:
    """
    Helper to extract metabolite name from a constraint or variable string.

    Examples:
        mass_balance_EX_glc_e -> glc
        C_EX_glc_e -> glc

    """
    try:
        name_lower = name.lower()

        # Regex for standard exchange patterns
        # Matches: mass_balance_EX_met_e, C_EX_met_e, R_EX_met_e
        match = re.search(r"(?:mass_balance_|[cqr]_|lc_)ex_([a-z0-9_]+)_e", name_lower)
        if match:
            metabolite_part = match.group(1)
            # Remove _l suffix if present (common in some models)
            return metabolite_part.replace("_l", "")

        # Fallback: Check for common metabolite names directly
        common_metabolites = [
            "glc",
            "gln",
            "nh4",
            "lac",
            "pi",
            "so4",
            "o2",
            "h",
            "h2o",
            "atp",
            "adp",
            "nad",
            "nadh",
        ]

        for met in common_metabolites:
            # Ensure it's bounded by underscores or string boundaries to avoid partial matches
            if re.search(rf"(?:^|_){met}(?:$|_)", name_lower):
                return met

        return None
    except Exception:
        return None
