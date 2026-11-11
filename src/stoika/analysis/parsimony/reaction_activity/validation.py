# File: src/stoika/analysis/reaction_activity/validation.py
"""
Solution Feasibility Validation
================================

Validates MILP solutions for constraint satisfaction and flux-activity consistency.

This module ensures that solver solutions are numerically valid and respect the
flux-activity coupling constraints that are central to thermodynamic flux analysis.

Key Validation Checks:
    1. Constraint satisfaction (within feasibility tolerance)
    2. Binary variable consistency (NU, FU, BU)
    3. Flux-activity coupling (active flux implies active use variable)

Constants:
    - DEFAULT_VALIDATION_FEASIBILITY_TOLERANCE: Tolerance for constraint bounds
    - DEFAULT_BINARY_VAR_TOLERANCE: Tolerance for binary variable values
    - DEFAULT_FLUX_ACTIVITY_VALIDATION_THRESHOLD: Minimum flux to consider "active"
    - MINIMUM_EPSILON: Smallest coupling epsilon allowed
"""

from __future__ import annotations

import logging
import math
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from stoika.core.thermo_model import ThermoModel
    from stoika.optim import AbstractOptimizationProblem
    from stoika.solvers import Solution

logger = logging.getLogger(__name__)

# --- Validation Constants ---
DEFAULT_VALIDATION_FEASIBILITY_TOLERANCE = 1e-8
"""Default tolerance for constraint bound violations."""

DEFAULT_BINARY_VAR_TOLERANCE = 1e-8
"""Default tolerance for binary variable values (0 or 1)."""

DEFAULT_FLUX_ACTIVITY_VALIDATION_THRESHOLD = 1e-8
# v8 (2026-05-11): aligned with biological activity threshold per DJ memo;
# was 1e-6 (Big-M trickle absorption rationale obsolete under post-snap-1e-8
# regime).
"""Default minimum flux magnitude to consider a reaction active.

Aligned with ``DEFAULT_VALIDATION_FEASIBILITY_TOLERANCE`` and
``DEFAULT_BINARY_VAR_TOLERANCE`` (both 1e-8) and with the FVA snap floor
``ACTIVITY_THRESHOLD`` in
``stoika.analysis.variability_analysis.application`` — the manuscript's
commitment is that a reaction is active iff ``|flux| ≥ 1e-8 mmol gDW⁻¹ h⁻¹``.

Previously 1e-6 (Gurobi's default FeasibilityTol) to absorb Big-M trickle-
flow on indicator-coupled fluxes (``variable_UB × IntFeasTol`` ≈ 100 × 1e-9
= 1e-7). That rationale is obsolete under the post-snap-1e-8 FVA regime:
indicator coupling now operates over bounds snapped at 1e-8, so trickle-
flow above the activity threshold would itself be a biologically meaningful
signal and should surface rather than be silently absorbed.
"""

MINIMUM_EPSILON = 1e-9
"""Minimum epsilon value allowed for coupling constraints."""


def validate_solution_feasibility(
    solution: Solution,
    problem: AbstractOptimizationProblem,
    thermo_model: ThermoModel,
    constraint_feasibility_tolerance: float = DEFAULT_VALIDATION_FEASIBILITY_TOLERANCE,
    binary_var_tolerance: float = DEFAULT_BINARY_VAR_TOLERANCE,
    flux_activity_threshold: float = DEFAULT_FLUX_ACTIVITY_VALIDATION_THRESHOLD,
) -> tuple[bool, list[dict[str, Any]]]:
    """
    Validate if the primal values in the solution satisfy all constraints and
    flux-activity coupling requirements.

    This function performs comprehensive validation of MILP solutions:
    1. Checks that all problem constraints are satisfied within tolerance
    2. Validates consistency between NU/FU/BU binary variables and actual fluxes
    3. Ensures flux-activity coupling is respected

    Parameters
    ----------
    solution : Solution
        The solver solution containing primal values to validate
    problem : AbstractOptimizationProblem
        The optimization problem with constraints to check
    thermo_model : ThermoModel
        The thermodynamic model containing reaction definitions
    constraint_feasibility_tolerance : float, optional
        Tolerance for constraint bound violations (default: 1e-8)
    binary_var_tolerance : float, optional
        Tolerance for binary variable values (default: 1e-8)
    flux_activity_threshold : float, optional
        Minimum flux magnitude to consider active (default: 1e-8)

    Returns
    -------
    is_valid : bool
        True if solution passes all validation checks, False otherwise
    violations : list[dict[str, Any]]
        List of validation violations found. Each violation is a dict with:
        - 'type': Type of violation ('constraint_lower_bound', 'nu_flux_consistency', etc.)
        - 'constraint_name' or 'reaction_id': Identifier for the violated constraint
        - 'message': Human-readable description
        - Additional fields specific to violation type

    Notes
    -----
    The function checks the following consistency rules:
    - If NU_j ≈ 1 (reaction off): net flux should be ≈ 0, FU and BU should be ≈ 0
    - If NU_j ≈ 0 (reaction on):
        - If forward flux > threshold, then FU should be ≈ 1
        - If backward flux > threshold, then BU should be ≈ 1

    Examples
    --------
    >>> is_valid, violations = validate_solution_feasibility(
    ...     solution=sol, problem=prob, thermo_model=model
    ... )
    >>> if not is_valid:
    ...     for v in violations[:5]:  # Show first 5
    ...         print(f"{v['type']}: {v['message']}")

    """
    if not solution.primals:
        logger.warning("Solution has no primal values. Cannot validate.")
        return False, [
            {"type": "missing_primals", "message": "No primal values in solution"}
        ]

    violations: list[dict[str, Any]] = []

    # ============================================================================
    # 1. Validate problem constraints
    # ============================================================================
    for constr in problem.constraints:
        expression_value = 0.0
        missing_var_in_constr = False

        # Compute constraint expression value
        for var_name, coeff in constr.expression.items():
            var_value = solution.primals.get(var_name)
            if var_value is None:
                logger.error(
                    f"Constraint Validation Error: Variable '{var_name}' in constraint "
                    f"'{constr.name}' not found in solution primals. Assuming value 0 for check."
                )
                var_value = 0.0
                missing_var_in_constr = True
            expression_value += coeff * var_value

        if missing_var_in_constr:
            violations.append(
                {
                    "constraint_name": constr.name,
                    "message": "One or more variables in constraint expression missing from solution primals.",
                    "type": "missing_variable_in_constraint_during_validation",
                }
            )

        # Check bounds with tolerance
        lower_bound_with_tol = constr.lb - constraint_feasibility_tolerance
        upper_bound_with_tol = constr.ub + constraint_feasibility_tolerance

        violation_details = {
            "constraint_name": constr.name,
            "expression_value": expression_value,
            "lb": constr.lb,
            "ub": constr.ub,
            "tolerance": constraint_feasibility_tolerance,
            "violation_magnitude": 0.0,
        }

        if expression_value < lower_bound_with_tol:
            violation_details["violation_magnitude"] = (
                lower_bound_with_tol - expression_value
            )
            violation_details["type"] = "constraint_lower_bound"
            violations.append(violation_details)
        elif expression_value > upper_bound_with_tol:
            violation_details["violation_magnitude"] = (
                expression_value - upper_bound_with_tol
            )
            violation_details["type"] = "constraint_upper_bound"
            violations.append(violation_details)

    # ============================================================================
    # 2. Validate Use/NotUse variable consistency with fluxes
    # ============================================================================
    for rxn in thermo_model.reactions:
        nu_var_name = rxn.not_use_variable_name
        fu_var_name = rxn.forward_use_variable_name
        bu_var_name = rxn.backward_use_variable_name
        net_flux_var_name = rxn.id
        fwd_flux_var_name = rxn.forward_variable_name
        bwd_flux_var_name = rxn.reverse_variable_name

        # Get variable values
        nu_val = solution.primals.get(nu_var_name)
        fu_val = solution.primals.get(fu_var_name)
        bu_val = solution.primals.get(bu_var_name)
        net_flux_val = solution.primals.get(net_flux_var_name)
        fwd_flux_val = solution.primals.get(fwd_flux_var_name)
        bwd_flux_val = solution.primals.get(bwd_flux_var_name)

        # Check if all required variables are present
        required_vars_for_check = [
            nu_var_name,
            fu_var_name,
            bu_var_name,
            net_flux_var_name,
            fwd_flux_var_name,
            bwd_flux_var_name,
        ]
        if any(solution.primals.get(v) is None for v in required_vars_for_check):
            missing_vars_str = ", ".join(
                [v for v in required_vars_for_check if solution.primals.get(v) is None]
            )
            logger.debug(
                f"Reaction {rxn.id}: Skipping NU/Flux consistency check due to missing primals for: {missing_vars_str}"
            )
            continue

        assert nu_val is not None
        assert fu_val is not None
        assert bu_val is not None
        assert net_flux_val is not None
        assert fwd_flux_val is not None
        assert bwd_flux_val is not None

        # Check NU=1 case (reaction should be inactive)
        if nu_val > (1.0 - binary_var_tolerance):  # NU_j is effectively 1
            # Net flux should be near zero
            if math.fabs(net_flux_val) > flux_activity_threshold:
                violations.append(
                    {
                        "constraint_name": f"NU_FLUX_INCONSISTENCY_OFF_NET_{rxn.id}",
                        "message": f"NU ~ 1 ({nu_val:.3f}) but Net Flux = {net_flux_val:.3e} (abs > {flux_activity_threshold:.1e})",
                        "type": "nu_flux_consistency",
                        "reaction_id": rxn.id,
                    }
                )
            # FU should be near zero
            if fu_val > binary_var_tolerance:
                violations.append(
                    {
                        "constraint_name": f"NU_FU_INCONSISTENCY_{rxn.id}",
                        "message": f"NU ~ 1 ({nu_val:.3f}) but FU ~ 1 ({fu_val:.3f})",
                        "type": "use_variable_consistency",
                        "reaction_id": rxn.id,
                    }
                )
            # BU should be near zero
            if bu_val > binary_var_tolerance:
                violations.append(
                    {
                        "constraint_name": f"NU_BU_INCONSISTENCY_{rxn.id}",
                        "message": f"NU ~ 1 ({nu_val:.3f}) but BU ~ 1 ({bu_val:.3f})",
                        "type": "use_variable_consistency",
                        "reaction_id": rxn.id,
                    }
                )

        # Check NU=0 case (reaction should be active)
        elif nu_val < binary_var_tolerance:  # NU_j is effectively 0
            # If forward flux is active, FU should be 1
            if fwd_flux_val > flux_activity_threshold and fu_val < (
                1.0 - binary_var_tolerance
            ):
                violations.append(
                    {
                        "constraint_name": f"FWD_ACTIVE_FU_INACTIVE_{rxn.id}",
                        "message": f"NU ~ 0 ({nu_val:.3f}), Fwd Flux = {fwd_flux_val:.3e} (active) but FU ~ 0 ({fu_val:.3f})",
                        "type": "fu_flux_consistency",
                        "reaction_id": rxn.id,
                    }
                )
            # If backward flux is active, BU should be 1
            if bwd_flux_val > flux_activity_threshold and bu_val < (
                1.0 - binary_var_tolerance
            ):
                violations.append(
                    {
                        "constraint_name": f"BWD_ACTIVE_BU_INACTIVE_{rxn.id}",
                        "message": f"NU ~ 0 ({nu_val:.3f}), Bwd Flux = {bwd_flux_val:.3e} (active) but BU ~ 0 ({bu_val:.3f})",
                        "type": "bu_flux_consistency",
                        "reaction_id": rxn.id,
                    }
                )

    return not violations, violations
