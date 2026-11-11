# src/stoika/model_setup/relaxation_handler.py
"""
Thermodynamic relaxation handling module.

This module provides tools to identify thermodynamic infeasibilities and apply
relaxation solutions to make models feasible while maintaining biological realism.
"""

import logging
from enum import Enum
from pathlib import Path
from typing import Any, Dict, List, Optional, Union

from stoika.core import ThermoModel
from stoika.solvers import SolverInterface
from stoika.solvers.config import SolverConfig, DEFAULT_MILP_CONFIG
from stoika.utils.numerics import EPSILON

logger = logging.getLogger(__name__)

# Import relaxation functions with fallback
try:
    from stoika.analysis.relaxation import (
        find_alternative_constrained_slack_relaxations,
        apply_relaxation_solution_to_model,
        ThermoRelaxationApplicationStrategy,
    )

    RELAXATION_AVAILABLE = True
except ImportError:
    logger.warning("Relaxation analysis not available")
    RELAXATION_AVAILABLE = False
    ThermoRelaxationApplicationStrategy = None


class RelaxationStrategy(Enum):
    """Strategies for applying relaxation solutions."""

    FIRST_SOLUTION = "first_solution"
    MINIMAL_RELAXATION = "minimal_relaxation"
    SPECIFIC_INDEX = "specific_index"
    UNION_OF_NEEDS = "union_of_needs"


class RelaxationConfig:
    """Configuration for thermodynamic relaxation."""

    def __init__(
        self,
        target_growth_fraction: float = 0.8,
        application_strategy: str = "first_solution",
        specific_index: int = 0,
        max_alternatives: int = 1000000,
        milp_solver_config: Optional[SolverConfig] = None,
        output_dir_for_failed_lp: Optional[Path] = None,
    ):
        """
        Initialize relaxation configuration.

        Args:
            target_growth_fraction: Fraction of target growth to achieve via relaxation
            application_strategy: Strategy for choosing relaxation solution
            specific_index: Index to use when strategy is "specific_index"
            max_alternatives: Maximum number of alternative relaxations to find
            milp_solver_config: MILP solver configuration
            output_dir_for_failed_lp: Directory for saving failed LP files
        """
        self.target_growth_fraction = target_growth_fraction
        self.application_strategy = application_strategy
        self.specific_index = specific_index
        self.max_alternatives = max_alternatives
        self.milp_solver_config = milp_solver_config or DEFAULT_MILP_CONFIG
        self.output_dir_for_failed_lp = output_dir_for_failed_lp or Path(
            "relaxation_debug"
        )

    def validate(self) -> None:
        """Validate configuration parameters."""
        if not 0 < self.target_growth_fraction <= 1:
            raise ValueError(
                f"Target growth fraction must be in (0,1], got: {self.target_growth_fraction}"
            )

        valid_strategies = {
            "first_solution",
            "minimal_relaxation",
            "specific_index",
            "union_of_needs",
        }
        if self.application_strategy not in valid_strategies:
            raise ValueError(
                f"Invalid relaxation strategy: {self.application_strategy}. "
                f"Must be one of: {valid_strategies}"
            )

        if self.specific_index < 0:
            raise ValueError(
                f"Specific index must be non-negative, got: {self.specific_index}"
            )

        if self.max_alternatives <= 0:
            raise ValueError(
                f"Max alternatives must be positive, got: {self.max_alternatives}"
            )


class RelaxationResult:
    """Result container for thermodynamic relaxation."""

    def __init__(
        self,
        success: bool = False,
        alternatives_found: int = 0,
        solution_applied: Optional[int] = None,
        relaxed_constraints: Optional[List[str]] = None,
        target_growth_achieved: Optional[float] = None,
        warnings: Optional[List[str]] = None,
        errors: Optional[List[str]] = None,
        diagnostics: Optional[Dict[str, Any]] = None,
    ):
        """
        Initialize relaxation result.

        Args:
            success: Whether relaxation was successful
            alternatives_found: Number of alternative relaxations found
            solution_applied: Index of applied solution (if any)
            relaxed_constraints: List of relaxed constraint identifiers
            target_growth_achieved: Growth rate achieved after relaxation
            warnings: Warning messages
            errors: Error messages
            diagnostics: Additional diagnostic information
        """
        self.success = success
        self.alternatives_found = alternatives_found
        self.solution_applied = solution_applied
        self.relaxed_constraints = relaxed_constraints or []
        self.target_growth_achieved = target_growth_achieved
        self.warnings = warnings or []
        self.errors = errors or []
        self.diagnostics = diagnostics or {}

    def summary(self) -> Dict[str, Any]:
        """Get relaxation summary."""
        growth_str = (
            f"{self.target_growth_achieved:.4f}"
            if self.target_growth_achieved is not None
            else "N/A"
        )

        return {
            "success": self.success,
            "alternatives_found": self.alternatives_found,
            "solution_applied": self.solution_applied,
            "relaxed_constraints_count": len(self.relaxed_constraints),
            "target_growth_achieved": growth_str,
            "num_warnings": len(self.warnings),
            "num_errors": len(self.errors),
        }


def apply_thermodynamic_relaxation(
    model: ThermoModel,
    target_growth_rate: float,
    biomass_reaction_id: str,
    solver_prototype: SolverInterface,
    config: RelaxationConfig,
) -> RelaxationResult:
    """
    Apply thermodynamic relaxation to make model feasible.

    This function finds and applies thermodynamic relaxations to resolve
    infeasibilities while maintaining biological realism.

    Args:
        model: ThermoModel requiring relaxation
        target_growth_rate: Target growth rate to achieve
        biomass_reaction_id: ID of biomass reaction
        solver_prototype: Solver interface
        config: Relaxation configuration

    Returns:
        RelaxationResult with detailed results
    """
    logger.info(
        f"Applying thermodynamic relaxation for target growth: {target_growth_rate:.4f}"
    )

    if not RELAXATION_AVAILABLE:
        return RelaxationResult(
            success=False, errors=["Relaxation analysis modules not available"]
        )

    # Validate configuration
    try:
        config.validate()
    except ValueError as e:
        logger.error(f"Invalid relaxation configuration: {e}")
        return RelaxationResult(success=False, errors=[str(e)])

    # Validate biomass reaction
    if biomass_reaction_id not in model.reactions:
        error_msg = f"Biomass reaction not found: {biomass_reaction_id}"
        logger.error(error_msg)
        return RelaxationResult(success=False, errors=[error_msg])

    result = RelaxationResult()

    # Calculate relaxation target
    relaxation_target_growth = target_growth_rate * config.target_growth_fraction
    logger.info(f"Relaxation target growth: {relaxation_target_growth:.4f}")

    # Create model snapshot for restoration if needed
    try:
        model_snapshot = model.copy()
        model_snapshot.id = f"{model.id}_pre_relaxation"
        logger.debug("Created model snapshot for relaxation")
    except Exception as e:
        warning_msg = f"Could not create model snapshot: {e}"
        logger.warning(warning_msg)
        result.warnings.append(warning_msg)
        model_snapshot = None

    # Ensure output directory exists
    config.output_dir_for_failed_lp.mkdir(parents=True, exist_ok=True)

    # Find relaxation alternatives
    logger.info("Finding thermodynamic relaxation alternatives...")
    try:
        relaxation_alternatives = find_alternative_constrained_slack_relaxations(
            original_thermo_model=model,
            solver_prototype=solver_prototype,
            target_objective_flux={biomass_reaction_id: relaxation_target_growth},
            max_alternatives=config.max_alternatives,
            milp_config_first_call=config.milp_solver_config,
            milp_config_subsequent_calls=config.milp_solver_config,
            milp_config_stage1_obj_solve=config.milp_solver_config,
            output_dir_for_failed_problems=config.output_dir_for_failed_lp,
        )

        result.alternatives_found = (
            len(relaxation_alternatives) if relaxation_alternatives else 0
        )
        logger.info(f"Found {result.alternatives_found} relaxation alternatives")

    except Exception as e:
        error_msg = f"Failed to find relaxation alternatives: {e}"
        logger.error(error_msg)
        result.errors.append(error_msg)
        return result

    # Check if alternatives were found
    if not relaxation_alternatives or len(relaxation_alternatives) == 0:
        error_msg = "No thermodynamic relaxation alternatives found"
        logger.error(error_msg)
        result.errors.append(error_msg)
        return result

    # Apply relaxation solution
    logger.info(f"Applying relaxation with strategy: {config.application_strategy}")
    try:
        application_successful = apply_relaxation_solution_to_model(
            thermo_model_to_modify=model,
            all_relaxation_alternatives=relaxation_alternatives,
            strategy=config.application_strategy,
            model_snapshot_before_relaxation=model_snapshot,
            specific_index=config.specific_index,
        )

        if application_successful:
            result.success = True
            result.solution_applied = _determine_applied_solution_index(
                config.application_strategy,
                config.specific_index,
                relaxation_alternatives,
            )

            # Extract relaxed constraints information
            result.relaxed_constraints = _extract_relaxed_constraints(
                relaxation_alternatives, result.solution_applied
            )

            logger.info(
                f"Successfully applied relaxation solution {result.solution_applied}"
            )
            logger.info(f"Relaxed {len(result.relaxed_constraints)} constraints")

        else:
            error_msg = "Failed to apply relaxation solution to model"
            logger.error(error_msg)
            result.errors.append(error_msg)

    except Exception as e:
        error_msg = f"Error applying relaxation solution: {e}"
        logger.error(error_msg)
        result.errors.append(error_msg)

    # Validate relaxation by checking growth
    if result.success:
        try:
            from stoika.analysis.yield_analysis import (
                get_model_objective_value_for_yield,
            )

            achieved_growth = get_model_objective_value_for_yield(
                model=model,
                solver_prototype=solver_prototype,
                problem_type="tfba",
                solver_config=config.milp_solver_config,
            )

            result.target_growth_achieved = achieved_growth

            if (
                achieved_growth is not None
                and achieved_growth >= relaxation_target_growth - EPSILON
            ):
                logger.info(f"Relaxation successful: achieved {achieved_growth:.4f}")
            else:
                achieved_str = (
                    f"{achieved_growth:.4f}" if achieved_growth else "infeasible"
                )
                warning_msg = (
                    f"Relaxation applied but target not fully achieved: "
                    f"{achieved_str} < {relaxation_target_growth:.4f}"
                )
                logger.warning(warning_msg)
                result.warnings.append(warning_msg)

        except Exception as e:
            warning_msg = f"Could not validate relaxation results: {e}"
            logger.warning(warning_msg)
            result.warnings.append(warning_msg)

    # Add diagnostics
    result.diagnostics = {
        "relaxation_target_growth": relaxation_target_growth,
        "original_target_growth": target_growth_rate,
        "target_growth_fraction": config.target_growth_fraction,
        "strategy_used": config.application_strategy,
        "model_id": model.id,
    }

    # Log final summary
    summary = result.summary()
    logger.info(f"Thermodynamic relaxation complete: {summary}")

    if result.warnings:
        logger.info(f"Relaxation completed with {len(result.warnings)} warnings")

    if result.errors:
        logger.error(f"Relaxation failed with {len(result.errors)} errors")

    return result


def _determine_applied_solution_index(
    strategy: str, specific_index: int, alternatives: List[Any]
) -> Optional[int]:
    """Determine which solution index was applied based on strategy."""
    if not alternatives:
        return None

    if strategy == "first_solution":
        return 0
    elif strategy == "specific_index":
        return min(specific_index, len(alternatives) - 1)
    elif strategy in ["minimal_relaxation", "union_of_needs"]:
        # These strategies may apply multiple or modified solutions
        return 0  # Default to first solution index
    else:
        return None


def _extract_relaxed_constraints(
    alternatives: List[Any], solution_index: Optional[int]
) -> List[str]:
    """Extract list of relaxed constraint identifiers."""
    if not alternatives or solution_index is None:
        return []

    try:
        if 0 <= solution_index < len(alternatives):
            solution_data = alternatives[solution_index]

            # Try to extract relaxation details
            relaxation_details = solution_data.get("relaxation_details_df")
            if relaxation_details is not None and hasattr(relaxation_details, "index"):
                return list(relaxation_details.index)

            # Fallback: look for other relaxation info
            relaxed_vars = solution_data.get("relaxed_variables", [])
            if relaxed_vars:
                return [str(var) for var in relaxed_vars]

    except Exception as e:
        logger.debug(f"Could not extract relaxed constraints: {e}")

    return []


def check_relaxation_necessity(
    model: ThermoModel,
    target_growth_rate: float,
    biomass_reaction_id: str,
    solver_prototype: SolverInterface,
    solver_config: Optional[SolverConfig] = None,
) -> Dict[str, Any]:
    """
    Check if thermodynamic relaxation is necessary for target growth.

    This is a quick check to determine if relaxation is needed before
    performing the full relaxation workflow.

    Args:
        model: ThermoModel to check
        target_growth_rate: Target growth rate
        biomass_reaction_id: Biomass reaction ID
        solver_prototype: Solver interface
        solver_config: Solver configuration

    Returns:
        Dictionary with necessity analysis
    """
    necessity_check = {
        "relaxation_needed": False,
        "tfba_growth": None,
        "fba_growth": None,
        "growth_gap": None,
        "recommendation": "none",
    }

    try:
        from stoika.analysis.yield_analysis import (
            get_model_objective_value_for_yield,
        )

        # Check FBA growth
        fba_growth = get_model_objective_value_for_yield(
            model_to_solve=model,
            solver_prototype=solver_prototype,
            problem_type="fba",
            solver_config=solver_config or DEFAULT_MILP_CONFIG,
        )

        # Check TFBA growth
        tfba_growth = get_model_objective_value_for_yield(
            model_to_solve=model,
            solver_prototype=solver_prototype,
            problem_type="tfba",
            solver_config=solver_config or DEFAULT_MILP_CONFIG,
        )

        necessity_check["fba_growth"] = fba_growth
        necessity_check["tfba_growth"] = tfba_growth

        # Analyze necessity
        if fba_growth is not None and tfba_growth is not None:
            growth_gap = fba_growth - tfba_growth
            necessity_check["growth_gap"] = growth_gap

            # FBA can achieve target but TFBA cannot -> relaxation needed
            if (
                fba_growth >= target_growth_rate - EPSILON
                and tfba_growth < target_growth_rate - EPSILON
            ):
                necessity_check["relaxation_needed"] = True
                necessity_check["recommendation"] = "thermodynamic_relaxation"

            # Both fail -> may need medium augmentation first
            elif fba_growth < target_growth_rate - EPSILON:
                necessity_check["recommendation"] = "medium_augmentation_first"

            # Both succeed -> no relaxation needed
            else:
                necessity_check["recommendation"] = "none"

        elif fba_growth is not None and tfba_growth is None:
            # FBA works but TFBA fails -> definitely need relaxation
            necessity_check["relaxation_needed"] = True
            necessity_check["recommendation"] = "thermodynamic_relaxation"

        else:
            # Both fail -> likely medium issue
            necessity_check["recommendation"] = "check_medium_and_model"

    except Exception as e:
        necessity_check["error"] = str(e)

    return necessity_check


# Convenience function for simple relaxation
def apply_simple_relaxation(
    model: ThermoModel,
    target_growth_rate: float,
    biomass_reaction_id: str,
    solver_prototype: SolverInterface,
    target_growth_fraction: float = 0.8,
) -> bool:
    """
    Simple convenience function for thermodynamic relaxation.

    Returns:
        True if relaxation was successful, False otherwise
    """
    config = RelaxationConfig(
        target_growth_fraction=target_growth_fraction,
        application_strategy="first_solution",
    )

    result = apply_thermodynamic_relaxation(
        model, target_growth_rate, biomass_reaction_id, solver_prototype, config
    )

    return result.success
