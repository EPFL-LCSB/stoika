# src/stoika/model_setup/medium_setup.py
"""
Medium application and validation module.

This module handles the application of growth medium definitions to models,
including validation of medium completeness and constraint application.
"""

import logging
from pathlib import Path
import sys
from typing import Any

from stoika.core import ThermoModel
from stoika.utils.numerics import EPSILON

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


class MediumSetupConfig:
    """Configuration class for medium setup."""

    def __init__(
        self,
        default_uptake_bound: float = -100.0,
        default_secretion_bound: float = 100.0,
        close_initial_exchanges: str = "none",
        open_initial_exchanges: str = "none",
        carbon_source_exchange_id: str | None = None,
        carbon_uptake_rate: float | None = None,
        oxygen_exchange_id: str | None = None,
        oxygen_uptake_rate: float | None = None,
        additional_secretion_ids: list[str] | None = None,
        validate_carbon_source: bool = True,
        validate_essential_nutrients: bool = True,
        # Medium-augmentation knobs (consumed by
        # _apply_medium_augmentation in feasibility_checker.py via
        # `medium_config.get(...)`). Previously these had no field on
        # the dataclass, so the only way to override them was to extend
        # the class — meaning the legacy max_alternatives=1_000_000
        # default could never be lowered from the YAML / CLI. The
        # `.get(...)` fallthrough in _apply_medium_augmentation
        # continues to honour the same defaults; setting either field
        # here lets MOPHUConfig drive the values for community / yeast
        # runs that may hit FBA infeasibility (and where unbounded
        # enumeration is a real risk).
        max_alternatives: int = 1_000_000,
        application_strategy: str = "union_of_needs",
    ):
        """
        Initialize medium setup configuration.

        Args:
            default_uptake_bound: Default upper bound for uptake reactions (negative)
            default_secretion_bound: Default upper bound for secretion reactions
            close_initial_exchanges: What to close initially
                - "all_exchanges": Close all exchange reactions (traditional)
                - "uptakes_only": Close only uptake directions
                - "secretions_only": Close only secretion directions
                - "none": Don't close anything initially
            open_initial_exchanges: What to open initially (applied after closing)
                - "none": Don't open anything initially
                - "all_exchanges": Open all exchanges bidirectionally
                - "uptakes_only": Open only uptake directions
                - "secretions_only": Open only secretion directions
            carbon_source_exchange_id: ID of primary carbon source exchange reaction
            carbon_uptake_rate: Uptake rate for carbon source (negative value)
            oxygen_exchange_id: ID of oxygen exchange reaction
            oxygen_uptake_rate: Uptake rate for oxygen (negative value)
            additional_secretion_ids: Additional secretion reactions to open
            validate_carbon_source: Whether to validate carbon source is properly set
            validate_essential_nutrients: Whether to check for essential nutrients

        """
        self.default_uptake_bound = default_uptake_bound
        self.default_secretion_bound = default_secretion_bound
        self.close_initial_exchanges = close_initial_exchanges
        self.open_initial_exchanges = open_initial_exchanges
        self.carbon_source_exchange_id = carbon_source_exchange_id
        self.carbon_uptake_rate = carbon_uptake_rate
        self.oxygen_exchange_id = oxygen_exchange_id
        self.oxygen_uptake_rate = oxygen_uptake_rate
        self.additional_secretion_ids = additional_secretion_ids or []
        self.validate_carbon_source = validate_carbon_source
        self.validate_essential_nutrients = validate_essential_nutrients
        self.max_alternatives = int(max_alternatives)
        self.application_strategy = str(application_strategy)

    def get(self, key: str, default: Any = None) -> Any:
        """Allow dictionary-like access to configuration attributes."""
        return getattr(self, key, default)

    def validate(self) -> None:
        """Validate configuration parameters."""
        if self.default_uptake_bound > 0:
            raise ValueError(
                f"Default uptake bound must be negative, got: {self.default_uptake_bound}"
            )

        if self.default_secretion_bound < 0:
            raise ValueError(
                f"Default secretion bound must be positive, got: {self.default_secretion_bound}"
            )

        valid_close_options = {
            "all_exchanges",
            "uptakes_only",
            "secretions_only",
            "none",
        }
        if self.close_initial_exchanges not in valid_close_options:
            raise ValueError(
                f"Invalid close_initial_exchanges: {self.close_initial_exchanges}. "
                f"Must be one of: {valid_close_options}"
            )

        valid_open_options = {
            "none",
            "all_exchanges",
            "uptakes_only",
            "secretions_only",
        }
        if self.open_initial_exchanges not in valid_open_options:
            raise ValueError(
                f"Invalid open_initial_exchanges: {self.open_initial_exchanges}. "
                f"Must be one of: {valid_open_options}"
            )

        if self.carbon_uptake_rate is not None and self.carbon_uptake_rate > 0:
            raise ValueError(
                f"Carbon uptake rate must be negative, got: {self.carbon_uptake_rate}"
            )

        if self.oxygen_uptake_rate is not None and self.oxygen_uptake_rate > 0:
            raise ValueError(
                f"Oxygen uptake rate must be negative, got: {self.oxygen_uptake_rate}"
            )


def _apply_initial_arrangement(model: ThermoModel, config: MediumSetupConfig) -> int:
    """
    Apply initial exchange arrangement with separate close/open operations.

    The arrangement acts on **environmental exchanges only**. Boundary
    reactions on intracellular metabolites — sinks (``SK_``/``sink_``) and
    demands (``DM_``) — are left at their shipped bounds, because they are the
    model's chemistry rather than its medium. Closing them is not a stricter
    medium, it is a different model: ``close_initial_exchanges="all_exchanges"``
    used to close iJN1462's ``sink_pqqA_kt_c``, the only source of the PqqA
    peptide, and FBA growth became exactly 0 for a reason that had nothing to
    do with the medium.

    Models whose boundary reactions are all environmental — e_coli_core,
    iJO1366, iSO783 — see byte-identical bounds either way.

    Args:
        model: ThermoModel to modify
        config: Configuration specifying the arrangement

    Returns:
        Number of exchanges modified

    """
    exchanges, internal_boundaries = model.classify_boundary_reactions()
    if internal_boundaries:
        open_for_supply = [
            r.id for r in internal_boundaries if r.lower_bound < -EPSILON
        ]
        logger.info(
            f"Initial arrangement scope: {len(exchanges)} environmental exchanges; "
            f"{len(internal_boundaries)} intracellular sink/demand reactions left "
            f"untouched ({len(open_for_supply)} of them able to supply their "
            f"metabolite): {', '.join(sorted(open_for_supply)[:5])}"
            f"{' ...' if len(open_for_supply) > 5 else ''}"
        )
    exchanges_modified = 0

    # Phase 1: Close specified exchanges
    if config.close_initial_exchanges == "all_exchanges":
        for rxn in exchanges:
            if rxn.lower_bound < -EPSILON or rxn.upper_bound > EPSILON:
                rxn.bounds = (0.0, 0.0)
                exchanges_modified += 1

    elif config.close_initial_exchanges == "uptakes_only":
        for rxn in exchanges:
            if rxn.lower_bound < -EPSILON:
                rxn.lower_bound = 0.0
                exchanges_modified += 1

    elif config.close_initial_exchanges == "secretions_only":
        for rxn in exchanges:
            if rxn.upper_bound > EPSILON:
                rxn.upper_bound = 0.0
                exchanges_modified += 1

    # config.close_initial_exchanges == "none" requires no action

    # Phase 2: Open specified exchanges (applied after closing)
    if config.open_initial_exchanges == "all_exchanges":
        for rxn in exchanges:
            original_bounds = (rxn.lower_bound, rxn.upper_bound)
            rxn.lower_bound = config.default_uptake_bound
            rxn.upper_bound = config.default_secretion_bound
            if original_bounds != (rxn.lower_bound, rxn.upper_bound):
                exchanges_modified += 1

    elif config.open_initial_exchanges == "uptakes_only":
        for rxn in exchanges:
            if rxn.lower_bound >= -EPSILON:  # Currently closed for uptake
                rxn.lower_bound = config.default_uptake_bound
                exchanges_modified += 1

    elif config.open_initial_exchanges == "secretions_only":
        for rxn in exchanges:
            if rxn.upper_bound <= EPSILON:  # Currently closed for secretion
                rxn.upper_bound = config.default_secretion_bound
                exchanges_modified += 1

    # config.open_initial_exchanges == "none" requires no action

    logger.info(
        f"Applied arrangement: close '{config.close_initial_exchanges}', "
        f"open '{config.open_initial_exchanges}' - {exchanges_modified} modifications"
    )

    return exchanges_modified


class MediumSetupResult:
    """Result container for medium setup."""

    def __init__(
        self,
        constraints_applied: int = 0,
        warnings: list[str] | None = None,
        errors: list[str] | None = None,
        medium_name: str | None = None,
        carbon_source_applied: bool = False,
        oxygen_applied: bool = False,
        additional_secretions_applied: int = 0,
        exchange_summary: dict[str, Any] | None = None,
    ):
        """
        Initialize medium setup result.

        Args:
            constraints_applied: Number of medium constraints applied
            warnings: List of warning messages
            errors: List of error messages
            medium_name: Name of applied medium
            carbon_source_applied: Whether carbon source was set
            oxygen_applied: Whether oxygen was set
            additional_secretions_applied: Number of additional secretions opened
            exchange_summary: Summary of exchange reaction states

        """
        self.constraints_applied = constraints_applied
        self.warnings = warnings or []
        self.errors = errors or []
        self.medium_name = medium_name
        self.carbon_source_applied = carbon_source_applied
        self.oxygen_applied = oxygen_applied
        self.additional_secretions_applied = additional_secretions_applied
        self.exchange_summary = exchange_summary or {}

    @property
    def success(self) -> bool:
        """Check if medium setup was successful (no errors)."""
        return len(self.errors) == 0

    def summary(self) -> dict[str, Any]:
        """Get setup summary."""
        return {
            "success": self.success,
            "medium_name": self.medium_name,
            "constraints_applied": self.constraints_applied,
            "carbon_source_applied": self.carbon_source_applied,
            "oxygen_applied": self.oxygen_applied,
            "additional_secretions_applied": self.additional_secretions_applied,
            "num_warnings": len(self.warnings),
            "num_errors": len(self.errors),
        }


def apply_medium(
    model: ThermoModel,
    medium_identifier: str | Path | dict[str, Any] | None,
    config: MediumSetupConfig,
) -> MediumSetupResult:
    """
    Apply medium to model with comprehensive validation.

    Args:
        model: ThermoModel to apply medium to
        medium_identifier: Medium specification (name, path, dict, or None for minimal)
        config: Medium setup configuration

    Returns:
        MediumSetupResult containing application results and metadata

    """
    logger.info(f"Applying medium to model '{model.id}'...")

    # Validate configuration
    try:
        config.validate()
    except ValueError as e:
        logger.error(f"Invalid configuration: {e}")
        return MediumSetupResult(errors=[str(e)])

    result = MediumSetupResult()

    # Step 1: Apply initial exchange arrangement
    try:
        exchanges_modified = _apply_initial_arrangement(model, config)
        logger.info(
            f"Initial arrangement - close: '{config.close_initial_exchanges}', open: '{config.open_initial_exchanges}' - {exchanges_modified} exchanges modified"
        )
    except Exception as e:
        error_msg = f"Failed to apply initial exchange arrangement: {e}"
        logger.error(error_msg)
        result.errors.append(error_msg)
        return result

    # Step 2: Apply medium definition
    if medium_identifier is not None:
        try:
            medium_result = _apply_medium_definition(
                model, medium_identifier, config, result
            )
            result = medium_result
        except Exception as e:
            error_msg = f"Failed to apply medium definition: {e}"
            logger.error(error_msg)
            result.errors.append(error_msg)
            return result

    # Step 3: Apply carbon source constraints
    if config.carbon_source_exchange_id:
        try:
            carbon_applied = _apply_carbon_source(model, config, result)
            result.carbon_source_applied = carbon_applied
        except Exception as e:
            warning_msg = f"Failed to apply carbon source: {e}"
            logger.warning(warning_msg)
            result.warnings.append(warning_msg)

    # Step 4: Apply oxygen constraints
    if config.oxygen_exchange_id and config.oxygen_uptake_rate:
        try:
            oxygen_applied = _apply_oxygen_source(model, config, result)
            result.oxygen_applied = oxygen_applied
        except Exception as e:
            warning_msg = f"Failed to apply oxygen source: {e}"
            logger.warning(warning_msg)
            result.warnings.append(warning_msg)

    # Step 5: Apply additional secretions
    if config.additional_secretion_ids:
        try:
            secretions_applied = _apply_additional_secretions(model, config, result)
            result.additional_secretions_applied = secretions_applied
        except Exception as e:
            warning_msg = f"Failed to apply additional secretions: {e}"
            logger.warning(warning_msg)
            result.warnings.append(warning_msg)

    # Step 6: Validate medium application
    if config.validate_carbon_source or config.validate_essential_nutrients:
        try:
            validation_warnings = _validate_medium_application(model, config)
            result.warnings.extend(validation_warnings)
        except Exception as e:
            warning_msg = f"Medium validation failed: {e}"
            logger.warning(warning_msg)
            result.warnings.append(warning_msg)

    # Step 7: Generate exchange summary
    try:
        result.exchange_summary = _generate_exchange_summary(model)
    except Exception as e:
        warning_msg = f"Failed to generate exchange summary: {e}"
        logger.warning(warning_msg)
        result.warnings.append(warning_msg)

    # Mark model as dirty.
    # Bound mutations on exchanges invalidate BOTH:
    #   - the bare-LP solver problem (`_solver_problem_dirty`), and
    #   - on a ThermoModel, the thermo-extended problem (LP + thermo
    #     constraints) tracked via `_thermo_problem_dirty`.
    # Setting only `_solver_problem_dirty` here used to be silently
    # incomplete: if a downstream step ever rebuilt the thermo problem
    # without consulting `_solver_problem_dirty`, it would emit thermo
    # constraints derived from the PRE-medium bounds. The `hasattr`
    # guard keeps this safe for plain BaseMetabolicModel inputs too.
    model._solver_problem_dirty = True
    if hasattr(model, "_thermo_problem_dirty"):
        model._thermo_problem_dirty = True

    # Log summary
    summary = result.summary()
    logger.info(f"Medium application complete: {summary}")

    if result.warnings:
        logger.info(
            f"Medium application completed with {len(result.warnings)} warnings"
        )
        for warning in result.warnings[:5]:  # Show first 5 warnings
            logger.warning(f"  - {warning}")

    if result.errors:
        logger.error(f"Medium application failed with {len(result.errors)} errors")
        for error in result.errors:
            logger.error(f"  - {error}")

    return result


def _apply_medium_definition(
    model: ThermoModel,
    medium_identifier: str | Path | dict[str, Any],
    config: MediumSetupConfig,
    result: MediumSetupResult,
) -> MediumSetupResult:
    """Apply medium definition using basic medium application."""
    # Apply medium using basic fallback method
    _apply_basic_medium_fallback(model, medium_identifier, config, result)

    return result


def _apply_basic_medium_fallback(
    model: ThermoModel,
    medium_identifier: str | Path | dict[str, Any],
    config: MediumSetupConfig,
    result: MediumSetupResult,
) -> None:
    """Basic fallback medium application."""
    logger.info("Using basic medium application fallback")

    # If it's a dictionary, apply constraints directly
    if isinstance(medium_identifier, dict):
        constraints_applied = _apply_medium_dict(model, medium_identifier, config)
        result.constraints_applied += constraints_applied
        result.medium_name = medium_identifier.get("name", "custom_medium")

    # If it's a file path, try to load and apply
    elif isinstance(medium_identifier, (str, Path)):
        medium_path = Path(medium_identifier)
        if medium_path.exists():
            try:
                if medium_path.suffix.lower() == ".json":
                    import json

                    with open(medium_path, encoding="utf-8") as f:
                        medium_dict = json.load(f)
                    constraints_applied = _apply_medium_dict(model, medium_dict, config)
                    result.constraints_applied += constraints_applied
                    result.medium_name = medium_path.stem
                else:
                    warning_msg = (
                        f"Unsupported medium file format: {medium_path.suffix}"
                    )
                    logger.warning(warning_msg)
                    result.warnings.append(warning_msg)
            except Exception as e:
                error_msg = f"Failed to load medium file {medium_path}: {e}"
                logger.error(error_msg)
                result.errors.append(error_msg)
        else:
            error_msg = f"Medium file not found: {medium_path}"
            logger.error(error_msg)
            result.errors.append(error_msg)

    else:
        error_msg = f"Unsupported medium identifier type: {type(medium_identifier)}"
        logger.error(error_msg)
        result.errors.append(error_msg)


def _apply_medium_dict(
    model: ThermoModel, medium_dict: dict[str, Any], config: MediumSetupConfig
) -> int:
    """Apply medium from dictionary specification."""
    constraints_applied = 0

    # Look for exchange constraints in various possible formats
    exchange_constraints = medium_dict.get("exchange_constraints", [])
    if not exchange_constraints:
        exchange_constraints = medium_dict.get("constraints", [])
    if not exchange_constraints:
        exchange_constraints = medium_dict.get("reactions", [])

    for constraint in exchange_constraints:
        try:
            if isinstance(constraint, dict):
                rxn_id = constraint.get("reaction_id") or constraint.get("id")
                lower_bound = constraint.get("lower_bound", 0.0)
                upper_bound = constraint.get(
                    "upper_bound", config.default_secretion_bound
                )

                if rxn_id and rxn_id in model.reactions:
                    rxn = model.reactions.get_by_id(rxn_id)
                    rxn.lower_bound = lower_bound
                    rxn.upper_bound = upper_bound
                    constraints_applied += 1
                    logger.debug(
                        f"Applied constraint {rxn_id}: [{lower_bound}, {upper_bound}]"
                    )

        except Exception as e:
            logger.warning(f"Failed to apply constraint {constraint}: {e}")

    return constraints_applied


def _apply_carbon_source(
    model: ThermoModel, config: MediumSetupConfig, result: MediumSetupResult
) -> bool:
    """Apply carbon source constraints."""
    if not config.carbon_source_exchange_id:
        return False

    carbon_id = config.carbon_source_exchange_id

    if carbon_id not in model.reactions:
        warning_msg = f"Carbon source reaction not found: {carbon_id}"
        logger.warning(warning_msg)
        result.warnings.append(warning_msg)
        return False

    carbon_rxn = model.reactions.get_by_id(carbon_id)

    # Apply carbon uptake rate if specified
    if config.carbon_uptake_rate is not None:
        carbon_rxn.lower_bound = config.carbon_uptake_rate
        logger.info(
            f"Set carbon source {carbon_id} uptake: {config.carbon_uptake_rate}"
        )
    # Ensure carbon source allows uptake
    elif carbon_rxn.lower_bound >= -EPSILON:
        carbon_rxn.lower_bound = config.default_uptake_bound
        logger.info(f"Opened carbon source {carbon_id} with default uptake bound")

    # Ensure secretion is allowed
    if carbon_rxn.upper_bound < EPSILON:
        carbon_rxn.upper_bound = config.default_secretion_bound

    logger.info(
        f"Carbon source {carbon_id} bounds: [{carbon_rxn.lower_bound}, {carbon_rxn.upper_bound}]"
    )

    return True


def _apply_oxygen_source(
    model: ThermoModel, config: MediumSetupConfig, result: MediumSetupResult
) -> bool:
    """Apply oxygen source constraints."""
    if not config.oxygen_exchange_id:
        return False

    oxygen_id = config.oxygen_exchange_id

    if oxygen_id not in model.reactions:
        warning_msg = f"Oxygen exchange reaction not found: {oxygen_id}"
        logger.warning(warning_msg)
        result.warnings.append(warning_msg)
        return False

    oxygen_rxn = model.reactions.get_by_id(oxygen_id)
    oxygen_rxn.lower_bound = config.oxygen_uptake_rate

    logger.info(
        f"Set oxygen source {oxygen_id} bounds: [{oxygen_rxn.lower_bound}, {oxygen_rxn.upper_bound}]"
    )

    return True


def _apply_additional_secretions(
    model: ThermoModel, config: MediumSetupConfig, result: MediumSetupResult
) -> int:
    """Apply additional secretion constraints."""
    secretions_applied = 0

    for secretion_id in config.additional_secretion_ids:
        try:
            if secretion_id in model.reactions:
                secretion_rxn = model.reactions.get_by_id(secretion_id)

                # Open secretion if not already open
                if secretion_rxn.upper_bound < config.default_secretion_bound:
                    secretion_rxn.upper_bound = config.default_secretion_bound
                    secretions_applied += 1
                    logger.debug(f"Opened secretion: {secretion_id}")
            else:
                warning_msg = f"Secretion reaction not found: {secretion_id}"
                logger.warning(warning_msg)
                result.warnings.append(warning_msg)

        except Exception as e:
            warning_msg = f"Failed to apply secretion {secretion_id}: {e}"
            logger.warning(warning_msg)
            result.warnings.append(warning_msg)

    if secretions_applied > 0:
        logger.info(f"Opened {secretions_applied} additional secretions")

    return secretions_applied


def _validate_medium_application(
    model: ThermoModel, config: MediumSetupConfig
) -> list[str]:
    """Validate medium application."""
    warnings = []

    # Validate carbon source if requested
    if config.validate_carbon_source and config.carbon_source_exchange_id:
        carbon_id = config.carbon_source_exchange_id

        if carbon_id in model.reactions:
            carbon_rxn = model.reactions.get_by_id(carbon_id)

            # Check if carbon source allows uptake
            if carbon_rxn.lower_bound >= -EPSILON:
                warnings.append(
                    f"Carbon source {carbon_id} may not allow sufficient uptake"
                )
        else:
            warnings.append(f"Specified carbon source {carbon_id} not found in model")

    # Check for essential nutrients (basic validation)
    if config.validate_essential_nutrients:
        exchanges, _ = model.classify_boundary_reactions()
        open_uptakes = [rxn.id for rxn in exchanges if rxn.lower_bound < -EPSILON]

        if len(open_uptakes) < 5:  # Arbitrary threshold for "minimal" medium
            warnings.append(
                f"Very few uptake reactions open ({len(open_uptakes)}). "
                "Medium may be incomplete for growth."
            )

    return warnings


def _generate_exchange_summary(model: ThermoModel) -> dict[str, Any]:
    """Generate summary of exchange reaction states.

    Counts environmental exchanges only. Intracellular sinks and demands are
    reported separately instead of being folded into ``total_exchanges``,
    where they used to inflate Recon3D's exchange count by 246.
    """
    exchanges, internal_boundaries = model.classify_boundary_reactions()

    uptake_reactions = []
    secretion_reactions = []
    bidirectional_reactions = []
    closed_reactions = []

    for rxn in exchanges:
        lower, upper = rxn.lower_bound, rxn.upper_bound

        if abs(lower) < EPSILON and abs(upper) < EPSILON:
            closed_reactions.append(rxn.id)
        elif lower < -EPSILON and upper > EPSILON:
            bidirectional_reactions.append(rxn.id)
        elif lower < -EPSILON:
            uptake_reactions.append(rxn.id)
        elif upper > EPSILON:
            secretion_reactions.append(rxn.id)

    return {
        "total_exchanges": len(exchanges),
        "uptake_only": len(uptake_reactions),
        "secretion_only": len(secretion_reactions),
        "bidirectional": len(bidirectional_reactions),
        "closed": len(closed_reactions),
        "uptake_reactions": uptake_reactions,
        "secretion_reactions": secretion_reactions,
        "bidirectional_reactions": bidirectional_reactions,
        "internal_boundary_reactions": len(internal_boundaries),
        "internal_boundary_open_for_supply": sorted(
            r.id for r in internal_boundaries if r.lower_bound < -EPSILON
        ),
    }
