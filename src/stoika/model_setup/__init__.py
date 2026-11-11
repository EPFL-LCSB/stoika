# src/stoika/model_setup/__init__.py
"""
Model setup utilities for preparing metabolic models for analysis.

This package provides modular tools for:
- Thermodynamic model initialization and setup
- Medium application and validation
- Feasibility checking and diagnostics
- Thermodynamic relaxation handling
- Model preparation workflows

These utilities are designed to be reusable across different analysis workflows
including custom model analysis pipelines.
"""

# Core thermodynamic setup functions
# Feasibility checking functions
from .feasibility_checker import (
    FeasibilityCheckContext,
    FeasibilityResult,
    FeasibilityStatus,
    InfeasibilityType,
    check_model_feasibility,
    quick_feasibility_check,
    resolve_comprehensive_feasibility,
)

# Medium setup functions
from .medium_setup import (
    MediumSetupConfig,
    MediumSetupResult,
    apply_medium,
)

# Relaxation handling functions
from .relaxation_handler import (
    RelaxationConfig,
    RelaxationResult,
    RelaxationStrategy,
    apply_simple_relaxation,
    apply_thermodynamic_relaxation,
    check_relaxation_necessity,
)
from .thermo_setup import (
    LOW_THERMO_COVERAGE_WARN_FRACTION,
    ThermoSetupConfig,
    ThermoSetupResult,
    assert_thermodynamic_instance,
    create_thermo_config_from_dict,
    describe_thermodynamic_instance,
    initialize_thermo_model,
    setup_thermo_model,
)

__all__ = [
    # Thermodynamic setup
    "setup_thermo_model",
    "initialize_thermo_model",
    "create_thermo_config_from_dict",
    "ThermoSetupConfig",
    "ThermoSetupResult",
    # The FBA-as-TFBA gate (finding F1). Exported because callers that build a
    # ThermoModel by hand -- measurement scripts and other workflows -- do not go through setup_thermo_model and would
    # otherwise have no way to ask "is this thing actually thermodynamic?".
    "assert_thermodynamic_instance",
    "describe_thermodynamic_instance",
    "LOW_THERMO_COVERAGE_WARN_FRACTION",
    # Medium setup
    "apply_medium",
    "apply_simple_medium",
    "MediumSetupConfig",
    "MediumSetupResult",
    # Feasibility checking
    "check_model_feasibility",
    "resolve_comprehensive_feasibility",
    "quick_feasibility_check",
    "FeasibilityCheckContext",
    "FeasibilityResult",
    "FeasibilityStatus",
    "InfeasibilityType",
    # Relaxation handling
    "apply_thermodynamic_relaxation",
    "apply_simple_relaxation",
    "check_relaxation_necessity",
    "RelaxationConfig",
    "RelaxationResult",
    "RelaxationStrategy",
]

# Version info
__version__ = "1.0.0"
__author__ = "stoika Contributors"
