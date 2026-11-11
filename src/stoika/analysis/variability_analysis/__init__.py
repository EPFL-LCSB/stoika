# File: src/stoika/analysis/variability_analysis/__init__.py
"""
Variable Variability Analysis (VVA) module for thermodynamic models.

This module provides unified VVA functionality for thermodynamic models,
including fluxes, log concentrations, and Gibbs energies.
"""

# Core VVA functions
from .core import (
    variable_variability_analysis,
    flux_variability_analysis,
    log_concentration_variability_analysis,
    gibbs_energy_variability_analysis,
    gibbs_energy_std_variability_analysis,
    VariableMapper,  # <<< ADDED VariableMapper from .core
)

# Application functions
from .application import (
    apply_variability_results,
    apply_flux_vva_results,
    apply_concentration_vva_results,
    apply_gibbs_vva_results,
    apply_submodel_vva_results,
    diagnose_vva_storage,
    diagnose_vva_application_issue,
    print_vva_diagnosis,
    tighten_flux_bounds_via_fva,
)

# Session management
from .sessions import (  # <<< MODIFIED to import multiple
    VVASession,
    ResourceMonitor,  # <<< ADDED ResourceMonitor from .sessions
)

# Caching
from .caching import VVACache

# Preprocessing (topology + bound propagation + subset coupling)
from .preprocessing import (
    FVAPreprocessingResult,
    compute_connected_components,
    compute_subset_envelope,
    expand_subset_envelopes,
    preprocess_for_fva,
    propagate_bounds_via_mass_balance,
)

# Analysis utilities
from .utils import (
    analyze_vva_results,
    export_vva_results,
    run_vva_with_profiling,
    VariableType,
    VariableTarget,
)

__all__ = [
    # Core VVA
    "variable_variability_analysis",
    "flux_variability_analysis",
    "log_concentration_variability_analysis",
    "gibbs_energy_variability_analysis",
    "gibbs_energy_std_variability_analysis",
    "VariableMapper",  # <<< ADDED to __all__
    # Application
    "apply_variability_results",
    "apply_flux_vva_results",
    "apply_concentration_vva_results",
    "apply_gibbs_vva_results",
    "apply_submodel_vva_results",
    "diagnose_vva_storage",
    "diagnose_vva_application_issue",
    "print_vva_diagnosis",
    "tighten_flux_bounds_via_fva",
    # Session management
    "VVASession",
    "ResourceMonitor",  # <<< ADDED to __all__
    # Data management
    "VVACache",
    # Preprocessing
    "FVAPreprocessingResult",
    "compute_connected_components",
    "compute_subset_envelope",
    "expand_subset_envelopes",
    "preprocess_for_fva",
    "propagate_bounds_via_mass_balance",
    # Utilities
    "analyze_vva_results",
    "export_vva_results",
    "run_vva_with_profiling",
    "VariableType",
    "VariableTarget",
]

# Version info
__version__ = "1.0.0"  # Or your actual version for this sub-package
__author__ = "stoika Development Team"
