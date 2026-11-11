# src/stoika/analysis/__init__.py
"""
Analysis methods for stoika models.
Aggregates variability analysis, relaxation, IIS diagnostics, and yield analysis.
"""

# --- 1. Unified Variability Analysis System ---
# --- 2. IIS / Infeasibility Diagnostics (NEW) ---
from .iis import (
    extract_iis_info,
    print_enhanced_iis_diagnostics,
)

# --- 3. Medium Augmentation ---
from .medium_augmentation import (
    MediumApplicationStrategy,
    apply_medium_augmentation_from_alternatives,
    find_alternative_minimal_medium_sets,
)

# --- 5. Relaxation ---
from .relaxation import (
    ThermoRelaxationApplicationStrategy,
    apply_relaxation_solution_to_model,
    find_alternative_constrained_slack_relaxations,
    relax_dg_prime_o_r,
)

# --- 6. General Utilities (Solving) ---
from .utils import (
    solve_problem,
)
from .variability_analysis import (
    ResourceMonitor,
    # Utility classes
    VariableMapper,
    VVACache,
    # Session management
    VVASession,
    # Analysis and export
    analyze_vva_results,
    export_vva_results,
    flux_variability_analysis,
    gibbs_energy_std_variability_analysis,
    gibbs_energy_variability_analysis,
    log_concentration_variability_analysis,
    run_vva_with_profiling,
    # Main analysis functions
    variable_variability_analysis,
)

# --- 7. Yield Analysis ---
from .yield_analysis import (
    generate_yield_constraints,
    get_model_objective_value_for_yield,
)

# Short aliases
fva = flux_variability_analysis
vva = variable_variability_analysis

__all__ = [
    # Variability Analysis
    "variable_variability_analysis",
    "flux_variability_analysis",
    "log_concentration_variability_analysis",
    "gibbs_energy_variability_analysis",
    "gibbs_energy_std_variability_analysis",
    "VVASession",
    "run_vva_with_profiling",
    "VariableMapper",
    "ResourceMonitor",
    "VVACache",
    "analyze_vva_results",
    "export_vva_results",
    # IIS Diagnostics
    "extract_iis_info",
    "print_enhanced_iis_diagnostics",
    # Short aliases
    "fva",
    "vva",
    # Yield
    "generate_yield_constraints",
    "get_model_objective_value_for_yield",
    # Relaxation
    "relax_dg_prime_o_r",
    "find_alternative_constrained_slack_relaxations",
    "apply_relaxation_solution_to_model",
    "ThermoRelaxationApplicationStrategy",
    # Utilities
    "solve_problem",
    # Medium Augmentation
    "find_alternative_minimal_medium_sets",
    "apply_medium_augmentation_from_alternatives",
    "MediumApplicationStrategy",
]
