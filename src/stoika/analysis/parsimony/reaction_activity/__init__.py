# File: src/stoika/analysis/reaction_activity/__init__.py
"""
Reaction Activity Analysis Module
==================================

Provides comprehensive tools for analyzing reaction usage patterns in metabolic models:

Main Analysis Functions:
    - persistent_variable_scan: Two-phase MIN classification and directionality analysis
    - persistent_variable_backbone_scan: Backbone analysis using OR constraints
    - find_alternative_activity_states: Enumerate alternative minimal activity configurations (no-good-cut iterative parsimony)
    - find_single_activity_config: Find single optimal activity configuration

Progress Tracking:
    - PersistentScanProgressTracker: Enhanced progress tracking for persistent scans
    - MINProgressTracker: Specialized tracker for MIN classification

Configuration:
    - BINARY_MILP_CONFIG: Default solver configuration for scanning operations

Example Usage:
    >>> from stoika.analysis.parsimony.reaction_activity import persistent_variable_scan
    >>> results = persistent_variable_scan(
    ...     thermo_model=model,
    ...     objective_reaction_ids=reaction_ids,
    ...     solver_prototype=solver,
    ...     cardinality_optimality_gap=0,
    ... )
    >>> always_present, always_absent, optional, z_star = results
"""

from __future__ import annotations

from .alternative_states import (
    DEFAULT_ACTIVITY_WITNESS_EPSILON,
    create_activity_witness_constraints,
    create_activity_witness_indicators,  # deprecated alias, kept for compat
    find_alternative_activity_states,
    find_single_activity_config,
)
from .backbone_scan import persistent_variable_backbone_scan
from .master_solve import MasterSolveResult, solve_master_z_star
from .maxflip_enumeration import MaxFlipResult, maxflip_enumerate

# Main analysis functions
from .persistent_scan import persistent_variable_scan
from .strategy_runners import (
    BackboneResult,
    CertifiedSupersetResult,
    SupersetContext,
    backbone_by_maxflip_enumeration,
    backbone_by_probing,
    backbone_hybrid_lprefix_probe,
    backbone_hybrid_maxflip_probe,
    backbone_result_to_certified_superset,
    build_superset_context,
    certified_superset_to_backbone_result,
    certify_residual_active,
    run_superset_strategy,
    solve_certified_superset,
)

# Progress tracking utilities
from .progress import (
    PersistentScanProgressTracker,
    MINProgressTracker,
)

# Shared NU decoder (F1)
from .utils import (
    IncompletePrimalsError,
    decode_nu_solution,
)

# Canonical scan MILP config — single source of truth in solvers.config.
# Re-exported here for back-compat (the divergent analysis-layer copy was
# retired 2026-05-28 to remove a same-name-different-object clash).
from stoika.solvers.config import BINARY_MILP_CONFIG

# Validation (for advanced users who need it directly)
from .validation import (
    DEFAULT_BINARY_VAR_TOLERANCE,
    DEFAULT_FLUX_ACTIVITY_VALIDATION_THRESHOLD,
    DEFAULT_VALIDATION_FEASIBILITY_TOLERANCE,
    MINIMUM_EPSILON,
    validate_solution_feasibility,
)

# ============================================================================
# Backward Compatibility Aliases
# ============================================================================
# These maintain compatibility with code that used the old single-file structure

# Private function aliases (used internally by other modules)
_validate_solution_feasibility = validate_solution_feasibility

# Import utility functions that were previously in the main module.
# `create_coupling_constraints_batch` is a deprecated alias of
# `create_activity_witness_constraints`; kept here so external callers
# importing the old name continue to work (with a DeprecationWarning).
from .alternative_states import (
    create_coupling_constraints_batch as _create_coupling_constraints_batch,
)
from .progress import (
    create_enhanced_progress_callback as _create_enhanced_progress_callback,
)
from .utils import (
    chunked,
    compile_results_batch as _compile_results_batch,
    optimize_memory_usage as _optimize_memory_usage,
    save_json_atomic as _save_json_atomic,
    validate_scan_results as _validate_scan_results,
)

# Version info
__version__ = "1.0.0"
__author__ = "stoika Team"

# Public API
__all__ = [
    # Main analysis functions
    "persistent_variable_scan",
    "persistent_variable_backbone_scan",
    "find_alternative_activity_states",
    "find_single_activity_config",
    # Master parsimony solve
    "solve_master_z_star",
    "MasterSolveResult",
    # MaxFlip enumeration (new-flip objective, Φ ≥ 1 proof)
    "maxflip_enumerate",
    "MaxFlipResult",
    # Backbone-identification strategy runners (uniform output schema)
    "BackboneResult",
    "backbone_by_probing",
    "backbone_by_maxflip_enumeration",
    "backbone_hybrid_lprefix_probe",
    "backbone_hybrid_maxflip_probe",
    # Certified active-superset (reachability framing) + adapters (F4)
    "CertifiedSupersetResult",
    "backbone_result_to_certified_superset",
    "certified_superset_to_backbone_result",
    "certify_residual_active",
    "solve_certified_superset",
    # Shared Stage-1-3 context split (guarantees one polytope G across strategies)
    "SupersetContext",
    "build_superset_context",
    "run_superset_strategy",
    # NU decoding (shared, strict-by-default; F1)
    "decode_nu_solution",
    "IncompletePrimalsError",
    # Activity-witness Big-M constraints (structural-zero enforcement)
    "create_activity_witness_constraints",
    "create_activity_witness_indicators",  # deprecated alias
    "DEFAULT_ACTIVITY_WITNESS_EPSILON",
    # Progress tracking
    "PersistentScanProgressTracker",
    "MINProgressTracker",
    # Configuration
    "BINARY_MILP_CONFIG",
    # Validation (advanced)
    "validate_solution_feasibility",
    "DEFAULT_VALIDATION_FEASIBILITY_TOLERANCE",
    "DEFAULT_BINARY_VAR_TOLERANCE",
    "DEFAULT_FLUX_ACTIVITY_VALIDATION_THRESHOLD",
    "MINIMUM_EPSILON",
    # Utilities (advanced)
    "chunked",
]
