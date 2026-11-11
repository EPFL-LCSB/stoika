# src/stoika/thermo/__init__.py
"""
Thermodynamics submodule for stoika.

Single canonical curation path. The historic dual "replication" / "corrected"
modes were unified on 2026-05-12; see docs/legacy_comparison/thermo_audit_v1.md
for the audit that motivated the consolidation.
"""

from .calculations import (
    calculate_dg_prime_o_reaction,
    calculate_transformed_dgf_metabolite,
)
from .cc_basis import (
    CCBasis,
    IncompatibleCCBasisError,
    ReactionUncertaintyBasis,
    basis_provenance,
    build_reaction_uncertainty_basis,
    check_basis_compatibility,
    correlated_sigma,
    default_sigma_floor_kj,
    load_cc_basis,
    rmse_rc_floor_kj,
)
from .data import MetaboliteThermoData, ReactionThermoData
from .equilibrator import build_thermo_data_from_equilibrator
from .microspecies import (
    DEFAULT_P_MG,
    MICROSPECIES_ABSENT,
    MICROSPECIES_NOT_ATTEMPTED,
    MICROSPECIES_OK,
    MICROSPECIES_UNAVAILABLE,
    PATH_MICROSPECIES,
    PATH_PKA_LADDER,
    PATH_PROTON_CONVENTION,
    PATH_UNDEFINED,
    Microspecies,
    ensemble_composition,
    parse_microspecies,
    transform_kj,
)
from .preservation import ThermoDataPreserver
from .transform_uncertainty import (
    DEFAULT_PKA_SIGMA,
    microspecies_step_sensitivities,
    sensitivities_from_species,
    species_key,
)
from .units import (
    DEBYE_HUCKEL_B_PARAM,
    DEFAULT_TEMPERATURE_K,
    FARADAY_KJ_PER_VOLT_MOL,
    JOULES_PER_CAL,
    KJ_PER_KCAL,
    R_GAS_KJ_PER_MOL_K,
    STANDARD_LN10,
)

__all__ = [
    "DEBYE_HUCKEL_B_PARAM",
    "DEFAULT_PKA_SIGMA",
    "DEFAULT_P_MG",
    "DEFAULT_TEMPERATURE_K",
    "FARADAY_KJ_PER_VOLT_MOL",
    "JOULES_PER_CAL",
    "KJ_PER_KCAL",
    "MICROSPECIES_ABSENT",
    "MICROSPECIES_NOT_ATTEMPTED",
    "MICROSPECIES_OK",
    "MICROSPECIES_UNAVAILABLE",
    "PATH_MICROSPECIES",
    "PATH_PKA_LADDER",
    "PATH_PROTON_CONVENTION",
    "PATH_UNDEFINED",
    "R_GAS_KJ_PER_MOL_K",
    "STANDARD_LN10",
    "CCBasis",
    "IncompatibleCCBasisError",
    "MetaboliteThermoData",
    "Microspecies",
    "ReactionThermoData",
    "ReactionUncertaintyBasis",
    "ThermoDataPreserver",
    "basis_provenance",
    "build_reaction_uncertainty_basis",
    "build_thermo_data_from_equilibrator",
    "calculate_dg_prime_o_reaction",
    "calculate_transformed_dgf_metabolite",
    "check_basis_compatibility",
    "correlated_sigma",
    "default_sigma_floor_kj",
    "ensemble_composition",
    "load_cc_basis",
    "microspecies_step_sensitivities",
    "parse_microspecies",
    "rmse_rc_floor_kj",
    "sensitivities_from_species",
    "species_key",
    "transform_kj",
]
