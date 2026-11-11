# src/stoika/utils/__init__.py
"""Utility functions for stoika."""

from .exceptions import (
    ConfigurationError,  # If you add it
    ModelError,
    OptimizationError,
    StoikaError,
    SolverError,
    ThermodynamicDataError,
)
from .logging import get_stoika_logger, setup_logger
from .model_bounds import clamp_loaded_bounds
from .model_preparation import load_prepare_and_ensure_thermo_feasible  # NEW
from .model_utils import get_exchange_reactions, map_compounds_to_exchange_ids  # NEW
from .numerics import (
    BIGM,
    BIGM_DG,
    BIGM_DG_LARGE,
    BIGM_DG_LARGE_THRESHOLD,
    EPSILON,
    INF_THERMO,
    JOULES_PER_CAL,
)
from .threads import detect_available_threads, split_threads

__all__ = [
    "BIGM",
    "BIGM_DG",
    "BIGM_DG_LARGE",
    "BIGM_DG_LARGE_THRESHOLD",
    "EPSILON",
    "INF_THERMO",
    "JOULES_PER_CAL",
    "detect_available_threads",
    "split_threads",
    "ConfigurationError",
    "ModelError",
    "OptimizationError",
    "StoikaError",
    "SolverError",
    "ThermodynamicDataError",
    "clamp_loaded_bounds",
    "get_exchange_reactions",  # NEW
    "get_stoika_logger",
    "load_prepare_and_ensure_thermo_feasible",  # NEW
    "map_compounds_to_exchange_ids",
    "setup_logger",
]
