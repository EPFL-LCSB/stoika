"""stoika: High-performance Thermodynamics-based Flux Analysis."""

import logging

# Version of the stoika package
__version__ = "0.1.0-alpha.2"

logger = logging.getLogger(__name__)
if not logger.hasHandlers():  # Add a default null handler
    logger.addHandler(logging.NullHandler())

__all__ = ["__version__", "logger"]
