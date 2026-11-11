# /src/stoika/io/__init__.py
"""
Input/Output functionalities for stoika.
"""

from .json_importer import load_model_from_json
from .json_exporter import save_json_model
from .medium import load_medium_from_file
from .sbml_importer import from_cobra_model, load_cobra_model_from_sbml
from .mat_importer import load_model_from_mat
from .auto_importer import (
    load_model_auto_detect,
    get_supported_formats,
    is_supported_format,
)
from .thermodb_importer import load_thermodb_to_dict

# Convenience aliases
load_model = load_model_auto_detect  # Main entry point

__all__ = [
    # Auto-detection (recommended)
    "load_model_auto_detect",
    "load_model",  # alias
    "get_supported_formats",
    "is_supported_format",
    # Format-specific importers
    "load_model_from_json",
    "load_cobra_model_from_sbml",
    "from_cobra_model",
    "load_model_from_mat",
    # Other functionality
    "load_medium_from_file",
    "save_json_model",
    "load_thermodb_to_dict",
]
