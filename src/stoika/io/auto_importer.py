# src/stoika/io/auto_importer.py
"""
Auto-detection model importer that determines file format and uses appropriate importer.
"""

import logging
from pathlib import Path
from typing import TYPE_CHECKING, Optional, Union

from stoika.utils.exceptions import ModelError

if TYPE_CHECKING:
    from stoika.core.base_metabolic_model import BaseMetabolicModel
    from stoika.core.thermo_model import ThermoModel

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


def load_model_auto_detect(
    filepath: Union[str, Path], model_id_override: Optional[str] = None
) -> Union["BaseMetabolicModel", "ThermoModel"]:
    """
    Auto-detect file format and load model using the appropriate importer.

    Supports:
    - JSON files (.json) -> json_importer.load_model_from_json
    - SBML files (.xml, .sbml) -> sbml_importer.load_cobra_model_from_sbml
    - MATLAB files (.mat) -> mat_importer.load_model_from_mat

    Args:
        filepath: Path to the model file
        model_id_override: Optional custom model ID

    Returns:
        BaseMetabolicModel or ThermoModel instance

    Raises:
        FileNotFoundError: If the file doesn't exist
        ValueError: If the file format is not supported
        ModelError: If the file cannot be loaded or parsed
    """
    if filepath is None:
        raise ValueError("Filepath cannot be None")

    path = Path(filepath)
    if not path.exists():
        raise FileNotFoundError(f"Model file not found: {filepath}")

    suffix = path.suffix.lower()
    logger.info(f"Auto-detecting format for: {path.name} (extension: {suffix})")

    try:
        if suffix == ".json":
            from stoika.io.json_importer import load_model_from_json

            logger.info("Using JSON importer")
            return load_model_from_json(str(filepath), model_id_override)

        elif suffix in [".xml", ".sbml"]:
            from stoika.io.sbml_importer import load_cobra_model_from_sbml

            logger.info("Using SBML importer")
            return load_cobra_model_from_sbml(str(filepath), model_id_override)

        elif suffix == ".mat":
            from stoika.io.mat_importer import load_model_from_mat

            logger.info("Using MATLAB importer")
            return load_model_from_mat(str(filepath), model_id_override)

        else:
            supported_formats = [".json", ".xml", ".sbml", ".mat"]
            raise ValueError(
                f"Unsupported file format: '{suffix}'. "
                f"Supported formats: {', '.join(supported_formats)}"
            )

    except Exception as e:
        if isinstance(e, (FileNotFoundError, ValueError)):
            raise
        else:
            logger.exception(f"Failed to load model from {filepath}")
            raise ModelError(f"Could not load model from {filepath}: {e}") from e


def get_supported_formats() -> list[str]:
    """
    Get list of supported model file formats.

    Returns:
        List of supported file extensions
    """
    return [".json", ".xml", ".sbml", ".mat"]


def is_supported_format(filepath: Union[str, Path]) -> bool:
    """
    Check if a file format is supported.

    Args:
        filepath: Path to check

    Returns:
        True if format is supported, False otherwise
    """
    suffix = Path(filepath).suffix.lower()
    return suffix in get_supported_formats()
