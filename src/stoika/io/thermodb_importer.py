# src/stoika/io/thermodb_importer.py
"""
Importer for .thermodb thermodynamic database files.
These files are typically zlib-compressed and pickled Python dictionaries.
"""

from pathlib import Path
import pickle
from typing import (
    Any,
)  # Use Dict from typing for older Python compatibility if needed
import zlib

from stoika.utils.exceptions import (
    ThermodynamicDataError,
)  # Or a more general IOError


def load_thermodb_to_dict(filepath: str | Path) -> dict[str, Any]:
    """
    Loads a zlib-compressed, pickled .thermodb file into a Python dictionary.

    Args:
        filepath: Path to the .thermodb file.

    Returns:
        The loaded database as a Python dictionary.

    Raises:
        FileNotFoundError: If the file does not exist.
        ThermodynamicDataError: If there's an issue decompressing or unpickling.

    """
    thermodb_filepath = Path(filepath)
    if not thermodb_filepath.exists():
        msg = f"Thermodynamic database file not found: {thermodb_filepath}"
        raise FileNotFoundError(msg)

    try:
        with open(thermodb_filepath, "rb") as file:
            compressed_data = file.read()

        decompressed_data = zlib.decompress(compressed_data)
        # Security note: Only unpickle data from trusted sources.
        # For a package utility, this is generally acceptable if the user provides the file.
        database = pickle.loads(decompressed_data)  # noqa: S301 - Deserializing user-provided data

        if not isinstance(database, dict):
            msg = (
                f"Loaded .thermodb file ({filepath}) did not result in a dictionary. "
                f"Actual type: {type(database)}"
            )
            raise ThermodynamicDataError(msg)
        return database
    except zlib.error as e:
        msg = f"Error decompressing file '{filepath}'. It might not be a valid zlib-compressed .thermodb file."
        raise ThermodynamicDataError(msg) from e
    except pickle.UnpicklingError as e:
        msg = f"Error unpickling data from '{filepath}'. The file might be corrupted or not a valid pickle."
        raise ThermodynamicDataError(msg) from e
    except Exception as e:
        msg = f"An unexpected error occurred while loading '{filepath}': {e}"
        raise ThermodynamicDataError(msg) from e
