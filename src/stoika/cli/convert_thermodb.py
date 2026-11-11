# src/stoika/cli/convert_thermodb.py
import argparse
import json
from pathlib import Path
import sys
from typing import Any  # Added Union, List

import numpy as np  # Import numpy

# Import the loader from your package's io module
from stoika.io.thermodb_importer import load_thermodb_to_dict


def convert_numpy_types_to_python(data: Any) -> Any:
    """
    Recursively converts NumPy types in a data structure to native Python types
    to make it JSON serializable.
    """
    if isinstance(data, np.integer):  # Catches np.int32, np.int64, etc.
        return int(data)
    if isinstance(data, np.floating):  # Catches np.float32, np.float64, etc.
        return float(data)
    if isinstance(data, np.ndarray):
        return [
            convert_numpy_types_to_python(item) for item in data.tolist()
        ]  # Convert array to list
    if isinstance(data, np.bool_):
        return bool(data)
    if isinstance(data, dict):
        return {
            key: convert_numpy_types_to_python(value) for key, value in data.items()
        }
    if isinstance(data, (list, tuple)):
        return [convert_numpy_types_to_python(item) for item in data]
    # Add other specific numpy types if encountered, e.g. np.str_
    if isinstance(data, np.str_):
        return str(data)
    return data


def save_to_json(data: dict[str, Any], json_filepath: Path) -> None:
    """Saves a Python dictionary to a JSON file after converting NumPy types."""
    data_for_json = convert_numpy_types_to_python(data)  # Convert before saving

    with open(json_filepath, "w", encoding="utf-8") as f:
        json.dump(data_for_json, f, indent=4, ensure_ascii=False)


def cli_main() -> None:
    parser = argparse.ArgumentParser(
        description="Convert a pytfa .thermodb file to a JSON file."
    )
    parser.add_argument(
        "input_thermodb", type=Path, help="Path to the input .thermodb file"
    )
    parser.add_argument("output_json", type=Path, help="Path for the output .json file")
    args = parser.parse_args()

    try:
        thermo_database_dict = load_thermodb_to_dict(args.input_thermodb)
        save_to_json(thermo_database_dict, args.output_json)
    except FileNotFoundError:
        sys.exit(1)
    except Exception:
        sys.exit(1)


if __name__ == "__main__":
    cli_main()
