# src/stoika/io/medium.py
import csv
import json
import logging
from pathlib import Path

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


def load_medium_from_file(filepath: str | Path) -> dict[str, tuple[float, float]]:
    """
    Loads a medium definition from a file (CSV, TSV, or JSON).

    CSV/TSV format (header required):
        reaction_id,lower_bound,upper_bound
        EX_glc__D_e,-10,0
        EX_o2_e,-20,0
        EX_lac__L_e,0,10 # Example of a secretion

    JSON format:
        {
            "EX_glc__D_e": [-10, 0],
            "EX_o2_e": [-20, 0],
            "EX_lac__L_e": [0, 10]
        }
    """
    path = Path(filepath)
    if not path.exists():
        msg = f"Medium file not found: {filepath}"
        raise FileNotFoundError(msg)

    medium_definition: dict[str, tuple[float, float]] = {}
    expected_columns_csv = ["reaction_id", "lower_bound", "upper_bound"]

    if path.suffix.lower() in [".csv", ".tsv"]:
        delimiter = "," if path.suffix.lower() == ".csv" else "\t"
        try:
            with open(path, encoding="utf-8-sig") as f:
                reader = csv.DictReader(f, delimiter=delimiter)
                if not reader.fieldnames:
                    msg = f"CSV/TSV file {filepath} is empty or has no header."
                    raise ValueError(
                        msg
                    )

                actual_columns = [col.strip().lower() for col in reader.fieldnames]
                normalized_expected_columns = [
                    col.lower() for col in expected_columns_csv
                ]

                if not all(
                    ecol in actual_columns for ecol in normalized_expected_columns
                ):
                    missing_cols = [
                        ecol
                        for ecol in normalized_expected_columns
                        if ecol not in actual_columns
                    ]
                    msg = f"CSV/TSV file {filepath} must contain columns (case-insensitive): {', '.join(expected_columns_csv)}. Missing: {', '.join(missing_cols)}"
                    raise ValueError(
                        msg
                    )

                col_map = {
                    ecol: reader.fieldnames[actual_columns.index(ecol)]
                    for ecol in normalized_expected_columns
                }

                for i, row in enumerate(reader):
                    try:
                        rxn_id_val = row.get(col_map["reaction_id"])
                        lb_val = row.get(col_map["lower_bound"])
                        ub_val = row.get(col_map["upper_bound"])

                        if not rxn_id_val or not rxn_id_val.strip():
                            logger.warning(
                                f"Skipping row {i + 2} in {filepath}: empty reaction_id."
                            )
                            continue
                        if lb_val is None or ub_val is None:
                            logger.warning(
                                f"Skipping row {i + 2} for {rxn_id_val} in {filepath}: missing lower or upper bound."
                            )
                            continue

                        rxn_id = rxn_id_val.strip()
                        lb = float(lb_val)
                        ub = float(ub_val)

                        if lb > ub:
                            logger.warning(
                                f"In medium file {filepath} for {rxn_id} (row {i + 2}): lower_bound ({lb}) > upper_bound ({ub}). Using as is, check definition."
                            )
                            # Decided against auto-swapping here, user should fix their file.
                        medium_definition[rxn_id] = (lb, ub)
                    except ValueError as e_val:
                        logger.warning(
                            f"Skipping invalid row {i + 2} in {filepath} (reaction: {rxn_id_val if rxn_id_val else 'N/A'}). Error: {e_val}"
                        )
                        continue
                    except KeyError as e_key:
                        logger.warning(
                            f"Skipping row {i + 2} in {filepath} due to missing column: {e_key}. Row content: {row}"
                        )
                        continue
        except Exception as e:
            msg = f"Error reading medium file {filepath}: {e}"
            raise OSError(msg) from e

    elif path.suffix.lower() == ".json":
        try:
            with open(path, encoding="utf-8") as f:
                data = json.load(f)
            if not isinstance(data, dict):
                msg = "JSON medium definition must be a dictionary (reaction_id: [lb, ub])."
                raise ValueError(
                    msg
                )
            for rxn_id, bounds in data.items():
                if not isinstance(bounds, list) or len(bounds) != 2:
                    logger.warning(
                        f"Skipping invalid bounds for {rxn_id} in {filepath}. Expected list of 2 floats."
                    )
                    continue
                try:
                    lb = float(bounds[0])
                    ub = float(bounds[1])
                    if lb > ub:
                        logger.warning(
                            f"In JSON medium file {filepath} for {rxn_id}: lower_bound ({lb}) > upper_bound ({ub}). Using as is, check definition."
                        )
                    medium_definition[rxn_id.strip()] = (lb, ub)
                except ValueError as e_val_json:
                    logger.warning(
                        f"Skipping invalid bounds for {rxn_id} in {filepath}. Error: {e_val_json}"
                    )
                    continue
        except Exception as e:
            msg = f"Error reading JSON medium file {filepath}: {e}"
            raise OSError(msg) from e
    else:
        msg = f"Unsupported file format for medium definition: {path.suffix}. Supported: .csv, .tsv, .json"
        raise ValueError(
            msg
        )

    logger.info(
        f"Loaded medium definition for {len(medium_definition)} reactions from {filepath}."
    )
    return medium_definition
