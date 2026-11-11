"""CLI: build a stoika thermo-data JSON from a cobra model via eQuilibrator.

Parallels ``stoika-convert-thermodb`` but starts from an SBML / JSON cobra
model rather than a pickled .thermodb file. Output JSON is consumable by
``ThermoModel.load_thermo_data_from_dict`` (after a ``json.load``) on subsequent
runs, acting as a cache for the slow first-run eQuilibrator build.
"""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
import sys

import cobra

from stoika.cli.convert_thermodb import save_to_json
from stoika.thermo.equilibrator import build_thermo_data_from_equilibrator

logger = logging.getLogger("stoika.cli.build_thermodb_from_equilibrator")


def _load_model(path: Path) -> cobra.Model:
    suffix = path.suffix.lower()
    if suffix in {".xml", ".sbml"}:
        return cobra.io.read_sbml_model(str(path))
    if suffix == ".json":
        return cobra.io.load_json_model(str(path))
    if suffix in {".yml", ".yaml"}:
        return cobra.io.load_yaml_model(str(path))
    if suffix == ".mat":
        return cobra.io.load_matlab_model(str(path))
    msg = (
        f"Unsupported model file extension '{suffix}'. "
        "Expected one of: .xml, .sbml, .json, .yml, .yaml, .mat."
    )
    raise ValueError(msg)


def cli_main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Build a stoika-compatible thermo-data JSON from a cobra model "
            "using eQuilibrator's Component Contribution method."
        )
    )
    parser.add_argument(
        "--model",
        type=Path,
        required=True,
        help="Path to a cobra-readable model (.xml / .sbml / .json / .yaml / .mat).",
    )
    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help="Output JSON path for the thermo-data dict.",
    )
    parser.add_argument("--ph", type=float, default=7.5, help="Cytosolic pH.")
    parser.add_argument(
        "--ionic-strength",
        type=float,
        default=0.25,
        help="Ionic strength in M.",
    )
    parser.add_argument(
        "--pmg",
        type=float,
        default=3.0,
        help="Negative log10 of free [Mg2+].",
    )
    parser.add_argument(
        "--temperature",
        type=float,
        default=298.15,
        help="Temperature in Kelvin.",
    )
    parser.add_argument(
        "--rmse-inf",
        type=float,
        default=1.0e5,
        help="Uncertainty (kJ/mol) for reactions outside the CC model span.",
    )
    parser.add_argument(
        "--verbose",
        "-v",
        action="store_true",
        help="Enable INFO-level logging.",
    )
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )

    try:
        model = _load_model(args.model)
    except (FileNotFoundError, ValueError) as exc:
        logger.error("Failed to load model from %s: %s", args.model, exc)
        sys.exit(1)

    thermo_data = build_thermo_data_from_equilibrator(
        model,
        p_h=args.ph,
        ionic_strength_m=args.ionic_strength,
        p_mg=args.pmg,
        temperature_k=args.temperature,
        rmse_inf_kj=args.rmse_inf,
    )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    save_to_json(thermo_data, args.output)
    logger.info(
        "Wrote eQuilibrator thermo-data for %d metabolites to %s",
        len(thermo_data["metabolites"]),
        args.output,
    )


if __name__ == "__main__":
    cli_main()
