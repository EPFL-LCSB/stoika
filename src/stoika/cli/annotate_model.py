r"""CLI: patch resolver-visible metabolite identifiers into ``met.annotation``.

Two routes, dispatched on the input file suffix.

**SBML** (``.xml`` / ``.sbml``) — unchanged behaviour. For models that ship with
BiGG-style metabolite IDs but stripped RDF annotation blocks, this transcribes
the canonical BiGG ID out of ``met.id`` and writes it to
``met.annotation['bigg.metabolite']`` via ``cobra.io.read_sbml_model`` ->
``cobra.io.write_sbml_model``.

**JSON** (``.json``) — added 2026-08-10 for the honeybee-gut GEMs, whose
identifiers sit in ``met.notes`` (``KEGG Compound``, ``SEED Compound``,
``MetaNetX (MNX) Chemical``, ...) and under the non-standard annotation key
``seed_id``, neither of which the eQuilibrator resolver looks at. This route
edits the parsed JSON dict with the stdlib ``json`` module and never goes
through cobra, because a ``load_json_model`` -> ``save_json_model`` round-trip
is **lossy** for these files: measured on
``models/lactobacillus/Lactobacillus_apis_Hma11GF.json`` with cobra 0.29.1 it
drops nine top-level keys (including the whole ``thermo_data`` block), the
per-metabolite ``thermo``/``kind`` blocks and the per-reaction ``thermo``
blocks, taking the file from 3 283 781 B to 556 076 B. Use ``--verify`` to have
the CLI prove losslessness on the file it just wrote.

Usage:
    stoika-annotate-model \\
        --model models/shewanella/iSO783_raw.xml \\
        --output models/shewanella/iSO783/model.xml

    stoika-annotate-model \\
        --model models/lactobacillus/Lactobacillus_apis_Hma11GF.json \\
        --output models/lactobacillus/Lactobacillus_apis_Hma11GF_annotated.json \\
        --namespaces bigg.metabolite --verify

WARNING on ``--namespaces seed.compound``: it resolves NOTHING. eQuilibrator's
ModelSEED registry namespace is ``seed``, not ``seed.compound``, so a seed-only
annotation on these models resolves 0/662 metabolites — the same as no
annotation. Measured 2026-08-10; see ``stoika.utils.model_annotation``.

Re-run the eQuilibrator builder on the output file to get coverage:

    stoika-build-thermodb-from-equilibrator \\
        --model models/shewanella/iSO783/model.xml \\
        --output models/shewanella/iSO783/thermo.json \\
        --ph 7.0 --ionic-strength 0.25 --pmg 3.0 --temperature 303.15 -v

See ``stoika.utils.model_annotation`` for the underlying library
functions.
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
import sys

logger = logging.getLogger(__name__)

_SBML_SUFFIXES = {".xml", ".sbml"}
_JSON_SUFFIXES = {".json"}


def _build_parser() -> argparse.ArgumentParser:
    from stoika.utils.model_annotation import (
        DEFAULT_JSON_NAMESPACES,
        JSON_ANNOTATION_NAMESPACES,
    )

    parser = argparse.ArgumentParser(
        prog="stoika-annotate-model",
        description=(
            "Patch resolver-visible metabolite identifiers into met.annotation "
            "so that the eQuilibrator namespace resolver can match them. SBML "
            "input (.xml/.sbml): transcribes the BiGG ID out of met.id — use "
            "this for models that ship with meaningful IDs but stripped RDF "
            "annotation blocks (BioModels redistributions, MATLAB exports). "
            "JSON input (.json): lifts identifiers out of met.notes and out of "
            "non-standard annotation keys such as 'seed_id', editing the JSON "
            "dict directly so stoika-specific blocks survive. For models "
            "that already have proper annotations (iAF987 from BiGG, iML1515, "
            "yeast9), running this is without effect."
        ),
    )
    parser.add_argument(
        "--model",
        type=Path,
        required=True,
        help=(
            "Input model path: .xml / .sbml for the SBML route, "
            ".json for the JSON route."
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help=(
            "Output model path. Must not be the input path. The suffix of "
            "--model selects the route; --output is written in the same format."
        ),
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help=(
            "Replace any existing annotation entry for the namespaces being "
            "written. Default is to leave pre-existing annotations untouched."
        ),
    )
    parser.add_argument(
        "--namespaces",
        nargs="+",
        default=list(DEFAULT_JSON_NAMESPACES),
        choices=list(JSON_ANNOTATION_NAMESPACES),
        metavar="NS",
        help=(
            "JSON route only: which annotation namespaces to write. "
            f"Choices: {', '.join(JSON_ANNOTATION_NAMESPACES)}. "
            f"Default: {' '.join(DEFAULT_JSON_NAMESPACES)}."
        ),
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help=(
            "JSON route only: after writing, re-read both files, strip the "
            "annotation namespaces that were added, and require the result to "
            "be byte-identical to the input. Exits non-zero if it is not."
        ),
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Emit DEBUG-level logs.",
    )
    return parser


def _annotate_sbml(args: argparse.Namespace) -> int:
    """The original SBML path. Behaviour deliberately unchanged."""
    import cobra

    from stoika.utils.model_annotation import (
        populate_bigg_annotations_from_ids,
    )

    logger.info("Loading model: %s", args.model)
    model = cobra.io.read_sbml_model(str(args.model))
    logger.info(
        "Loaded model %r: %d metabolites, %d reactions",
        model.id,
        len(model.metabolites),
        len(model.reactions),
    )

    n_patched = populate_bigg_annotations_from_ids(model, overwrite=args.overwrite)
    logger.info("Patched %d/%d metabolites", n_patched, len(model.metabolites))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    cobra.io.write_sbml_model(model, str(args.output))
    logger.info("Wrote annotated model to: %s", args.output)
    return 0


def _annotate_json(args: argparse.Namespace) -> int:
    """The JSON path: dict-level edit, no cobra, optional losslessness proof."""
    from stoika.utils.model_annotation import (
        annotate_json_model_file,
        diff_json_models_ignoring_annotation,
    )

    logger.info("Annotating JSON model: %s", args.model)
    try:
        counts = annotate_json_model_file(
            args.model,
            args.output,
            namespaces=tuple(args.namespaces),
            overwrite=args.overwrite,
        )
    except ValueError:
        logger.exception("JSON annotation refused")
        return 2

    total = counts.pop("metabolites_total")
    touched = counts.pop("metabolites_touched")
    logger.info(
        "Annotated %d/%d metabolites (%s)",
        touched,
        total,
        ", ".join(f"{k}={v}" for k, v in counts.items()),
    )
    logger.info("Wrote annotated model to: %s", args.output)

    if args.verify:
        report = diff_json_models_ignoring_annotation(args.model, args.output)
        if report["lossless"]:
            logger.info(
                "LOSSLESS verified: stripping the added annotation keys from "
                "%s reproduces %s exactly (md5 %s, %d B in / %d B out).",
                args.output.name,
                args.model.name,
                report["src_md5"],
                report["src_bytes"],
                report["dst_bytes"],
            )
        else:
            logger.error(
                "LOSSLESS CHECK FAILED: %s differs from %s beyond the added "
                "annotations. First differences: %s",
                args.output,
                args.model,
                report.get("differences"),
            )
            return 1
    return 0


def cli_main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )

    if not args.model.is_file():
        logger.error("Input model not found: %s", args.model)
        return 2

    suffix = args.model.suffix.lower()
    if suffix in _SBML_SUFFIXES:
        if args.verify:
            logger.warning(
                "--verify is a JSON-route flag and is ignored for SBML input."
            )
        return _annotate_sbml(args)
    if suffix in _JSON_SUFFIXES:
        return _annotate_json(args)

    logger.error(
        "Unsupported model extension %r. Expected one of: %s.",
        suffix,
        ", ".join(sorted(_SBML_SUFFIXES | _JSON_SUFFIXES)),
    )
    return 2


if __name__ == "__main__":  # pragma: no cover
    sys.exit(cli_main())
