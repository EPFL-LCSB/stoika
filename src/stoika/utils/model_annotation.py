"""Patch BiGG-style metabolite IDs into the ``met.annotation`` dict so that
the eQuilibrator namespace resolver can match them.

Many published SBML models (BioModels redistributions, some MATLAB-exported
files, the LewisLabUCSD/iCHO3K reconciliation models) ship with meaningful
BiGG-style metabolite IDs (``glc__D_c``, ``M_h2o_c``, ``10fthf5glu[c]``,
etc.) but no explicit RDF annotation block. ``cobra.io.read_sbml_model``
parses those IDs into ``met.id`` correctly, but the annotation dict is
empty — and the eQuilibrator builder (``stoika.thermo.equilibrator``)
relies on ``met.annotation['bigg.metabolite']`` (or similar) to map
compounds to the eQuilibrator cache.

This module fixes the mapping by transcribing the canonical BiGG compound
ID out of ``met.id`` and writing it into ``met.annotation``. It is
explicitly NOT a full annotator: it does not look up KEGG, MetaNetX, or
ChEBI cross-references. It just makes sure the BiGG ID that's already
sitting in ``met.id`` is also reachable via ``met.annotation``.

Usage:
    from stoika.utils.model_annotation import populate_bigg_annotations_from_ids
    populate_bigg_annotations_from_ids(model)   # patches in place

Empirical impact (2026-05-14, eQuilibrator builds on 5 organisms):

    Model                Before patch    After patch
    Shewanella iSO783    0% mapped       87% mapped
    Rhodoferax iCR744    0% mapped       89% mapped
    iCHO2441 v2025       0% mapped       77% mapped
    iCHO3K v2025         0% mapped       75% mapped

For models that already have proper annotations (iAF987 from BiGG,
iML1515, yeast9), this is without effect.

A second, independent route handles **JSON models** whose identifiers live in
``met.notes`` or under a non-standard ``annotation`` key (``seed_id``): see
:func:`annotate_json_model_file`. That route never touches cobra — it edits the
parsed JSON dict directly, because a cobra JSON round-trip discards every
stoika-specific block in these files (measured; see the comment above
``_JSON_NOTE_SOURCES``).

Usage:
    from stoika.utils.model_annotation import annotate_json_model_file
    annotate_json_model_file(src, dst, namespaces=("bigg.metabolite",))
"""

from __future__ import annotations

import json
import logging
import re
from typing import TYPE_CHECKING

if TYPE_CHECKING:  # pragma: no cover
    from pathlib import Path

    import cobra

logger = logging.getLogger(__name__)

# Single-letter compartment suffixes used across BiGG models.  Order
# matters: longest patterns first so ``ce`` (cell envelope) is matched
# before ``c`` (cytosol).
_BIGG_COMPARTMENTS = (
    "erm", "ce", "er", "gm", "im", "lp", "mm", "vm",
    "c", "e", "g", "i", "l", "m", "n", "p", "r", "v", "x",
)

# SBML-safe identifier escapes used in many published models.  The SBML
# specification (Level 3 §3.1.7) restricts identifiers to a Latin1-compatible
# subset; characters like brackets and dots are encoded as ``__<dec>__``.
_SBML_ESCAPES = {
    "__91__": "[",   # left square bracket
    "__93__": "]",   # right square bracket
    "__40__": "(",
    "__41__": ")",
    "__45__": "-",
    "__46__": ".",
    "__47__": "/",
    "__43__": "+",
}

_BRACKET_COMPARTMENT_RE = re.compile(r"\[[a-z]{1,3}\]$")


def _strip_sbml_escapes(s: str) -> str:
    """Reverse the SBML-safe ``__<decimal>__`` escapes."""
    for esc, real in _SBML_ESCAPES.items():
        s = s.replace(esc, real)
    return s


def _strip_compartment_suffix(s: str) -> str:
    """Remove a trailing compartment from a metabolite ID."""
    bracket_match = _BRACKET_COMPARTMENT_RE.search(s)
    if bracket_match:
        return s[: bracket_match.start()]
    for comp in _BIGG_COMPARTMENTS:
        suffix = "_" + comp
        if s.endswith(suffix):
            return s[: -len(suffix)]
    return s


def canonical_bigg_id(met_id: str) -> str:
    """Extract the canonical BiGG compound ID from a model metabolite ID.

    Strips the BiGG ``M_`` prefix, reverses SBML-safe encoding, and
    removes the compartment suffix.  Returns the bare compound ID.

    Examples:
        ``M_glc__D_c``    -> ``glc__D``
        ``M_h2o_e``       -> ``h2o``
        ``10fthf5glu[c]`` -> ``10fthf5glu``
        ``ala__L_c``      -> ``ala__L``
    """
    s = met_id
    if s.startswith("M_"):
        s = s[2:]
    s = _strip_sbml_escapes(s)
    s = _strip_compartment_suffix(s)
    return s


def populate_bigg_annotations_from_ids(
    model: "cobra.Model",
    *,
    overwrite: bool = False,
) -> int:
    """Add ``bigg.metabolite`` annotations derived from ``met.id``.

    Args:
        model: a cobra model whose metabolites carry BiGG-style IDs.
        overwrite: if ``True``, replace any existing
            ``annotation['bigg.metabolite']`` value.

    Returns:
        Number of metabolites whose annotation was set or updated.
    """
    n_patched = 0
    for met in model.metabolites:
        if not isinstance(met.annotation, dict):
            met.annotation = {}

        if (not overwrite) and met.annotation.get("bigg.metabolite"):
            continue

        canonical = canonical_bigg_id(met.id)
        if not canonical:
            continue

        met.annotation["bigg.metabolite"] = canonical
        n_patched += 1

    logger.info(
        "populate_bigg_annotations_from_ids: patched %d/%d metabolites",
        n_patched,
        len(model.metabolites),
    )
    return n_patched


# ---------------------------------------------------------------------------
# JSON models: annotate at the dict level, never through cobra
# ---------------------------------------------------------------------------
#
# Why not ``cobra.io.load_json_model`` -> ``cobra.io.save_json_model``?
# Because that round-trip is LOSSY for the JSON models this route exists to
# serve. Measured on models/lactobacillus/Lactobacillus_apis_Hma11GF.json
# with cobra 0.29.1 (2026-08-10):
#
#     size            3_283_781 B  ->  556_076 B
#     top-level keys  DROPPED: solver, objective, variables, constraints,
#                     kind, thermo_data, temperature, min_ph, max_ph
#     metabolite keys DROPPED: thermo (662/662 mets), kind
#     reaction keys   DROPPED: thermo (850/903 rxns)
#
# ``cobra.io.model_to_dict`` emits only the attributes in its own schema, so
# every stoika-specific block is silently discarded. The SBML round-trip
# used by the ``.xml`` branch has its own record of destroying a model
# (iJN1462, see an unpublished measurement script).
#
# So the JSON route parses with the stdlib ``json`` module, mutates ONLY
# ``metabolite["annotation"]``, and re-serialises. All seven honeybee-gut GEMs
# re-serialise BYTE-IDENTICALLY through ``json.dumps(json.loads(raw))`` with
# default separators, which makes losslessness provable by hashing rather than
# assertable by inspection: strip the annotation keys this module added and the
# output must hash to the input.

# Metabolite ``notes`` keys -> eQuilibrator-resolvable annotation namespace.
# The notes values are semicolon-separated lists of accessions in these files
# (``"C00008;G11113"``), which is why the writer emits lists.
_JSON_NOTE_SOURCES: dict[str, tuple[str, ...]] = {
    "kegg.compound": ("KEGG Compound",),
    "metanetx.chemical": ("MetaNetX (MNX) Chemical",),
    "hmdb": ("Human Metabolome Database",),
    "chebi": ("ChEBI",),
    "seed.compound": ("SEED Compound",),
}

# Existing ``annotation`` keys that already hold a resolvable accession under
# a name the eQuilibrator resolver does not look for.
_JSON_ANNOTATION_ALIASES: dict[str, tuple[str, ...]] = {
    "seed.compound": ("seed_id",),
    "kegg.compound": ("kegg_id",),
    "bigg.metabolite": ("bigg_id",),
}

# Namespaces this module knows how to fill, in the resolver's own priority
# order (``stoika.thermo.equilibrator._FALLBACK_NAMESPACES``).
JSON_ANNOTATION_NAMESPACES: tuple[str, ...] = (
    "kegg.compound",
    "metanetx.chemical",
    "bigg.metabolite",
    "chebi",
    "hmdb",
    "seed.compound",
)

# Default: ``bigg.metabolite``, transcribed from ``met.id``. Measured on
# Lactobacillus apis (662 metabolites, 2026-08-10) at the resolution stage
# (``map_cobra_metabolites`` + ``_fallback_resolve_compound``):
#
#     namespace written     metabolites resolved
#     bigg.metabolite       662/662
#     metanetx.chemical     644/662
#     kegg.compound         533/662
#     hmdb                  487/662
#     seed.compound           0/662   <-- see below
#     (nothing)               0/662
#
# ``seed.compound`` RESOLVES NOTHING. eQuilibrator's registry namespace for
# ModelSEED is ``seed``: ``cc.get_compound("seed:cpd00002")`` returns
# Compound(id=6) while ``cc.get_compound("seed.compound:cpd00002")`` returns
# ``None``, and ``_FALLBACK_NAMESPACES`` maps the annotation key
# ``seed.compound`` onto the prefix ``seed.compound``. So a seed-only
# annotation is indistinguishable from no annotation at all — the exact silent
# failure this module exists to prevent. It is still offered here because the
# key is the one the resolver *asks* for; fixing the prefix is a separate
# change to ``stoika.thermo.equilibrator``.
DEFAULT_JSON_NAMESPACES: tuple[str, ...] = ("bigg.metabolite",)


def _split_accessions(value: object) -> list[str]:
    """Normalise a notes / annotation value into a list of bare accessions.

    Values in these files are either a scalar string, a semicolon-separated
    string, or already a list. Empty pieces are dropped.
    """
    if value is None:
        return []
    if isinstance(value, (list, tuple)):
        raw_items = [str(v) for v in value]
    else:
        raw_items = [str(value)]
    out: list[str] = []
    for item in raw_items:
        for raw_piece in item.split(";"):
            piece = raw_piece.strip()
            if piece and piece not in out:
                out.append(piece)
    return out


def _json_annotation_values(met: dict, namespace: str) -> list[str]:
    """Collect candidate accessions for one namespace from one metabolite dict.

    Sources, in order: an alias already sitting in ``annotation`` (``seed_id``),
    then ``notes``, then — for ``bigg.metabolite`` only — the metabolite ID
    itself via :func:`canonical_bigg_id`.
    """
    values: list[str] = []
    annotation = met.get("annotation") or {}
    notes = met.get("notes") or {}

    if isinstance(annotation, dict):
        for alias in _JSON_ANNOTATION_ALIASES.get(namespace, ()):
            values.extend(
                v for v in _split_accessions(annotation.get(alias)) if v not in values
            )
    if isinstance(notes, dict):
        for note_key in _JSON_NOTE_SOURCES.get(namespace, ()):
            values.extend(
                v for v in _split_accessions(notes.get(note_key)) if v not in values
            )
    if namespace == "bigg.metabolite" and not values:
        canonical = canonical_bigg_id(str(met.get("id", "")))
        if canonical:
            values.append(canonical)
    return values


def annotate_json_model_dict(
    model_dict: dict,
    *,
    namespaces: "tuple[str, ...] | list[str]" = DEFAULT_JSON_NAMESPACES,
    overwrite: bool = False,
) -> dict[str, int]:
    """Write resolver-visible annotation keys into a parsed JSON model, in place.

    Only ``model_dict["metabolites"][i]["annotation"]`` is touched. Nothing
    else in the dict is read for writing, and nothing else is modified.

    Args:
        model_dict: the result of ``json.load`` on a cobra-style JSON model.
        namespaces: which annotation namespaces to fill. Must be a subset of
            :data:`JSON_ANNOTATION_NAMESPACES`.
        overwrite: replace a namespace key that is already present. Default is
            to leave any pre-existing value alone.

    Returns:
        ``{namespace: n_metabolites_written}`` plus ``"metabolites_touched"``
        (metabolites that gained at least one key) and ``"metabolites_total"``.
    """
    unknown = [ns for ns in namespaces if ns not in JSON_ANNOTATION_NAMESPACES]
    if unknown:
        msg = (
            f"Unknown annotation namespace(s) {unknown}. "
            f"Known: {list(JSON_ANNOTATION_NAMESPACES)}"
        )
        raise ValueError(msg)

    mets = model_dict.get("metabolites")
    if not isinstance(mets, list):
        msg = "Model dict has no 'metabolites' list; not a cobra-style JSON model."
        raise ValueError(msg)

    counts: dict[str, int] = dict.fromkeys(namespaces, 0)
    touched = 0
    for met in mets:
        if not isinstance(met, dict):
            continue
        annotation = met.get("annotation")
        if not isinstance(annotation, dict):
            annotation = {}
        wrote_any = False
        for namespace in namespaces:
            if (not overwrite) and annotation.get(namespace):
                continue
            values = _json_annotation_values(met, namespace)
            if not values:
                continue
            annotation[namespace] = values if len(values) > 1 else values[0]
            counts[namespace] += 1
            wrote_any = True
        if wrote_any:
            # Only re-attach when something was written, so metabolites with no
            # identifiers keep whatever they had (including no annotation key).
            met["annotation"] = annotation
            touched += 1

    counts["metabolites_touched"] = touched
    counts["metabolites_total"] = len(mets)
    logger.info(
        "annotate_json_model_dict: %d/%d metabolites annotated (%s)",
        touched,
        len(mets),
        ", ".join(f"{ns}={counts[ns]}" for ns in namespaces),
    )
    return counts


def annotate_json_model_file(
    src: "str | Path",
    dst: "str | Path",
    *,
    namespaces: "tuple[str, ...] | list[str]" = DEFAULT_JSON_NAMESPACES,
    overwrite: bool = False,
) -> dict[str, int]:
    """Annotate a JSON model file and write a new file. Never edits in place.

    The read/write path is stdlib ``json`` only — no cobra, no SBML — so every
    key cobra's JSON schema does not know about (``thermo_data``, per-metabolite
    ``thermo``, per-reaction ``thermo``, ``variables``, ``constraints``,
    ``kind``, ``min_ph`` / ``max_ph`` ...) survives untouched.

    Args:
        src: input JSON model.
        dst: output path. Must differ from ``src``.
        namespaces: see :func:`annotate_json_model_dict`.
        overwrite: see :func:`annotate_json_model_dict`.

    Returns:
        The counts dict from :func:`annotate_json_model_dict`.
    """
    from pathlib import Path as _Path

    src_path = _Path(src)
    dst_path = _Path(dst)
    if src_path.resolve() == dst_path.resolve():
        msg = f"Refusing to overwrite the input model in place: {src_path}"
        raise ValueError(msg)

    with src_path.open(encoding="utf-8") as handle:
        model_dict = json.load(handle)

    counts = annotate_json_model_dict(
        model_dict, namespaces=namespaces, overwrite=overwrite
    )

    dst_path.parent.mkdir(parents=True, exist_ok=True)
    with dst_path.open("w", encoding="utf-8") as handle:
        json.dump(model_dict, handle)
    logger.info("Wrote annotated JSON model to %s", dst_path)
    return counts


def diff_json_models_ignoring_annotation(
    src: "str | Path",
    dst: "str | Path",
    *,
    namespaces: "tuple[str, ...] | list[str]" = JSON_ANNOTATION_NAMESPACES,
) -> dict[str, object]:
    """Prove that ``dst`` differs from ``src`` only by the annotation keys added.

    Removes ``namespaces`` from every metabolite's ``annotation`` in the parsed
    ``dst`` (and drops an ``annotation`` dict that this leaves empty *if* the
    corresponding ``src`` metabolite had none), then compares the re-serialised
    bytes against ``src``'s bytes.

    Returns a report dict with ``"lossless"`` (bool), the two MD5s, and — when
    they disagree — the first structural differences found.
    """
    import hashlib
    from pathlib import Path as _Path

    src_bytes = _Path(src).read_bytes()
    dst_bytes = _Path(dst).read_bytes()
    src_dict = json.loads(src_bytes)
    dst_dict = json.loads(dst_bytes)

    for src_met, dst_met in zip(
        src_dict.get("metabolites", []), dst_dict.get("metabolites", []), strict=False
    ):
        annotation = dst_met.get("annotation")
        if not isinstance(annotation, dict):
            continue
        for namespace in namespaces:
            if namespace in annotation and namespace not in (
                src_met.get("annotation") or {}
            ):
                del annotation[namespace]
        if not annotation and not isinstance(src_met.get("annotation"), dict):
            del dst_met["annotation"]

    stripped = json.dumps(dst_dict).encode("utf-8")
    src_canonical = json.dumps(src_dict).encode("utf-8")
    report: dict[str, object] = {
        "lossless": stripped == src_canonical,
        "src_md5": hashlib.md5(src_bytes).hexdigest(),  # noqa: S324 — not security
        "src_canonical_md5": hashlib.md5(src_canonical).hexdigest(),  # noqa: S324
        "dst_stripped_md5": hashlib.md5(stripped).hexdigest(),  # noqa: S324
        "src_bytes": len(src_bytes),
        "dst_bytes": len(dst_bytes),
        "src_reserialises_byte_identically": src_canonical == src_bytes,
    }
    if not report["lossless"]:
        report["differences"] = _first_json_differences(src_dict, dst_dict)
    return report


def _first_json_differences(
    a: object, b: object, path: str = "", limit: int = 20
) -> list[str]:
    """Depth-first list of the first ``limit`` structural differences."""
    out: list[str] = []

    def walk(x: object, y: object, where: str) -> None:
        if len(out) >= limit:
            return
        if type(x) is not type(y):
            out.append(f"{where}: type {type(x).__name__} != {type(y).__name__}")
            return
        if isinstance(x, dict):
            assert isinstance(y, dict)
            if list(x.keys()) != list(y.keys()):
                out.append(
                    f"{where}: keys differ "
                    f"(+{[k for k in y if k not in x]} "
                    f"-{[k for k in x if k not in y]})"
                )
            for key in x:
                if key in y:
                    walk(x[key], y[key], f"{where}.{key}")
        elif isinstance(x, list):
            assert isinstance(y, list)
            if len(x) != len(y):
                out.append(f"{where}: length {len(x)} != {len(y)}")
            for index, (xi, yi) in enumerate(zip(x, y, strict=False)):
                walk(xi, yi, f"{where}[{index}]")
        elif x != y:
            out.append(f"{where}: {x!r} != {y!r}")

    walk(a, b, path or "$")
    return out
