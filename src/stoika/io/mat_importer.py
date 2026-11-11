# src/stoika/io/mat_importer.py
"""
Importer functions to create stoika models from MATLAB .mat files.
Supports COBRA Toolbox model format and other MATLAB model structures.
"""

import logging
from typing import TYPE_CHECKING, Any, Dict, List, Optional

try:
    import scipy.io

    HAS_SCIPY = True
except ImportError:
    HAS_SCIPY = False

try:
    import h5py

    HAS_H5PY = True
except ImportError:
    HAS_H5PY = False

from stoika.utils.exceptions import ModelError

if TYPE_CHECKING:
    from stoika.core.base_metabolic_model import BaseMetabolicModel
    from stoika.core.metabolite import StoikaMetabolite
    from stoika.core.gene import StoikaGene
    from stoika.core.reaction import StoikaReaction

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


def _check_scipy_availability() -> None:
    """Check if scipy is available for reading .mat files."""
    if not HAS_SCIPY:
        raise ImportError(
            "scipy is required to read MATLAB .mat files. "
            "Install it with: pip install scipy"
        )


def _check_h5py_availability() -> None:
    """Check if h5py is available for reading MATLAB v7.3 (HDF5) .mat files."""
    if not HAS_H5PY:
        raise ImportError(
            "h5py is required to read MATLAB v7.3 (HDF5) .mat files. "
            "Install it with: pip install h5py"
        )


def _detect_mat_format(filepath: str) -> str:
    """Detect the MATLAB .mat file format by reading file magic bytes.

    MATLAB v5 / v7 files start with the literal header string
    ``"MATLAB 5.0 MAT-file"`` (the legacy MAT-file format that scipy.io.loadmat
    handles); MATLAB v7.3 files start with the literal ``"MATLAB 7.3 MAT-file"``
    header, which is followed by an HDF5 ``\\x89HDF`` magic at offset 128.
    HDF5-native files (no MATLAB-style preamble) start with the ``\\x89HDF``
    bytes immediately.

    Returns one of ``"v5"`` (covers both v5 and v7 — same scipy-loadable
    format) or ``"v73"`` (HDF5-backed). Defaults to ``"v5"`` on any read
    error so the existing scipy path is tried first (preserves the
    pre-v7.3-extension behaviour for malformed / unrecognised files).
    """
    try:
        with open(filepath, "rb") as fh:
            header = fh.read(256)
    except OSError:
        return "v5"
    if header.startswith(b"\x89HDF"):
        return "v73"
    if b"MATLAB 7.3 MAT-file" in header[:128]:
        return "v73"
    return "v5"


def _decode_matlab_string_item(item) -> str:
    """Decode a single cell-array entry to a Python string.

    Handles bytes, str, numpy 0-d / 1-d / N-d ndarrays (including empty cells
    and nested cell-of-cells), and numpy scalars. Multi-element arrays are
    joined with ';' (covers COBRA `subSystems` where a reaction may carry
    several labels).
    """
    if item is None:
        return ""
    if isinstance(item, bytes):
        return item.decode("utf-8")
    if isinstance(item, str):
        return item
    if hasattr(item, "shape") and hasattr(item, "size"):
        if item.size == 0:
            return ""
        if item.size == 1:
            try:
                unwrapped = item.item()
            except (ValueError, AttributeError):
                return str(item)
            if isinstance(unwrapped, (bytes, str)):
                return _decode_matlab_string_item(unwrapped)
            return str(unwrapped)
        return ";".join(_decode_matlab_string_item(x) for x in item.flat)
    if hasattr(item, "item"):
        try:
            unwrapped = item.item()
        except (ValueError, TypeError):
            return str(item)
        if isinstance(unwrapped, (bytes, str)):
            return _decode_matlab_string_item(unwrapped)
        return str(unwrapped)
    return str(item)


def _extract_matlab_strings(mat_array) -> List[str]:
    """Extract strings from MATLAB cell arrays or string arrays."""
    if mat_array is None:
        return []

    # Handle different MATLAB array types
    if hasattr(mat_array, "flatten"):
        flat_array = mat_array.flatten()
    else:
        flat_array = (
            [mat_array] if not isinstance(mat_array, (list, tuple)) else mat_array
        )

    return [_decode_matlab_string_item(item) for item in flat_array]


def _extract_matlab_numbers(mat_array) -> List[float]:
    """Extract numbers from MATLAB arrays."""
    if mat_array is None:
        return []

    if hasattr(mat_array, "flatten"):
        return [float(x) for x in mat_array.flatten()]
    elif isinstance(mat_array, (list, tuple)):
        return [float(x) for x in mat_array]
    else:
        return [float(mat_array)]


def _create_base_model_from_mat(
    mat_data: Dict[str, Any], model_id_override: Optional[str] = None
) -> "BaseMetabolicModel":
    """Create empty BaseMetabolicModel from MATLAB model structure."""
    from stoika.core.base_metabolic_model import BaseMetabolicModel

    # Extract model ID and name
    model_id = model_id_override
    if not model_id:
        if "modelID" in mat_data:
            model_id = _extract_matlab_strings(mat_data["modelID"])[0]
        elif "id" in mat_data:
            model_id = _extract_matlab_strings(mat_data["id"])[0]
        else:
            model_id = "matlab_imported_model"

    model_name = model_id
    if "modelName" in mat_data:
        model_name = _extract_matlab_strings(mat_data["modelName"])[0]
    elif "description" in mat_data:
        model_name = _extract_matlab_strings(mat_data["description"])[0]

    new_model = BaseMetabolicModel(id_or_model=model_id, name=model_name)

    # Extract compartments if available
    if "comps" in mat_data and "compNames" in mat_data:
        comp_ids = _extract_matlab_strings(mat_data["comps"])
        comp_names = _extract_matlab_strings(mat_data["compNames"])

        new_model.compartments = dict(zip(comp_ids, comp_names))
        logger.info(
            "Imported %d compartments from MATLAB model.", len(new_model.compartments)
        )

    return new_model


def _convert_metabolites_from_mat(
    mat_data: Dict[str, Any], model: "BaseMetabolicModel"
) -> Dict[str, "StoikaMetabolite"]:
    """Convert metabolites from MATLAB model structure."""
    from stoika.core.metabolite import StoikaMetabolite

    metabolite_map: Dict[str, "StoikaMetabolite"] = {}

    # Extract metabolite data
    if "mets" not in mat_data:
        logger.warning("No metabolites found in MATLAB model.")
        return metabolite_map

    met_ids = _extract_matlab_strings(mat_data["mets"])
    met_names = _extract_matlab_strings(mat_data.get("metNames", []))
    met_formulas = _extract_matlab_strings(mat_data.get("metFormulas", []))
    met_charges = _extract_matlab_numbers(mat_data.get("metCharge", []))
    # COBRA `.mat` may carry compartments as either integer indices (`metComps`,
    # 1-based into `comps`) or symbol strings (`metCompSymbol`). Prefer the
    # symbol field when present; otherwise resolve indices via `comps`.
    if "metCompSymbol" in mat_data:
        met_compartments = _extract_matlab_strings(mat_data["metCompSymbol"])
    elif "metComps" in mat_data and "comps" in mat_data:
        comps = _extract_matlab_strings(mat_data["comps"])
        indices = _extract_matlab_numbers(mat_data["metComps"])
        met_compartments = [
            comps[int(i) - 1] if 1 <= int(i) <= len(comps) else "" for i in indices
        ]
    else:
        met_compartments = _extract_matlab_strings(mat_data.get("metComps", []))

    # Ensure all arrays have the same length
    n_mets = len(met_ids)
    if len(met_names) < n_mets:
        met_names.extend([""] * (n_mets - len(met_names)))
    if len(met_formulas) < n_mets:
        met_formulas.extend([""] * (n_mets - len(met_formulas)))
    if len(met_charges) < n_mets:
        met_charges.extend([0] * (n_mets - len(met_charges)))
    if len(met_compartments) < n_mets:
        met_compartments.extend([""] * (n_mets - len(met_compartments)))

    for i, met_id in enumerate(met_ids):
        pytfa_met = StoikaMetabolite(
            id_=met_id,
            name=met_names[i] if met_names[i] else None,
            formula=met_formulas[i] if met_formulas[i] else None,
            charge=int(met_charges[i]) if met_charges[i] != 0 else None,
            compartment=met_compartments[i] if met_compartments[i] else None,
            annotation={},
            notes={},
        )

        model.add_metabolites([pytfa_met])
        metabolite_map[met_id] = pytfa_met

    logger.info("Imported %d metabolites from MATLAB model.", len(metabolite_map))
    return metabolite_map


def _convert_genes_from_mat(
    mat_data: Dict[str, Any], model: "BaseMetabolicModel"
) -> Dict[str, "StoikaGene"]:
    """Convert genes from MATLAB model structure."""
    from stoika.core.gene import StoikaGene

    gene_map: Dict[str, "StoikaGene"] = {}

    if "genes" not in mat_data:
        logger.info("No genes found in MATLAB model.")
        return gene_map

    gene_ids = _extract_matlab_strings(mat_data["genes"])
    gene_names = _extract_matlab_strings(mat_data.get("geneNames", []))

    # Ensure arrays have same length
    n_genes = len(gene_ids)
    if len(gene_names) < n_genes:
        gene_names.extend([""] * (n_genes - len(gene_names)))

    for i, gene_id in enumerate(gene_ids):
        pytfa_gene = StoikaGene(
            id_=gene_id,
            name=gene_names[i] if gene_names[i] else None,
            annotation={},
            notes={},
        )

        model.add_genes([pytfa_gene])
        gene_map[gene_id] = pytfa_gene

    logger.info("Imported %d genes from MATLAB model.", len(gene_map))
    return gene_map


def _convert_reactions_from_mat(
    mat_data: Dict[str, Any],
    model: "BaseMetabolicModel",
    metabolite_map: Dict[str, "StoikaMetabolite"],
) -> None:
    """Convert reactions from MATLAB model structure."""
    from stoika.core.reaction import StoikaReaction

    if "rxns" not in mat_data:
        logger.warning("No reactions found in MATLAB model.")
        return

    # Extract reaction data
    rxn_ids = _extract_matlab_strings(mat_data["rxns"])
    rxn_names = _extract_matlab_strings(mat_data.get("rxnNames", []))
    lower_bounds = _extract_matlab_numbers(mat_data.get("lb", []))
    upper_bounds = _extract_matlab_numbers(mat_data.get("ub", []))
    subsystems = _extract_matlab_strings(mat_data.get("subSystems", []))
    grRules = _extract_matlab_strings(mat_data.get("grRules", []))

    # Ensure arrays have same length
    n_rxns = len(rxn_ids)
    if len(rxn_names) < n_rxns:
        rxn_names.extend([""] * (n_rxns - len(rxn_names)))
    if len(lower_bounds) < n_rxns:
        lower_bounds.extend([-1000.0] * (n_rxns - len(lower_bounds)))
    if len(upper_bounds) < n_rxns:
        upper_bounds.extend([1000.0] * (n_rxns - len(upper_bounds)))
    if len(subsystems) < n_rxns:
        subsystems.extend([""] * (n_rxns - len(subsystems)))
    if len(grRules) < n_rxns:
        grRules.extend([""] * (n_rxns - len(grRules)))

    # Get stoichiometric matrix if available
    S_matrix = mat_data.get("S")

    for i, rxn_id in enumerate(rxn_ids):
        pytfa_rxn = StoikaReaction(
            id_=rxn_id,
            name=rxn_names[i] if rxn_names[i] else None,
            subsystem=subsystems[i] if subsystems[i] else None,
            lower_bound=lower_bounds[i],
            upper_bound=upper_bounds[i],
            gene_reaction_rule=grRules[i] if grRules[i] else None,
            annotation={},
            notes={},
        )

        # Add stoichiometry if S matrix is available
        if S_matrix is not None and hasattr(S_matrix, "shape"):
            if i < S_matrix.shape[1]:  # Check if reaction index is valid
                stoichiometry = {}
                for j, (met_id, met_obj) in enumerate(metabolite_map.items()):
                    if j < S_matrix.shape[0]:  # Check if metabolite index is valid
                        coeff = float(S_matrix[j, i])
                        if abs(coeff) > 1e-10:  # Only add non-zero coefficients
                            stoichiometry[met_obj] = coeff

                if stoichiometry:
                    pytfa_rxn.add_metabolites(stoichiometry)

        model.add_reactions([pytfa_rxn])

    logger.info("Imported %d reactions from MATLAB model.", len(model.reactions))


def _parse_objective_from_mat(
    mat_data: Dict[str, Any], model: "BaseMetabolicModel"
) -> None:
    """Parse objective from MATLAB model structure."""
    objective_dict = {}

    if "c" in mat_data:
        # Objective coefficients vector
        obj_coeffs = _extract_matlab_numbers(mat_data["c"])
        rxn_ids = _extract_matlab_strings(mat_data.get("rxns", []))

        for i, coeff in enumerate(obj_coeffs):
            if abs(coeff) > 1e-10 and i < len(rxn_ids):
                objective_dict[rxn_ids[i]] = coeff

    if objective_dict:
        model.objective = objective_dict
        logger.info("Set objective from MATLAB model: %s", objective_dict)
    else:
        logger.info("No objective found in MATLAB model.")


# ---------------------------------------------------------------------------
# MATLAB v7.3 (HDF5-backed) reader — h5py path
# ---------------------------------------------------------------------------
#
# MATLAB v7.3 stores model structs as HDF5 groups. Strings are stored as
# datasets of uint16 (UTF-16 code units) referenced from cell-array parent
# datasets. Numeric arrays are stored in column-major MATLAB order; h5py
# reads them row-major, so 2D arrays are effectively transposed relative
# to what scipy.io.loadmat returns. Sparse matrices are stored as a group
# with the CSC triplet ``data`` / ``ir`` (row indices) / ``jc`` (column
# pointers).
#
# The reader resolves these idioms into a Python ``dict`` whose shape
# matches the scipy.io.loadmat output (struct fields as keys; cell arrays
# as lists of Python strings; vectors as 1D numpy arrays; S as a 2D
# (n_mets, n_rxns) dense numpy array). The existing
# ``_convert_*_from_mat`` converters then handle the rest.


def _h5_decode_char_dataset(ds: "Any") -> str:
    """Decode an h5py uint16/uint8 dataset to a Python string.

    MATLAB v7.3 stores text as little-endian uint16 (UTF-16 LE) for
    Unicode strings and uint8 for ASCII. Empty MATLAB cells appear as
    1×2 uint64 datasets containing magic ``[0, 0]`` placeholders — those
    decode to the empty string.
    """
    arr = ds[()]
    # MATLAB stores empty cells as a 2-element uint64 array; treat as "".
    if arr.dtype.kind in ("u",) and arr.size == 2 and arr.dtype.itemsize == 8:
        return ""
    if arr.ndim == 0:
        try:
            return chr(int(arr))
        except (ValueError, OverflowError):
            return ""
    flat = arr.flatten()
    try:
        return "".join(chr(int(c)) for c in flat if int(c) != 0)
    except (ValueError, OverflowError):
        return ""


def _h5_resolve_cell_strings(
    parent_file: "h5py.File", ds: "Any"
) -> List[str]:
    """Resolve a MATLAB cell array of strings (stored as refs) to a list.

    The dataset's elements are HDF5 object references; each one resolves
    to a uint16/uint8 char dataset (see :func:`_h5_decode_char_dataset`).
    """
    refs = ds[()]
    if refs.ndim == 0:
        return [_h5_decode_char_dataset(parent_file[refs.item()])]
    out: List[str] = []
    for ref in refs.flatten():
        if not ref:
            out.append("")
            continue
        target = parent_file[ref]
        if isinstance(target, h5py.Dataset):
            out.append(_h5_decode_char_dataset(target))
        else:
            out.append("")
    return out


def _h5_resolve_numeric(ds: "Any") -> "Any":
    """Read an HDF5 numeric dataset into a 1D numpy array.

    MATLAB stores vectors as (1, N) or (N, 1); we flatten to 1D for the
    downstream converters' convenience.
    """
    arr = ds[()]
    return arr.flatten() if arr.ndim == 2 and 1 in arr.shape else arr


def _h5_resolve_sparse_matrix(
    sparse_group: "Any", n_rows: int, n_cols: int
) -> "Any":
    """Materialise an HDF5 MATLAB-sparse group into a dense (n_rows, n_cols) array.

    MATLAB stores sparse matrices in CSC format with three fields:
    ``data`` (nonzero values), ``ir`` (row indices), ``jc`` (column
    pointers, length n_cols + 1). The MATLAB matrix shape is
    (n_rows, n_cols) but stored row-major by h5py — i.e. it would read
    as (n_cols, n_rows) if it were dense; for sparse the index semantics
    follow MATLAB's column-major convention via the (data, ir, jc) triplet.
    """
    import numpy as np
    from scipy.sparse import csc_matrix

    data = sparse_group["data"][()].flatten()
    ir = sparse_group["ir"][()].flatten().astype(np.int64)
    jc = sparse_group["jc"][()].flatten().astype(np.int64)
    # jc length should be n_cols + 1; if there is a mismatch, prefer it.
    n_cols_jc = jc.size - 1
    if n_cols_jc > 0 and n_cols_jc != n_cols:
        n_cols = n_cols_jc
    csc = csc_matrix((data, ir, jc), shape=(n_rows, n_cols))
    return csc.toarray()


def _h5_extract_model_struct(
    h5file: "h5py.File", model_struct_key: Optional[str]
) -> "Any":
    """Locate the COBRA-shaped struct in an HDF5 file's top-level groups."""
    candidates = [k for k in h5file.keys() if not k.startswith("#")]

    # 1. Explicit caller-supplied key wins.
    if model_struct_key is not None:
        if model_struct_key not in h5file:
            raise ModelError(
                f"model_struct_key={model_struct_key!r} not found in HDF5 file. "
                f"Available keys: {candidates}"
            )
        return h5file[model_struct_key]

    # 2. Canonical COBRA names.
    for key in ["model", "Model", "cbmodel", "cobra_model"]:
        if key in h5file:
            return h5file[key]

    # 3. First group whose members include rxns/mets/S.
    for key in candidates:
        node = h5file[key]
        if isinstance(node, h5py.Group):
            members = set(node.keys())
            if any(field in members for field in ("rxns", "mets", "S")):
                logger.info("v7.3 loader: auto-detected COBRA struct at /%s", key)
                return node

    # 4. Top-level rxns/mets/S (flat layout).
    if any(k in h5file for k in ("rxns", "mets", "S")):
        return h5file

    raise ModelError(
        f"Could not find COBRA model struct in HDF5 file. Top-level keys: "
        f"{candidates}. Pass model_struct_key=<key> to disambiguate."
    )


def _h5_build_model_dict(
    h5file: "h5py.File", model_group: "Any"
) -> Dict[str, Any]:
    """Convert an HDF5 model group into a scipy.io.loadmat-shaped dict.

    Resolves cell-array string fields, numeric vectors, and the sparse-
    or-dense S matrix into a flat dict that the existing
    ``_convert_*_from_mat`` helpers can consume without modification.
    """
    if not isinstance(model_group, h5py.Group):
        raise ModelError(
            "v7.3 loader: expected a Group at the model struct location; "
            f"got {type(model_group).__name__}."
        )

    # Fields that come back as lists of strings (one per row / reaction / met / gene).
    cell_string_fields = {
        "rxns",
        "mets",
        "genes",
        "rxnNames",
        "metNames",
        "subSystems",
        "grRules",
        "rules",
        "metFormulas",
        "metCompSymbol",
        "comps",
        "compNames",
        "metKEGGID",
        "metHMDBID",
        "metCHEBIID",
        "metInChIString",
        "metSEEDID",
        "metSmiles",
        "rxnECNumbers",
        "rxnKEGGID",
        "rxnReferences",
        "rxnNotes",
        "rxnConfidenceScores",
    }

    # Fields that come back as 1D numpy arrays of floats.
    numeric_vector_fields = {
        "lb",
        "ub",
        "c",
        "b",
        "rev",
        "metCharge",
        "metCharges",
        "metComps",
        "rxnComp",
        "rxnThermo",
        "rxnDeltaGR",
        "rxnDeltaGRerr",
        "metDeltaGFstd",
        "metDeltaGFerr",
        "metDeltaGFtr",
        "metMass",
        "osense",
    }

    # Scalar / char-only fields decoded to a single Python string.
    scalar_char_fields = {"description", "modelID", "modelName", "id"}

    out: Dict[str, Any] = {}
    for field in model_group.keys():
        node = model_group[field]
        try:
            if field in scalar_char_fields and isinstance(node, h5py.Dataset):
                out[field] = _h5_decode_char_dataset(node)
            elif field in cell_string_fields and isinstance(node, h5py.Dataset):
                # MATLAB stores cell arrays as object datasets of refs.
                if node.dtype.kind == "O":
                    out[field] = _h5_resolve_cell_strings(h5file, node)
                else:
                    # Single char vector dressed as a "cell" — fall back.
                    out[field] = [_h5_decode_char_dataset(node)]
            elif field in numeric_vector_fields and isinstance(node, h5py.Dataset):
                out[field] = _h5_resolve_numeric(node)
            elif field == "S":
                # rxns / mets need to be known first; we compute n_mets,
                # n_rxns below and materialise S then.
                out["_S_node"] = node
            else:
                # Best-effort fallback: leave numeric datasets as-is and
                # decode char datasets as strings; skip complex groups.
                if isinstance(node, h5py.Dataset):
                    if node.dtype.kind in ("u", "S") and node.dtype.itemsize <= 2:
                        out[field] = _h5_decode_char_dataset(node)
                    else:
                        out[field] = node[()]
                # Groups (e.g. nested structs, sparse-S handled above) are skipped
                # — the downstream COBRA converters don't read them anyway.
        except Exception as exc:  # noqa: BLE001 — log + continue, don't kill the load
            logger.debug(
                "v7.3 loader: skipping field %s — could not decode (%s).",
                field,
                exc,
            )

    # Materialise S using the now-known met/rxn counts.
    if "_S_node" in out:
        s_node = out.pop("_S_node")
        n_mets = len(out.get("mets", []))
        n_rxns = len(out.get("rxns", []))
        if isinstance(s_node, h5py.Group):
            # Sparse MATLAB format: data / ir / jc.
            out["S"] = _h5_resolve_sparse_matrix(s_node, n_mets, n_rxns)
        else:
            # Dense MATLAB format: shape is (n_rxns, n_mets) in HDF5 layout
            # (column-major MATLAB read row-major by h5py); transpose back.
            S_dense = s_node[()]
            if S_dense.ndim == 2 and S_dense.shape == (n_rxns, n_mets):
                S_dense = S_dense.T
            out["S"] = S_dense

    return out


def _load_model_from_mat_v73(
    filepath: str,
    model_id_override: Optional[str] = None,
    model_struct_key: Optional[str] = None,
) -> "BaseMetabolicModel":
    """Load a MATLAB v7.3 (HDF5-backed) .mat file into a BaseMetabolicModel.

    Closes Worker 06's M1.1-early forward-flag (a): the canonical legacy
    aggregated_model.mat / merged joint-model / *_afterTFA.mat files are
    saved in v7.3 format and were not loadable by the scipy-only path.
    """
    _check_h5py_availability()
    logger.info("Loading MATLAB v7.3 (HDF5) model from: %s", filepath)
    with h5py.File(filepath, "r") as h5file:
        model_group = _h5_extract_model_struct(h5file, model_struct_key)
        model_dict = _h5_build_model_dict(h5file, model_group)

    new_model = _create_base_model_from_mat(model_dict, model_id_override)
    metabolite_map = _convert_metabolites_from_mat(model_dict, new_model)
    _convert_genes_from_mat(model_dict, new_model)
    _convert_reactions_from_mat(model_dict, new_model, metabolite_map)
    _parse_objective_from_mat(model_dict, new_model)

    new_model._solver_problem_dirty = True
    logger.info(
        "Successfully converted v7.3 MATLAB model to BaseMetabolicModel '%s'.",
        new_model.id,
    )
    return new_model


def load_model_from_mat(
    filepath: str,
    model_id_override: Optional[str] = None,
    model_struct_key: Optional[str] = None,
) -> "BaseMetabolicModel":
    """
    Load a model from a MATLAB .mat file and convert it to a stoika.BaseMetabolicModel.

    Args:
        filepath: Path to the .mat file
        model_id_override: Optional custom model ID
        model_struct_key: Optional top-level .mat struct name to read the COBRA
            model from. Useful for files that use non-standard struct names
            (e.g. ``"OriginalGEM"`` or timestamped names like
            ``"redHUMAN_recon3_smin_29Aug2019_122558"``). If omitted, the
            loader tries the common COBRA names ("model", "Model", "cbmodel",
            "cobra_model") and then auto-detects the first struct-shaped key
            that exposes a ``rxns``/``mets``/``S`` field.

    Returns:
        BaseMetabolicModel instance

    Raises:
        ImportError: If scipy is not available (v5/v7 files) or if h5py is
            not available (v7.3 / HDF5-backed files).
        ModelError: If the file cannot be loaded or parsed
    """
    # Auto-detect the .mat format and dispatch. MATLAB v5 and v7 share the
    # scipy.io.loadmat path; v7.3 is HDF5-backed and needs h5py. This
    # detection lets callers use the same API for either substrate
    # (closes Worker 06 M1.1-early forward-flag (a)).
    mat_format = _detect_mat_format(filepath)
    if mat_format == "v73":
        return _load_model_from_mat_v73(
            filepath,
            model_id_override=model_id_override,
            model_struct_key=model_struct_key,
        )

    _check_scipy_availability()

    logger.info("Loading MATLAB model from: %s", filepath)

    try:
        mat_contents = scipy.io.loadmat(
            filepath,
            squeeze_me=True,
            chars_as_strings=True,
            struct_as_record=False,
        )
        logger.info("Successfully loaded .mat file.")
    except Exception as e:
        logger.exception("Failed to load .mat file '%s'.", filepath)
        raise ModelError(f"Could not load MATLAB model from {filepath}: {e}") from e

    # Find the model structure (common names in COBRA models)
    model_data = None

    # 1. Explicit user-supplied struct key wins
    if model_struct_key is not None:
        if model_struct_key not in mat_contents:
            raise ModelError(
                f"model_struct_key={model_struct_key!r} not found in {filepath}. "
                f"Available keys: {[k for k in mat_contents if not k.startswith('__')]}"
            )
        model_data = mat_contents[model_struct_key]

    # 2. Canonical COBRA names
    if model_data is None:
        for key in ["model", "Model", "cbmodel", "cobra_model"]:
            if key in mat_contents:
                model_data = mat_contents[key]
                break

    # 3. Flat layout (rxns/mets/S at the top level)
    if model_data is None and any(k in mat_contents for k in ["rxns", "mets", "S"]):
        model_data = mat_contents

    # 4. Auto-detect the first struct that looks COBRA-shaped
    if model_data is None:
        for k, v in mat_contents.items():
            if k.startswith("__"):
                continue
            if hasattr(v, "_fieldnames") and any(
                f in v._fieldnames for f in ("rxns", "mets", "S")
            ):
                logger.info("Auto-detected COBRA struct under key %r", k)
                model_data = v
                break

    if model_data is None:
        raise ModelError(
            f"Could not find model structure in {filepath}. "
            f"Expected keys like 'model', 'rxns', 'mets', but found: "
            f"{[k for k in mat_contents if not k.startswith('__')]}. "
            f"Pass model_struct_key=<top-level key> to disambiguate."
        )

    # Convert MATLAB structure to dict if needed
    if hasattr(model_data, "_fieldnames"):
        # Handle MATLAB struct
        model_dict = {}
        for field in model_data._fieldnames:
            model_dict[field] = getattr(model_data, field)
        model_data = model_dict

    # Create the model
    new_model = _create_base_model_from_mat(model_data, model_id_override)

    # Convert components
    metabolite_map = _convert_metabolites_from_mat(model_data, new_model)
    _convert_genes_from_mat(model_data, new_model)
    _convert_reactions_from_mat(model_data, new_model, metabolite_map)
    _parse_objective_from_mat(model_data, new_model)

    new_model._solver_problem_dirty = True
    logger.info(
        "Successfully converted MATLAB model to BaseMetabolicModel '%s'.", new_model.id
    )

    return new_model
