"""Unit tests for the v7.3 (HDF5-backed) extension to ``stoika.io.mat_importer``.

Closes Worker 06 M1.1-early forward-flag (a): the canonical legacy
``redGEM_MT/*/aggregated_model.mat`` files (and their downstream cousins
``models/checkpoints/*_afterTFA.mat`` + merged joint-model ``*.mat`` files)
are MATLAB v7.3 (HDF5) and were not loadable via the scipy-only path.
The new ``_detect_mat_format`` + ``_load_model_from_mat_v73`` extension
dispatches by file magic bytes and produces an equivalent
``BaseMetabolicModel`` for either substrate version.

Three tests:

1. ``test_format_detection_by_magic_bytes`` — synthetic fixtures cover all
   three magic-byte cases (v5 ``"MATLAB 5.0"``, v7.3 ``"MATLAB 7.3"``,
   raw HDF5 ``\\x89HDF``).
2. ``test_v73_loader_loads_synthetic_model`` — round-trip test: a small
   synthetic v7.3 COBRA-shaped model is written via h5py and loaded back
   via ``load_model_from_mat``; dimensions + sample IDs + bounds match.
3. ``test_v73_equivalent_to_v7_for_same_source`` — a model is saved twice
   (once via scipy.io.savemat with format='5' producing a v5 .mat, once
   via the synthetic h5py writer producing a v7.3 .mat). Loading both
   through ``load_model_from_mat`` gives matching mets / rxns / genes /
   bounds. Verifies backward-compat AND v7.3-path semantics jointly.
"""

from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
import pytest
import scipy.io
from scipy.sparse import csc_matrix

from stoika.io.mat_importer import (
    _detect_mat_format,
    load_model_from_mat,
)


# ---------------------------------------------------------------------------
# Synthetic v7.3 file writer (for round-trip testing without external fixtures)
# ---------------------------------------------------------------------------


def _write_v73_synthetic_model(
    path: Path,
    struct_name: str = "model",
    *,
    use_sparse_S: bool = False,
) -> None:
    """Write a minimal v7.3 (HDF5) COBRA-shaped model to ``path``.

    Mirrors the MATLAB v7.3 conventions: uint16 char arrays for strings,
    cell arrays of HDF5 references for collections of strings, transposed
    column-major numeric arrays, and (when ``use_sparse_S=True``) the
    CSC (data / ir / jc) sparse-matrix layout.

    The fixture is intentionally tiny (3 metabolites, 2 reactions, 1 gene)
    so the equivalence assertions are easy to read.
    """
    mets = ["glc_c", "atp_c", "biomass_c"]
    rxns = ["R_atp_synth", "biomass_rxn"]
    genes = ["g_0001"]
    rxn_names = ["ATP synthesis", "Biomass production"]
    subsystems = ["energy", "biomass"]
    gr_rules = ["g_0001", ""]
    # S matrix (n_mets x n_rxns):
    # R_atp_synth: glc_c (-1) + atp_c (+1)
    # biomass_rxn: glc_c (-0.5) + atp_c (-1.5) + biomass_c (+1.0)
    S_mat = np.array([
        [-1.0, -0.5],
        [+1.0, -1.5],
        [+0.0, +1.0],
    ], dtype=np.float64)
    lb = np.array([0.0, 0.0], dtype=np.float64)
    ub = np.array([1000.0, 1000.0], dtype=np.float64)
    c = np.array([0.0, 1.0], dtype=np.float64)  # biomass objective
    b = np.array([0.0, 0.0, 0.0], dtype=np.float64)

    with h5py.File(path, "w") as f:
        grp = f.create_group(struct_name)
        # MATLAB v7.3 stores the file header in the userblock; for our
        # synthetic test we skip the userblock — _detect_mat_format also
        # recognises raw \x89HDF magic as v7.3.

        def _write_cell_of_strings(parent, name: str, items: list[str]) -> None:
            """Write a cell array of strings as an (1, N) refs dataset."""
            refs = np.empty((1, len(items)), dtype=h5py.ref_dtype)
            for i, s in enumerate(items):
                if not s:
                    # Empty cell — MATLAB uses uint64 [0, 0] sentinel; mimic.
                    refs_ds = parent.create_dataset(
                        f"_{name}_empty_{i}",
                        data=np.array([[0, 0]], dtype=np.uint64),
                    )
                else:
                    refs_ds = parent.create_dataset(
                        f"_{name}_item_{i}",
                        data=np.array(
                            [[ord(c)] for c in s], dtype=np.uint16
                        ),
                    )
                refs[0, i] = refs_ds.ref
            parent.create_dataset(name, data=refs)

        _write_cell_of_strings(grp, "rxns", rxns)
        _write_cell_of_strings(grp, "mets", mets)
        _write_cell_of_strings(grp, "genes", genes)
        _write_cell_of_strings(grp, "rxnNames", rxn_names)
        _write_cell_of_strings(grp, "subSystems", subsystems)
        _write_cell_of_strings(grp, "grRules", gr_rules)

        # Numeric vectors: shape (1, N), float64. h5py writes column-major
        # would store as (N, 1); explicit (1, N) matches MATLAB's row
        # vector convention.
        grp.create_dataset("lb", data=lb.reshape(1, -1))
        grp.create_dataset("ub", data=ub.reshape(1, -1))
        grp.create_dataset("c", data=c.reshape(1, -1))
        grp.create_dataset("b", data=b.reshape(1, -1))

        # S matrix:
        if use_sparse_S:
            # Convert dense -> CSC -> MATLAB-format sparse group with
            # data / ir / jc datasets.
            csc = csc_matrix(S_mat)
            s_grp = grp.create_group("S")
            s_grp.create_dataset("data", data=csc.data.astype(np.float64))
            s_grp.create_dataset("ir", data=csc.indices.astype(np.uint64))
            s_grp.create_dataset("jc", data=csc.indptr.astype(np.uint64))
        else:
            # MATLAB stores S as (n_mets, n_rxns) column-major; h5py reads
            # row-major. Our loader transposes when shape == (n_rxns, n_mets).
            # So write S as (n_rxns, n_mets) here to mimic MATLAB layout.
            grp.create_dataset("S", data=S_mat.T)


# ---------------------------------------------------------------------------
# Test 1 — format detection
# ---------------------------------------------------------------------------


class TestDetectMatFormat:
    def test_v5_via_magic(self, tmp_path):
        """v5 / v7 .mat files have the literal 'MATLAB 5.0 MAT-file' header."""
        f = tmp_path / "v5.mat"
        header = b"MATLAB 5.0 MAT-file, Platform: TEST" + b" " * 100
        f.write_bytes(header[:128] + b"\x00" * 200)
        assert _detect_mat_format(str(f)) == "v5"

    def test_v73_via_matlab_7_3_header(self, tmp_path):
        """v7.3 .mat files have the literal 'MATLAB 7.3 MAT-file' header."""
        f = tmp_path / "v73.mat"
        header = b"MATLAB 7.3 MAT-file, Platform: TEST" + b" " * 100
        f.write_bytes(header[:128] + b"\x89HDF\r\n\x1a\n" + b"\x00" * 200)
        assert _detect_mat_format(str(f)) == "v73"

    def test_v73_via_raw_hdf5_magic(self, tmp_path):
        """Files with raw HDF5 magic at offset 0 detect as v7.3."""
        f = tmp_path / "raw.hdf5"
        f.write_bytes(b"\x89HDF\r\n\x1a\n" + b"\x00" * 200)
        assert _detect_mat_format(str(f)) == "v73"

    def test_unknown_defaults_to_v5(self, tmp_path):
        """Unrecognised magic falls back to v5 (preserves pre-extension behaviour)."""
        f = tmp_path / "junk.mat"
        f.write_bytes(b"NOT A MATLAB FILE" + b"\x00" * 200)
        assert _detect_mat_format(str(f)) == "v5"


# ---------------------------------------------------------------------------
# Test 2 — round-trip on a synthetic v7.3 model
# ---------------------------------------------------------------------------


class TestV73LoaderRoundTrip:
    def test_dense_S(self, tmp_path):
        """Synthetic v7.3 model with dense S loads to a BaseMetabolicModel."""
        path = tmp_path / "synth.mat"
        _write_v73_synthetic_model(path, use_sparse_S=False)
        model = load_model_from_mat(str(path), model_struct_key="model")

        assert len(model.metabolites) == 3
        assert len(model.reactions) == 2
        assert len(model.genes) == 1

        # Sample IDs preserved
        assert "glc_c" in model.metabolites._dict
        assert "atp_c" in model.metabolites._dict
        assert "R_atp_synth" in model.reactions._dict
        assert "biomass_rxn" in model.reactions._dict
        assert "g_0001" in model.genes._dict

        # Bounds preserved
        r1 = model.reactions.get_by_id("R_atp_synth")
        assert r1.lower_bound == pytest.approx(0.0)
        assert r1.upper_bound == pytest.approx(1000.0)

        # Stoichiometry preserved (dense S path)
        glc = model.metabolites.get_by_id("glc_c")
        atp = model.metabolites.get_by_id("atp_c")
        assert r1._metabolites[glc] == pytest.approx(-1.0)
        assert r1._metabolites[atp] == pytest.approx(+1.0)

        # Objective parsed
        assert model._objective_expression_terms == {"biomass_rxn": 1.0}

    def test_sparse_S(self, tmp_path):
        """Synthetic v7.3 model with MATLAB-sparse S (data/ir/jc) loads cleanly."""
        path = tmp_path / "synth_sparse.mat"
        _write_v73_synthetic_model(path, use_sparse_S=True)
        model = load_model_from_mat(str(path), model_struct_key="model")

        assert len(model.metabolites) == 3
        assert len(model.reactions) == 2
        r2 = model.reactions.get_by_id("biomass_rxn")
        glc = model.metabolites.get_by_id("glc_c")
        atp = model.metabolites.get_by_id("atp_c")
        biomass = model.metabolites.get_by_id("biomass_c")
        assert r2._metabolites[glc] == pytest.approx(-0.5)
        assert r2._metabolites[atp] == pytest.approx(-1.5)
        assert r2._metabolites[biomass] == pytest.approx(+1.0)


# ---------------------------------------------------------------------------
# Test 3 — v5 + v7.3 paths produce equivalent BaseMetabolicModel for same source
# ---------------------------------------------------------------------------


class TestV5V73Equivalence:
    def _write_v5_synthetic_model(self, path: Path) -> None:
        """Write the same toy model as ``_write_v73_synthetic_model`` in v5 format."""
        S_mat = np.array(
            [
                [-1.0, -0.5],
                [+1.0, -1.5],
                [+0.0, +1.0],
            ],
            dtype=np.float64,
        )
        model_struct = {
            "model": {
                "rxns": np.array(
                    [["R_atp_synth", "biomass_rxn"]], dtype=object
                ),
                "mets": np.array(
                    [["glc_c", "atp_c", "biomass_c"]], dtype=object
                ),
                "genes": np.array([["g_0001"]], dtype=object),
                "rxnNames": np.array(
                    [["ATP synthesis", "Biomass production"]], dtype=object
                ),
                "subSystems": np.array([["energy", "biomass"]], dtype=object),
                "grRules": np.array([["g_0001", ""]], dtype=object),
                "S": S_mat,
                "lb": np.array([[0.0, 0.0]]),
                "ub": np.array([[1000.0, 1000.0]]),
                "c": np.array([[0.0, 1.0]]),
                "b": np.array([[0.0, 0.0, 0.0]]),
            }
        }
        scipy.io.savemat(str(path), model_struct, format="5")

    def test_v5_and_v73_loaders_produce_equivalent_models(self, tmp_path):
        """v5 + v7.3 substrates load to BaseMetabolicModels with matching topology."""
        v5_path = tmp_path / "model_v5.mat"
        v73_path = tmp_path / "model_v73.mat"
        self._write_v5_synthetic_model(v5_path)
        _write_v73_synthetic_model(v73_path, use_sparse_S=False)

        m5 = load_model_from_mat(str(v5_path), model_struct_key="model")
        m73 = load_model_from_mat(str(v73_path), model_struct_key="model")

        # Same metabolite + reaction + gene IDs (set equality, order-insensitive).
        assert {m.id for m in m5.metabolites} == {m.id for m in m73.metabolites}
        assert {r.id for r in m5.reactions} == {r.id for r in m73.reactions}
        assert {g.id for g in m5.genes} == {g.id for g in m73.genes}

        # Bounds match for each shared reaction
        for rxn in m5.reactions:
            r5 = rxn
            r73 = m73.reactions.get_by_id(rxn.id)
            assert r5.lower_bound == pytest.approx(r73.lower_bound)
            assert r5.upper_bound == pytest.approx(r73.upper_bound)

        # Objective matches
        assert m5._objective_expression_terms == m73._objective_expression_terms
