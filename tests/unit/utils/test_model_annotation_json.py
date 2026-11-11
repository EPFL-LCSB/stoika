"""Unit tests for the JSON annotation route in ``stoika.utils.model_annotation``.

The route exists because a cobra JSON round-trip is lossy for stoika-style
JSON models (it drops ``thermo_data``, per-metabolite ``thermo``, per-reaction
``thermo``, ``variables``, ``constraints``, ...). These tests pin both halves of
the contract: the annotations get written, and *nothing else changes*.
"""

from __future__ import annotations

import json

import pytest

from stoika.cli.annotate_model import cli_main
from stoika.utils.model_annotation import (
    _split_accessions,
    annotate_json_model_dict,
    annotate_json_model_file,
    diff_json_models_ignoring_annotation,
)


def _model_dict() -> dict:
    """A miniature model shaped like the honeybee-gut GEMs.

    Carries every feature that matters: identifiers hidden in ``notes``, a
    ``seed_id`` annotation under a key the resolver does not look for, pinned
    equality bounds, a stray lowercase compartment alongside its uppercase
    sibling, and stoika-only blocks that cobra's JSON schema would drop.
    """
    return {
        "metabolites": [
            {
                "id": "atp_c",
                "name": "ATP",
                "compartment": "C_c",
                "charge": 0,
                "formula": "C10H14N5O13P3",
                "notes": {
                    "KEGG Compound": "C00002;D08646",
                    "MetaNetX (MNX) Chemical": "MNXM3",
                    "SEED Compound": "cpd00002",
                    "Human Metabolome Database": "HMDB00538",
                },
                "annotation": {"seed_id": "cpd00002"},
                "thermo": {"id": "cpd00002", "deltaGf_std": -692.65},
                "kind": "Metabolite",
            },
            {
                "id": "seramp_c",
                "name": "Stray-compartment metabolite",
                "compartment": "c",
                "charge": 0,
                "formula": "C3H7NO3",
                "notes": {"CHARGE": "0"},
                "thermo": {"id": None},
                "kind": "Metabolite",
            },
        ],
        "reactions": [
            {
                "id": "Growth",
                "name": "Biomass",
                "metabolites": {"atp_c": -1.0},
                "lower_bound": 0.2,
                "upper_bound": 0.2,
                "gene_reaction_rule": "b0001 and b0002",
                "notes": {"GENE ASSOCIATION": "b0001 and b0002"},
                "thermo": {"computed": False},
            }
        ],
        "genes": [{"id": "b0001", "name": "g1"}, {"id": "b0002", "name": "g2"}],
        "id": "MiniBee",
        "name": "MiniBee",
        "compartments": {"C_c": {"name": "Cytosol"}, "c": {"name": "Cytosol"}},
        "solver": "optlang-cplex",
        "objective": {"Growth": 1.0},
        "variables": [{"id": "atp_c", "kind": "LogConcentration"}],
        "constraints": [{"id": "Growth", "kind": "NegativeDeltaG"}],
        "kind": "ThermoModel",
        "thermo_data": {"name": "legacy", "metabolites": {}},
        "temperature": 298.15,
        "min_ph": 3,
        "max_ph": 9,
    }


@pytest.fixture
def source_model(tmp_path):
    path = tmp_path / "mini.json"
    with path.open("w", encoding="utf-8") as handle:
        json.dump(_model_dict(), handle)
    return path


def test_split_accessions_handles_semicolon_lists_and_scalars():
    assert _split_accessions("C00002;D08646") == ["C00002", "D08646"]
    assert _split_accessions("cpd00002") == ["cpd00002"]
    assert _split_accessions(["a", "b;c", "a"]) == ["a", "b", "c"]
    assert _split_accessions(None) == []
    assert _split_accessions(" ; ") == []


def test_seed_ids_are_lifted_from_the_nonstandard_annotation_key():
    model = _model_dict()
    counts = annotate_json_model_dict(model, namespaces=("seed.compound",))
    assert counts["seed.compound"] == 1
    assert model["metabolites"][0]["annotation"]["seed.compound"] == "cpd00002"
    # The stray-compartment metabolite has no SEED id anywhere and must not
    # gain an empty annotation dict.
    assert "annotation" not in model["metabolites"][1]


def test_notes_sourced_namespaces_become_lists_when_multivalued():
    model = _model_dict()
    annotate_json_model_dict(
        model, namespaces=("kegg.compound", "metanetx.chemical", "hmdb")
    )
    annotation = model["metabolites"][0]["annotation"]
    assert annotation["kegg.compound"] == ["C00002", "D08646"]
    assert annotation["metanetx.chemical"] == "MNXM3"
    assert annotation["hmdb"] == "HMDB00538"


def test_bigg_namespace_falls_back_to_the_metabolite_id():
    model = _model_dict()
    annotate_json_model_dict(model, namespaces=("bigg.metabolite",))
    assert model["metabolites"][0]["annotation"]["bigg.metabolite"] == "atp"
    assert model["metabolites"][1]["annotation"]["bigg.metabolite"] == "seramp"


def test_existing_values_are_preserved_unless_overwrite():
    model = _model_dict()
    model["metabolites"][0]["annotation"]["bigg.metabolite"] = "handcurated"
    annotate_json_model_dict(model, namespaces=("bigg.metabolite",))
    assert model["metabolites"][0]["annotation"]["bigg.metabolite"] == "handcurated"

    annotate_json_model_dict(model, namespaces=("bigg.metabolite",), overwrite=True)
    assert model["metabolites"][0]["annotation"]["bigg.metabolite"] == "atp"


def test_unknown_namespace_is_rejected():
    with pytest.raises(ValueError, match="Unknown annotation namespace"):
        annotate_json_model_dict(_model_dict(), namespaces=("inchi",))


def test_file_route_refuses_to_write_over_its_input(source_model):
    with pytest.raises(ValueError, match="in place"):
        annotate_json_model_file(source_model, source_model)


def test_write_path_is_lossless_and_provably_so(source_model, tmp_path):
    """Everything cobra's JSON schema would drop must survive verbatim."""
    out = tmp_path / "mini_annotated.json"
    annotate_json_model_file(
        source_model,
        out,
        namespaces=("kegg.compound", "metanetx.chemical", "bigg.metabolite", "seed.compound"),
    )

    report = diff_json_models_ignoring_annotation(source_model, out)
    assert report["lossless"] is True, report.get("differences")
    assert report["src_reserialises_byte_identically"] is True

    src = json.loads(source_model.read_text())
    dst = json.loads(out.read_text())

    assert list(dst.keys()) == list(src.keys())
    for block in ("thermo_data", "variables", "constraints", "kind", "objective",
                  "solver", "temperature", "min_ph", "max_ph", "compartments"):
        assert dst[block] == src[block]

    assert [m["id"] for m in dst["metabolites"]] == [m["id"] for m in src["metabolites"]]
    assert [r["id"] for r in dst["reactions"]] == [r["id"] for r in src["reactions"]]
    assert [g["id"] for g in dst["genes"]] == [g["id"] for g in src["genes"]]

    for src_met, dst_met in zip(src["metabolites"], dst["metabolites"]):
        for field in ("name", "compartment", "charge", "formula", "notes", "thermo", "kind"):
            assert dst_met.get(field) == src_met.get(field)

    for src_rxn, dst_rxn in zip(src["reactions"], dst["reactions"]):
        assert dst_rxn == src_rxn

    growth = next(r for r in dst["reactions"] if r["id"] == "Growth")
    assert (growth["lower_bound"], growth["upper_bound"]) == (0.2, 0.2)


def test_diff_reports_a_real_mutation(source_model, tmp_path):
    """The proof must be able to fail: a touched bound has to be caught."""
    out = tmp_path / "mini_broken.json"
    model = json.loads(source_model.read_text())
    annotate_json_model_dict(model, namespaces=("seed.compound",))
    model["reactions"][0]["lower_bound"] = 0.0
    with out.open("w", encoding="utf-8") as handle:
        json.dump(model, handle)

    report = diff_json_models_ignoring_annotation(source_model, out)
    assert report["lossless"] is False
    assert any("lower_bound" in d for d in report["differences"])


def test_cli_json_route_writes_and_verifies(source_model, tmp_path):
    out = tmp_path / "cli_annotated.json"
    rc = cli_main(
        [
            "--model", str(source_model),
            "--output", str(out),
            "--namespaces", "seed.compound", "bigg.metabolite",
            "--verify",
        ]
    )
    assert rc == 0
    dst = json.loads(out.read_text())
    assert dst["metabolites"][0]["annotation"]["seed.compound"] == "cpd00002"
    assert dst["thermo_data"] == json.loads(source_model.read_text())["thermo_data"]


def test_cli_verify_fails_loudly_on_a_lossy_write(source_model, tmp_path, monkeypatch):
    out = tmp_path / "cli_lossy.json"

    def _lossy(src, dst, **kwargs):
        model = json.loads(open(src, encoding="utf-8").read())
        del model["thermo_data"]
        with open(dst, "w", encoding="utf-8") as handle:
            json.dump(model, handle)
        return {"metabolites_total": 2, "metabolites_touched": 0}

    monkeypatch.setattr(
        "stoika.utils.model_annotation.annotate_json_model_file", _lossy
    )
    rc = cli_main(
        ["--model", str(source_model), "--output", str(out), "--verify"]
    )
    assert rc == 1


def test_cli_rejects_an_unsupported_suffix(tmp_path):
    bogus = tmp_path / "model.mat"
    bogus.write_bytes(b"not a model")
    rc = cli_main(["--model", str(bogus), "--output", str(tmp_path / "o.mat")])
    assert rc == 2


def test_cli_sbml_route_still_dispatches_to_the_sbml_path(tmp_path, monkeypatch):
    """The .xml branch must keep calling the cobra SBML reader/writer."""
    called = {}

    def _fake_sbml(args):
        called["model"] = args.model
        return 0

    monkeypatch.setattr("stoika.cli.annotate_model._annotate_sbml", _fake_sbml)
    sbml = tmp_path / "model.xml"
    sbml.write_text("<sbml/>")
    rc = cli_main(["--model", str(sbml), "--output", str(tmp_path / "out.xml")])
    assert rc == 0
    assert called["model"] == sbml
