"""Pre-run tests of the debris0 sensitivity family of the FBA/TFA benchmark
(results/census/fba_tfa_benchmark/sensitivity_debris0/ADDENDUM.md).

Run (single process):
  CENSUS_TEST_LEDGER=$(mktemp -d)/l.jsonl python -m pytest tests/census/test_fba_tfa_debris0.py -o addopts="" -q
"""
from __future__ import annotations

import copy
from fractions import Fraction
import importlib.util
from pathlib import Path
import sys

import pytest

SENS = Path(__file__).resolve().parents[2] / "scripts/census/benchmark/fba_tfa_sensitivity"
sys.path.insert(0, str(SENS))

sys.path.insert(0, str(SENS.parent / "fba_tfa"))
import bench_common as bc  # noqa: E402  (puts the exact toolchain folder on sys.path)

for _module in ("z3", "cvc5"):
    pytest.importorskip(_module, reason=f"{_module} is not installed: exact toolchain of docs/census/TOOLCHAIN.md")

#: Inputs that a clean checkout does not hold: the benchmark records and the frozen core
#: families (CENSUS data archive), and the pinned Ethos checker with its CPC signatures.
HAVE_RECORDS = (bc.EXPERIMENT / "manifest.json").is_file() and all(
    (bc.FROZEN / f"core_{arm}.json.gz").is_file() for arm in ("fba", "tfa"))
HAVE_PROOF_TOOLS = any((folder / "ethos").is_file()
                       for folder in (bc.EXPERIMENT / "proof_tools", bc.PROOF_TOOLS_SOURCE))
NO_RECORDS = ("needs the benchmark records and the frozen core families under results/census/ "
              "(CENSUS data archive, docs/census/DATA.md)")
NO_PROOF_TOOLS = ("needs the pinned Ethos checker and CPC signatures (docs/census/TOOLCHAIN.md) in "
                  "the benchmark's proof_tools folder")
needs_records = pytest.mark.skipif(not HAVE_RECORDS, reason=NO_RECORDS)
needs_proof_tools = pytest.mark.skipif(not HAVE_PROOF_TOOLS, reason=NO_PROOF_TOOLS)

import sens_family as sf  # noqa: E402
from bench_family import assert_nesting, build_spec, load_core  # noqa: E402
import check_variant as cv  # noqa: E402
import sens_driver  # noqa: E402

H2O, ACALD = Fraction(-1, 2**49), Fraction(-9, 2**48)
EXPECTED = {(kind, name, field): old
            for kind, name, old in (("variable", "DGSTD_H2Ot", H2O), ("variable", "DG_H2Ot", H2O),
                                    ("row", "CC_DGSTD_H2Ot", H2O), ("variable", "DGSTD_ACALDt", ACALD),
                                    ("row", "CC_DGSTD_ACALDt", ACALD))
            for field in ("lb", "ub")}


@pytest.fixture(scope="module")
def fams():
    if not HAVE_RECORDS:
        pytest.skip(NO_RECORDS)
    fba, tfa, _ = load_core(rebuild=False)
    tfa_v, report = sf.build_variant("debris0", fba, tfa, check_declared=True)
    return fba, tfa, tfa_v, report


def test_change_set_is_exactly_the_declared_debris_entries(fams):
    _fba, tfa, tfa_v, report = fams
    cs = sf.change_set(tfa.data, tfa_v.data)
    values = {(c["kind"], c["name"], c["field"]): c for c in cs["changes"] if c["kind"] != "metadata"}
    assert set(values) == set(EXPECTED)
    for key, c in values.items():
        assert Fraction(c["old"]) == EXPECTED[key] and c["new"] == 0.0 and type(c["new"]) is float, key
    assert [c["name"] for c in cs["changes"] if c["kind"] == "metadata"] == ["sha256"]
    assert tfa_v.data["sha256"] == sf.content_digest(tfa_v.data) and tfa.data["sha256"] == sf.content_digest(tfa.data)
    assert report["change_set"]["passed"] and report["change_set"]["n_value_changes"] == 10
    assert sum(report["change_set"]["values_compared"].values()) > 10000
    # the only nonzero constants below 1e-9 of the primary TFA family are the declared ones; none remain
    small = {(x["kind"], x["name"], x["field"]) for x in cv.small_constants(tfa.data)}
    assert small == set(EXPECTED) and cv.small_constants(tfa_v.data) == []


def test_change_set_check_rejects_any_other_change_or_a_missing_one(fams):
    _fba, tfa, tfa_v, _ = fams
    extra = copy.deepcopy(tfa_v.data)
    row = next(c for c in extra["constraints"] if c["name"].startswith("GIBBS_"))
    var = next(iter(row["expression"]))
    row["expression"][var] = row["expression"][var] + 2.0**-40
    with pytest.raises(ValueError, match="undeclared change"):
        sf.assert_change_set("debris0", tfa.data, extra)
    missing = copy.deepcopy(tfa_v.data)
    next(v for v in missing["variables"] if v["name"] == "DG_H2Ot")["lb"] = float(H2O)
    with pytest.raises(ValueError, match="DG_H2Ot"):
        sf.assert_change_set("debris0", tfa.data, missing)
    integer_zero = copy.deepcopy(tfa_v.data)
    next(v for v in integer_zero["variables"] if v["name"] == "DG_H2Ot")["ub"] = 0
    with pytest.raises(ValueError):
        sf.assert_change_set("debris0", tfa.data, integer_zero)


def test_variant_equals_the_review_cleaned_family(fams):
    """The edit is the one review_round1_checks.cleaned_family made for validation (reused logic)."""
    _fba, tfa, tfa_v, _ = fams
    path = Path(__file__).resolve().parents[2] / "scripts/census/benchmark/analysis/review_round1_checks.py"
    spec = importlib.util.spec_from_file_location("review_round1_checks", path)
    review = importlib.util.module_from_spec(spec)
    dont_write = sys.dont_write_bytecode
    sys.dont_write_bytecode = True        # never write a bytecode cache next to the analysis scripts
    try:
        spec.loader.exec_module(review)
    finally:
        sys.dont_write_bytecode = dont_write
    clean, edits, _ = review.cleaned_family(tfa.data)
    assert len(edits) == 5
    assert sf.content_digest(clean) == sf.content_digest(tfa_v.data)   # same content, same JSON types


def test_variant_is_the_fba_family_plus_additions_and_fba_is_the_primary_one(fams):
    fba, tfa, tfa_v, report = fams
    nest, prim = assert_nesting(fba, tfa_v), assert_nesting(fba, tfa)
    assert nest["nested"] and (nest["added_variables"], nest["added_rows"], nest["added_indicators"]) == \
        (prim["added_variables"], prim["added_rows"], prim["added_indicators"]) == (944, 399, 433)
    assert report["fba_family_sha256"] == fba.family_sha256
    rec = cv.recorded_primary_fingerprints()
    assert rec["family_pairs"] == [(fba.family_sha256, tfa.family_sha256)]
    for c in (36, 37, 39):
        assert rec["base_query"][f"fba_C{c}"] == [build_spec(fba, c)["sha256"]]
        assert rec["base_query"][f"tfa_C{c}"] == [build_spec(tfa, c)["sha256"]]


def test_query_fingerprints_differ_from_the_primary_ones(fams):
    fba, tfa, tfa_v, _ = fams
    assert tfa_v.family_sha256 != tfa.family_sha256
    s = sorted(fba.possible)[:36]
    for c in (36, 37, 39):
        for kw in ({}, {"pattern": s}, {"unseen": s[:5]}, {"cuts": [s[:10], s[5:20]]}):
            a, b = build_spec(tfa, c, **kw), build_spec(tfa_v, c, **kw)
            assert a["sha256"] != b["sha256"], (c, kw)
            assert a["query"]["family_sha256"] != b["query"]["family_sha256"]


def test_primary_W_witness_records_remain_exactly_valid_in_the_variant(fams):
    fba, tfa, tfa_v, _ = fams
    res = cv.witness_transfer("debris0", fba, tfa, tfa_v)
    assert res["n_records"] == 186 and res["n_distinct_supports"] == 144
    assert res["valid_in_primary"] == 186 and res["supports_unchanged"] == 186
    assert res["valid_in_variant_after_inactive_reset"] == 186 and res["invalid"] == []
    assert res["valid_in_variant_strict"] == 93






@needs_records
def test_variant_fingerprint_binds_the_variant_code_and_declaration():
    fp = sens_driver.variant_campaign_fingerprint("core_debris0")
    primary = sens_driver.PRIMARY_CAMPAIGN_FINGERPRINT("core")
    assert fp["digest"] != primary["digest"]
    assert fp["code_sha256"] == primary["code_sha256"] and fp["bundles_sha256"] == primary["bundles_sha256"]
    assert fp["variant_manifest_sha256"] == bc.sha256_file(sf.manifest_path("debris0"))
    assert set(fp["variant_code_sha256"]) >= {"sens_family.py", "sens_runner.py", "sens_driver.py"}
    with pytest.raises(ValueError):
        sens_driver.variant_campaign_fingerprint("core")
    assert sens_driver.translate(["--family-variant", "debris0", "--arms", "B"]) == ["--arms", "B", "--family", "core_debris0"]
    assert sens_driver.translate(["--family", "core_debris0"]) == ["--family", "core_debris0"]
    with pytest.raises(SystemExit):
        sens_driver.translate(["--family-variant", "debris0", "--family", "core"])


def test_variant_build_refuses_an_undeclared_fingerprint(fams, monkeypatch):
    fba, tfa, _, _ = fams
    rec = copy.deepcopy(sf.declared_record("debris0"))
    rec["family"]["variant_tfa_family_sha256"] = "0" * 64
    monkeypatch.setattr(sf, "declared_record", lambda variant: rec)
    with pytest.raises(ValueError, match="declaration"):
        sf.build_variant("debris0", fba, tfa, check_declared=True)
    with pytest.raises(ValueError):
        sf.parse_family_name("core")
