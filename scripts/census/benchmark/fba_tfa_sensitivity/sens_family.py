"""Separately declared sensitivity families of the FBA/TFA benchmark (PROTOCOL.md section 2).

A sensitivity family is the frozen primary family with a declared, enumerated change and its own label.
It is built here from the frozen primary bundles WITHOUT modifying any module of
``scripts/census/benchmark/fba_tfa``: the primary campaign fingerprint (benchmark code, frozen
bundles, manifest) and the resume command recorded for the primary campaign therefore stay valid.

Variant ``debris0`` (label ``core_glucose_floor_1e-06_debris0``): TFA (δ = 0) with the two float-debris
constants of the frozen TFA family set to exact 0, as the debris-dependence check of
``analysis/review_round1_checks.py`` (``cleaned_family``) did:

* H2Ot: ΔG′° and ΔG′ fixed at -2^-49 kJ/mol, i.e. the bounds of DGSTD_H2Ot and DG_H2Ot and the
  right-hand side of the row CC_DGSTD_H2Ot;
* ACALDt: ΔG′° fixed at -9/2^48 kJ/mol, i.e. the bounds of DGSTD_ACALDt and the right-hand side of
  the row CC_DGSTD_ACALDt (ΔG′ of ACALDt stays free through the concentrations).

Nothing else changes; the content digest field ``sha256`` of the constraint set is recomputed from
the edited content (the ``census_union_thermo.freeze_problem`` convention), so the family carries its
own fingerprint. The FBA family is not touched. :func:`assert_change_set` compares the variant with
the primary TFA family value by value (every bound, type, row coefficient, right-hand side and
indicator field) and raises unless exactly the declared entries changed, from the declared exact old
value to exact 0. :func:`build_variant` also checks the structural nesting (TFA = FBA + additions)
with the primary ``bench_family.assert_nesting``.
"""
from __future__ import annotations

import copy
import hashlib
import json
from fractions import Fraction
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent / "fba_tfa"
if str(BENCH) not in sys.path:
    sys.path.insert(0, str(BENCH))

import bench_common as bc  # noqa: E402  (sets the CENSUS import path)
from bench_family import Family, assert_nesting, load_core  # noqa: E402

H2OT_DEBRIS = Fraction(-1, 2**49)      # DGSTD_H2Ot = DG_H2Ot = -1.7763568394002505e-15 as stored
ACALDT_DEBRIS = Fraction(-9, 2**48)    # DGSTD_ACALDt = -3.197442310920451e-14 as stored


def _debris_edits():
    edits = []
    for kind, name, old in (("variable", "DGSTD_ACALDt", ACALDT_DEBRIS), ("variable", "DGSTD_H2Ot", H2OT_DEBRIS),
                            ("variable", "DG_H2Ot", H2OT_DEBRIS), ("row", "CC_DGSTD_ACALDt", ACALDT_DEBRIS),
                            ("row", "CC_DGSTD_H2Ot", H2OT_DEBRIS)):
        for field in ("lb", "ub"):
            edits.append({"kind": kind, "name": name, "field": field, "old": old, "new": Fraction(0)})
    return edits


VARIANTS = {
    "debris0": {
        "label": "core_glucose_floor_1e-06_debris0",
        "parent_label": "core_glucose_floor_1e-06",
        "condition": "TFA (δ = 0), debris removed",
        "folder": "sensitivity_debris0",
        "manifest": "manifest_debris0.json",
        "edits": _debris_edits(),
    },
}
DERIVED_METADATA = ("sha256",)  # content digest field, recomputed from the edited content


def family_name(variant: str) -> str:
    """The driver/runner family name of a variant (``core_<variant>``)."""
    if variant not in VARIANTS:
        raise ValueError(f"unknown family variant {variant!r}; declared: {sorted(VARIANTS)}")
    return "core_" + variant


def parse_family_name(name: str) -> str:
    """Inverse of :func:`family_name`; raises for anything that is not a declared core variant."""
    if not name.startswith("core_") or name[len("core_"):] not in VARIANTS:
        raise ValueError(f"{name!r} is not a declared sensitivity family (core_<variant>, variant in {sorted(VARIANTS)})")
    return name[len("core_"):]


def variant_folder(variant: str) -> Path:
    return bc.EXPERIMENT / VARIANTS[variant]["folder"]


def manifest_path(variant: str) -> Path:
    return variant_folder(variant) / VARIANTS[variant]["manifest"]


def _entries(data: dict, kind: str) -> dict:
    key = {"variable": "variables", "row": "constraints", "indicator": "indicators"}[kind]
    return {e["name"]: e for e in data[key]}


def content_digest(data: dict) -> str:
    """The ``sha256`` field convention of ``census_union_thermo.freeze_problem`` (its own ``digest``:
    sorted keys, default separators, no NaN), restated here so the runner does not import the model
    builder; :func:`apply_variant` checks it against the primary field before every use."""
    content = {k: v for k, v in data.items() if k != "sha256"}
    return hashlib.sha256(json.dumps(content, sort_keys=True, allow_nan=False).encode()).hexdigest()


def apply_variant(variant: str, data: dict) -> dict:
    """A deep copy of ``data`` with the declared edits; refuses unless every declared old value is found exactly."""
    if content_digest(data) != data.get("sha256"):
        raise ValueError("the primary constraint set does not match its own content digest")
    out = copy.deepcopy(data)
    tables = {kind: _entries(out, kind) for kind in ("variable", "row")}
    for e in VARIANTS[variant]["edits"]:
        entry = tables[e["kind"]].get(e["name"])
        if entry is None:
            raise ValueError(f"declared {e['kind']} {e['name']} is missing from the primary family")
        value = entry[e["field"]]
        if not isinstance(value, float) or Fraction(value) != e["old"]:
            raise ValueError(f"{e['kind']} {e['name']}.{e['field']} = {value!r}, declared {e['old']}")
        entry[e["field"]] = float(e["new"])
    out["sha256"] = content_digest(out)
    return out


def _same(a, b) -> bool:
    return type(a) is type(b) and a == b


def _exact(value):
    return str(Fraction(value)) if isinstance(value, (int, float)) and not isinstance(value, bool) else value


def change_set(primary: dict, variant: dict) -> dict:
    """Every difference between two constraint sets, value by value.

    Variables, rows and indicators are matched by name (their order must be identical, since the
    content digest depends on it); every field is compared, and a row's or indicator's expression
    coefficient by coefficient (a coefficient present on one side only is a change). Values compare
    equal only with the same JSON type and the same value."""
    changes, compared = [], {"variable_fields": 0, "row_fields": 0, "row_coefficients": 0,
                             "indicator_fields": 0, "indicator_coefficients": 0, "metadata_keys": 0}
    missing = object()

    def record(kind, name, field, old, new):
        changes.append({"kind": kind, "name": name, "field": field,
                        "old": None if old is missing else old, "new": None if new is missing else new,
                        "old_exact": None if old is missing else _exact(old),
                        "new_exact": None if new is missing else _exact(new),
                        "presence": "added" if old is missing else "removed" if new is missing else "both"})

    for key in sorted(set(primary) | set(variant)):
        if key in ("variables", "constraints", "indicators"):
            continue
        compared["metadata_keys"] += 1
        a, b = primary.get(key, missing), variant.get(key, missing)
        if a is missing or b is missing or not _same(a, b):
            record("metadata", key, key, a, b)
    for kind, key, ckey in (("variable", "variables", None), ("row", "constraints", "row_coefficients"),
                            ("indicator", "indicators", "indicator_coefficients")):
        pa, pb = primary.get(key, []), variant.get(key, [])
        if [e["name"] for e in pa] != [e["name"] for e in pb]:
            record(kind, "*", "order_or_membership", [e["name"] for e in pa], [e["name"] for e in pb])
        ea, eb = {e["name"]: e for e in pa}, {e["name"]: e for e in pb}
        for name in sorted(set(ea) | set(eb)):
            a, b = ea.get(name, missing), eb.get(name, missing)
            if a is missing or b is missing:
                record(kind, name, "entry", a, b)
                continue
            for field in sorted(set(a) | set(b)):
                fa, fb = a.get(field, missing), b.get(field, missing)
                if field == "expression" and isinstance(fa, dict) and isinstance(fb, dict):
                    for var in sorted(set(fa) | set(fb)):
                        compared[ckey] += 1
                        ca, cb = fa.get(var, missing), fb.get(var, missing)
                        if ca is missing or cb is missing or not _same(ca, cb):
                            record(kind, name, "expression." + var, ca, cb)
                    continue
                compared[{"variable": "variable_fields", "row": "row_fields", "indicator": "indicator_fields"}[kind]] += 1
                if fa is missing or fb is missing or not _same(fa, fb):
                    record(kind, name, field, fa, fb)
    return {"changes": changes, "n_changes": len(changes), "values_compared": compared}


def assert_change_set(variant: str, primary: dict, derived: dict) -> dict:
    """Raise unless the derived set differs from the primary one in exactly the declared entries."""
    cs = change_set(primary, derived)
    declared = {(e["kind"], e["name"], e["field"]): e for e in VARIANTS[variant]["edits"]}
    problems = []
    found = set()
    for c in cs["changes"]:
        key = (c["kind"], c["name"], c["field"])
        if c["kind"] == "metadata" and c["name"] in DERIVED_METADATA:
            if c["new"] != content_digest(derived):
                problems.append("content digest field is not the digest of the edited content")
            continue
        e = declared.get(key)
        if e is None:
            problems.append("undeclared change " + ".".join(map(str, key)))
            continue
        if c["presence"] != "both" or Fraction(c["old"]) != e["old"] or Fraction(c["new"]) != e["new"] \
                or not isinstance(c["new"], float):
            problems.append(f"{'.'.join(key)}: {c['old']!r} -> {c['new']!r}, declared {e['old']} -> {e['new']}")
        found.add(key)
    for key in sorted(set(declared) - found):
        problems.append("declared change not present " + ".".join(key))
    if problems:
        raise ValueError("change-set check failed: " + "; ".join(problems[:10]))
    return {"passed": True, "variant": variant, "label": VARIANTS[variant]["label"],
            "declared_changes": [{"kind": c["kind"], "name": c["name"], "field": c["field"], "old": c["old"],
                                  "new": c["new"], "old_exact": c["old_exact"], "new_exact": c["new_exact"]}
                                 for c in cs["changes"] if c["kind"] != "metadata"],
            "derived_metadata_changes": [{"field": c["name"], "old": c["old"], "new": c["new"]}
                                         for c in cs["changes"] if c["kind"] == "metadata"],
            "n_value_changes": sum(1 for c in cs["changes"] if c["kind"] != "metadata"),
            "values_compared": cs["values_compared"],
            "rule": "every variable field, row field, row coefficient, indicator field and indicator coefficient "
                    "compared by name with exact type and value equality; exactly the declared entries differ, "
                    "each from its declared exact old value to exact 0; the content digest field is recomputed"}


def declared_record(variant: str) -> dict | None:
    path = manifest_path(variant)
    return bc.load(path) if path.exists() else None


def build_variant(variant: str, fba: Family, tfa: Family, *, check_declared: bool = True) -> tuple[Family, dict]:
    """The variant TFA family with its change-set and nesting checks (both raise on a violation)."""
    data = apply_variant(variant, tfa.data)
    cs = assert_change_set(variant, tfa.data, data)
    out = Family(label=tfa.label, data=data, counted=list(tfa.counted), epsilon=tfa.epsilon,
                 annotations=tfa.annotations,
                 source={**tfa.source, "variant": variant, "variant_label": VARIANTS[variant]["label"],
                         "derived_from_tfa_family_sha256": tfa.family_sha256,
                         "derived_by": "scripts/census/benchmark/fba_tfa_sensitivity/sens_family.py::apply_variant"})
    nesting = assert_nesting(fba, out)
    primary_nesting = assert_nesting(fba, tfa)
    same_shape = {k: nesting[k] == primary_nesting[k] for k in ("fba_variables", "tfa_variables", "fba_rows",
                                                                 "tfa_rows", "added_indicators")}
    if not all(same_shape.values()):
        raise ValueError(f"variant changes the family shape: {same_shape}")
    report = {"variant": variant, "label": VARIANTS[variant]["label"], "condition": VARIANTS[variant]["condition"],
              "change_set": cs, "nesting": nesting, "shape_identical_to_primary": same_shape,
              "fba_family_sha256": fba.family_sha256, "primary_tfa_family_sha256": tfa.family_sha256,
              "variant_tfa_family_sha256": out.family_sha256, "variant_original_data_sha256_field": data["sha256"],
              "primary_original_data_sha256_field": tfa.data["sha256"]}
    if check_declared:
        rec = declared_record(variant)
        if rec is None:
            raise ValueError(f"{manifest_path(variant)} is missing: a sensitivity family runs only once declared")
        fam = rec["family"]
        expect = {"fba_family_sha256": fam["fba_family_sha256"],
                  "primary_tfa_family_sha256": fam["primary_tfa_family_sha256"],
                  "variant_tfa_family_sha256": fam["variant_tfa_family_sha256"]}
        got = {k: report[k] for k in expect}
        if got != expect:
            raise ValueError(f"family fingerprints differ from the declaration {manifest_path(variant).name}: {got} != {expect}")
        report["declared_fingerprints_match"] = True
    return out, report


def load_core_variant(variant: str, *, rebuild: bool = True, check_declared: bool = True):
    """``bench_family.load_core`` followed by :func:`build_variant`: (fba, variant tfa, info)."""
    fba, tfa, info = load_core(rebuild=rebuild)
    tfa_v, report = build_variant(variant, fba, tfa, check_declared=check_declared)
    info = {**info, "nesting": report["nesting"], "variant": report}
    return fba, tfa_v, info


def transfer_witness(variant: str, point: dict) -> dict:
    """Map a primary W witness point into the debris0 variant (the review_round1_checks ``shifted`` transform).

    DGSTD_r -> DGSTD_r - debris_r and DG_r -> DG_r - debris_r for r in {ACALDt, H2Ot}, which keeps the
    GIBBS rows; no flux, concentration, binary or counted activity changes."""
    if variant != "debris0":
        raise ValueError("witness transfer is defined for debris0 only")
    x = {k: Fraction(v) for k, v in point.items()}
    for r, s in (("ACALDt", ACALDT_DEBRIS), ("H2Ot", H2OT_DEBRIS)):
        x[f"DGSTD_{r}"] -= s
        x[f"DG_{r}"] -= s
    return x


def reset_inactive_directions(x: dict) -> tuple[dict, list]:
    """For a debris reaction with zero flux (v = F = R = 0), set NU = 1, FU = BU = 0 (the
    review_round1_checks ``repair_inactive`` step: a free choice for a zero flux). Returns (point, reset)."""
    y, reset = dict(x), []
    for r in ("ACALDt", "H2Ot"):
        if y[r] == 0 and y.get(f"F_{r}", 0) == 0 and y.get(f"R_{r}", 0) == 0:
            if (y[f"NU_{r}"], y[f"FU_{r}"], y[f"BU_{r}"]) != (1, 0, 0):
                y[f"NU_{r}"], y[f"FU_{r}"], y[f"BU_{r}"] = Fraction(1), Fraction(0), Fraction(0)
                reset.append(r)
    return y, reset
