#!/usr/bin/env python
"""Pre-run checks of a declared sensitivity family; writes <variant folder>/family/variant_check.json.

1. Change set: the variant TFA family against the primary one, value by value (sens_family.assert_change_set).
2. Nesting: the variant TFA family is the FBA family plus rows, variables and indicators only, with the
   same shape as the primary TFA family (bench_family.assert_nesting).
3. Small constants: every nonzero value with |x| < 1e-9 (bounds, right-hand sides, coefficients) in the
   primary and in the variant TFA family.
4. Fingerprints: the FBA family and its base queries are those the primary campaign ran (compared with
   the ``family_loaded`` and ``compiled`` events of main/runs, read only); the variant TFA family and every
   kind of TFA query (base, exact pattern, unseen set, blocked supports) get fingerprints different from
   the primary ones.
5. Primary W witnesses: every exactly validated TFA (δ = 0) witness record of arms B, C and D in main/runs
   is mapped into the variant (sens_family.transfer_witness: DGSTD and DG of the two debris reactions
   shifted by the debris, so the GIBBS rows hold) and re-validated with the benchmark validator
   (independent evaluator + CENSUS audit, tolerance 0, ceiling of its run, FBA nesting). A record that
   fails only because an inactive debris reaction keeps a direction binary that is now inconsistent is
   re-validated after reset_inactive_directions (NU = 1); both counts are reported.

Nothing under main/, pilot/, analysis/ or report/ is written.
Usage (from the repository root):
  python scripts/census/benchmark/fba_tfa_sensitivity/check_variant.py --variant debris0 [--no-declared]
"""
from __future__ import annotations

import argparse
from fractions import Fraction
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sens_family as sf  # noqa: E402
import bench_common as bc  # noqa: E402
from bench_family import build_spec, load_core  # noqa: E402
from bench_validate import validate_point  # noqa: E402

PRIMARY_RUNS = bc.EXPERIMENT / "main" / "runs"
TFA_WITNESS_ROLE = {"B": "B_filter", "C": "enumerate_tfa", "D": "census"}
CEILINGS = (36, 37, 39)


def small_constants(data: dict, limit: float = 1e-9) -> list:
    out = []
    for v in data["variables"]:
        for k in ("lb", "ub"):
            x = v[k]
            if x is not None and x != 0 and abs(x) < limit:
                out.append({"kind": "variable", "name": v["name"], "field": k, "value": x, "exact": str(Fraction(x))})
    for kind, key in (("row", "constraints"), ("indicator", "indicators")):
        for c in data[key]:
            for k in ("lb", "ub", "rhs"):
                x = c.get(k)
                if isinstance(x, float) and x != 0 and abs(x) < limit:
                    out.append({"kind": kind, "name": c["name"], "field": k, "value": x, "exact": str(Fraction(x))})
            for n, x in c["expression"].items():
                if x != 0 and abs(x) < limit:
                    out.append({"kind": kind, "name": c["name"], "field": "expression." + n, "value": x,
                                "exact": str(Fraction(x))})
    return out


def primary_tfa_witnesses() -> list[dict]:
    recs = []
    for folder in sorted(PRIMARY_RUNS.iterdir()):
        arm = folder.name.rsplit("_", 1)[-1]
        if arm not in TFA_WITNESS_ROLE or not (folder / "witnesses.jsonl").exists():
            continue
        for w in bc.read_jsonl(folder / "witnesses.jsonl"):
            if w.get("role", "").startswith(TFA_WITNESS_ROLE[arm]):
                recs.append({"run_id": folder.name, "ceiling": int(folder.name[1:3]), "w": w})
    return recs


def witness_transfer(variant: str, fba, tfa, tfa_v) -> dict:
    rows, distinct = [], set()
    for rec in primary_tfa_witnesses():
        w, c = rec["w"], rec["ceiling"]
        members = sorted(w["members"])
        prim = validate_point(tfa, w["point"], ceiling=c, nesting_family=fba)
        x = sf.transfer_witness(variant, w["point"])
        strict = validate_point(tfa_v, x, ceiling=c, nesting_family=fba)
        reset = []
        final = strict
        if not strict["valid"]:
            y, reset = sf.reset_inactive_directions(x)
            final = validate_point(tfa_v, y, ceiling=c, nesting_family=fba)
        distinct.add("+".join(members))
        rows.append({"run_id": rec["run_id"], "role": w.get("role"), "C": c, "size": len(members),
                     "support_unchanged": final["support"] == members and prim["support"] == members,
                     "valid_primary": prim["valid"], "valid_variant_strict": strict["valid"],
                     "valid_variant_after_reset": final["valid"], "reset": reset,
                     "failures": [] if final["valid"] else final["failures"][:5]})
    per_run = {}
    for r in rows:
        per_run[r["run_id"]] = per_run.get(r["run_id"], 0) + 1
    return {"n_records": len(rows), "n_distinct_supports": len(distinct), "records_per_run": per_run,
            "valid_in_primary": sum(r["valid_primary"] for r in rows),
            "valid_in_variant_strict": sum(r["valid_variant_strict"] for r in rows),
            "valid_in_variant_after_inactive_reset": sum(r["valid_variant_after_reset"] for r in rows),
            "supports_unchanged": sum(r["support_unchanged"] for r in rows),
            "resets_by_reaction": {r: sum(r in x["reset"] for x in rows) for r in ("ACALDt", "H2Ot")},
            "invalid": [r for r in rows if not r["valid_variant_after_reset"]],
            "validator": "bench_validate.validate_point (independent evaluator + CENSUS audit, tolerance 0, "
                         "ceiling of the run, FBA nesting)"}


def recorded_primary_fingerprints() -> dict:
    fam, base = set(), {}
    for folder in sorted(PRIMARY_RUNS.iterdir()):
        if not (folder / "events.jsonl").exists():
            continue
        for e in bc.read_jsonl(folder / "events.jsonl"):
            if e["event"] == "family_loaded":
                fam.add((e["fba_family_sha256"], e["tfa_family_sha256"]))
            elif e["event"] == "compiled":
                base.setdefault((e["family"], int(folder.name[1:3])), set()).add(e["base_query_sha256"])
    return {"family_pairs": sorted(fam), "base_query": {f"{k[0]}_C{k[1]}": sorted(v) for k, v in sorted(base.items())}}


def fingerprints(fba, tfa, tfa_v) -> dict:
    rec = recorded_primary_fingerprints()
    out = {"fba_family_sha256": fba.family_sha256, "primary_tfa_family_sha256": tfa.family_sha256,
           "variant_tfa_family_sha256": tfa_v.family_sha256,
           "recorded_primary_family_pairs": rec["family_pairs"], "per_ceiling": {}}
    out["fba_family_is_the_recorded_primary_one"] = all(p[0] == fba.family_sha256 for p in rec["family_pairs"])
    out["primary_tfa_family_is_the_recorded_one"] = all(p[1] == tfa.family_sha256 for p in rec["family_pairs"])
    out["variant_tfa_family_differs"] = tfa_v.family_sha256 not in {p[1] for p in rec["family_pairs"]} \
        and tfa_v.family_sha256 != tfa.family_sha256
    s36 = sorted(fba.possible)[:36]
    for c in CEILINGS:
        f_base = build_spec(fba, c)["sha256"]
        t_base, v_base = build_spec(tfa, c)["sha256"], build_spec(tfa_v, c)["sha256"]
        kinds = {"pattern": {"pattern": s36}, "unseen": {"unseen": s36[:5]}, "cuts": {"cuts": [s36[:10], s36[5:20]]}}
        other = {k: (build_spec(tfa, c, **kw)["sha256"], build_spec(tfa_v, c, **kw)["sha256"]) for k, kw in kinds.items()}
        out["per_ceiling"][f"C{c}"] = {
            "fba_base_query_sha256": f_base,
            "fba_base_equals_recorded_primary": rec["base_query"].get(f"fba_C{c}") == [f_base],
            "primary_tfa_base_query_sha256": t_base,
            "primary_tfa_base_equals_recorded": rec["base_query"].get(f"tfa_C{c}") == [t_base],
            "variant_tfa_base_query_sha256": v_base,
            "variant_tfa_base_differs": v_base != t_base,
            "variant_tfa_queries_differ": {k: a != b for k, (a, b) in other.items()}}
    return out


def run_checks(variant: str, *, check_declared: bool = True) -> dict:
    fba, tfa, _info = load_core(rebuild=False)
    tfa_v, report = sf.build_variant(variant, fba, tfa, check_declared=check_declared)
    return {"variant": variant, "label": sf.VARIANTS[variant]["label"],
            "change_set": report["change_set"], "nesting": report["nesting"],
            "shape_identical_to_primary": report["shape_identical_to_primary"],
            "small_constants_primary_tfa": small_constants(tfa.data),
            "small_constants_variant_tfa": small_constants(tfa_v.data),
            "small_constants_fba": small_constants(fba.data),
            "fingerprints": fingerprints(fba, tfa, tfa_v),
            "primary_W_witnesses_in_variant": witness_transfer(variant, fba, tfa, tfa_v),
            "declared_fingerprints_match": report.get("declared_fingerprints_match")}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variant", required=True, choices=sorted(sf.VARIANTS))
    ap.add_argument("--no-declared", action="store_true",
                    help="skip the comparison with the declared fingerprints (only before the declaration exists)")
    a = ap.parse_args()
    out = run_checks(a.variant, check_declared=not a.no_declared)
    out["script"] = "scripts/census/benchmark/fba_tfa_sensitivity/check_variant.py"
    out["utc"] = bc.utc()
    path = sf.variant_folder(a.variant) / "family" / "variant_check.json"
    bc.save(path, out)
    w = out["primary_W_witnesses_in_variant"]
    print(path, "| changes", out["change_set"]["n_value_changes"], "| nested", out["nesting"]["nested"],
          "| W records", w["n_records"], "strict", w["valid_in_variant_strict"], "after reset",
          w["valid_in_variant_after_inactive_reset"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
