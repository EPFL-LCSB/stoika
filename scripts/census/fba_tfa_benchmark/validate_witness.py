"""Independent exact validation of an archived TFA witness (FBA/TFA benchmark, 2026-11-26).

Written for the controlled FBA/TFA benchmark (PI spec sections 2, 3, 5). It does
not import any CENSUS checker: every bound, row and indicator of the frozen
family is re-evaluated here in exact rational arithmetic (fractions.Fraction).
Float coefficients of the frozen family are read as the exact binary rationals
they denote, which is the coefficient scope the archived CENSUS audits used.

Checks, all against ``original_data`` of the frozen bundle (the full original
constraints, before any zero elimination):
  * every variable bound, binary integrality (value in {0, 1});
  * every linear row (lb <= a.x <= ub);
  * every indicator (binary == active_value  =>  expression sense rhs);
  * counted support = counted reactions with non-zero net flux; each active
    counted net flux satisfies |v| >= epsilon, where epsilon is the frozen value:
    the binary double the archive stored (strictly below 10^-6). Fluxes in
    [double(1e-6), 10^-6) are listed under active_below_eps_decimal as an
    annotation and do not fail the verdict (one epsilon for queries, proofs
    and validation);
  * support size against the ceiling;
  * thermodynamic sign consistency of every active counted reaction with an
    estimate (sign(DG) opposite to sign(v), or DG == 0, the delta = 0 case),
    and whether the same point would also pass a positive margin delta;
  * FBA nesting: the flux part of the TFA point evaluated on the frozen FBA
    family's rows and bounds.

Usage:
  python scripts/census/fba_tfa_benchmark/validate_witness.py --tfa <core_tfa.json.gz> \
      --fba <core_fba.json.gz> --worker <worker.json.gz> --epsilon 1e-6 --ceiling 37 --out <json>
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def q(value) -> Fraction:
    # float -> exact binary rational; str -> exact decimal/rational literal
    return Fraction(value)


def evaluate_family(data: dict, x: dict[str, Fraction], *, require_all: bool = True) -> dict:
    failures: list[str] = []
    names = [v["name"] for v in data["variables"]]
    missing = [n for n in names if n not in x]
    if missing and require_all:
        failures.append(f"missing values for {len(missing)} variables, e.g. {missing[:5]}")
    for v in data["variables"]:
        val = x.get(v["name"])
        if val is None:
            continue
        if v.get("lb") is not None and val < q(v["lb"]):
            failures.append("lb " + v["name"])
        if v.get("ub") is not None and val > q(v["ub"]):
            failures.append("ub " + v["name"])
        if v.get("type") == "binary" and val not in (0, 1):
            failures.append("binary " + v["name"])
        if v.get("type") == "integer" and val.denominator != 1:
            failures.append("integer " + v["name"])
    rows = 0
    for c in data["constraints"]:
        if any(j not in x for j in c["expression"]):
            failures.append("row has unknown variable " + c["name"])
            continue
        s = sum((q(a) * x[j] for j, a in c["expression"].items()), Fraction(0))
        rows += 1
        if c.get("lb") is not None and s < q(c["lb"]):
            failures.append("row lb " + c["name"])
        if c.get("ub") is not None and s > q(c["ub"]):
            failures.append("row ub " + c["name"])
    triggered = 0
    for ind in data.get("indicators", []):
        z = x[ind["binary_variable"]]
        if z != ind["active_value"]:
            continue
        triggered += 1
        s = sum((q(a) * x[j] for j, a in ind["expression"].items()), Fraction(0))
        rhs = q(ind["rhs"])
        ok = {"<=": s <= rhs, ">=": s >= rhs, "==": s == rhs, "=": s == rhs}[ind["sense"]]
        if not ok:
            failures.append("indicator " + ind["name"])
    return {"valid": not failures, "failures": failures[:50], "n_failures": len(failures),
            "variables_checked": len(names) - len(missing), "rows_checked": rows,
            "indicators_checked": len(data.get("indicators", [])), "indicators_triggered": triggered}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tfa", type=Path, required=True)
    ap.add_argument("--fba", type=Path, required=True)
    ap.add_argument("--worker", type=Path, required=True)
    ap.add_argument("--epsilon", default="1e-6")
    ap.add_argument("--ceiling", type=int, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()

    tfa = json.load(gzip.open(a.tfa))
    fba = json.load(gzip.open(a.fba))
    worker = json.load(gzip.open(a.worker))
    x = {k: Fraction(v) for k, v in worker["point"].items()}
    counted = list(tfa["counted"])
    eps_decimal = Fraction(a.epsilon)            # 1/10**6
    eps_binary = Fraction(float(a.epsilon))      # the double the archive stores

    out: dict = {"inputs": {"tfa_bundle": str(a.tfa), "tfa_bundle_sha256": sha256(a.tfa),
                            "fba_bundle": str(a.fba), "fba_bundle_sha256": sha256(a.fba),
                            "worker": str(a.worker), "worker_sha256": sha256(a.worker),
                            "worker_query_sha256": worker.get("query_sha256"),
                            "worker_engine": worker.get("engine"), "worker_version": worker.get("version"),
                            "worker_status": worker.get("status"), "worker_native_sec": worker.get("native_sec")},
                 "arithmetic": "exact rationals (fractions.Fraction); float coefficients read as exact binary rationals",
                 "independent_of": "census_rational_smt.audit_point / census_mixed_exact (not imported)"}

    # 1. full original TFA constraints
    for key in ("original_data", "data"):
        out[f"tfa_{key}"] = evaluate_family(tfa[key], x)
        out[f"tfa_{key}"]["family_sha256_field"] = tfa[key].get("sha256")

    # 2. counted support and activity semantics
    support = sorted(j for j in counted if x[j] != 0)
    below_dec = [j for j in support if abs(x[j]) < eps_decimal]
    below_bin = [j for j in support if abs(x[j]) < eps_binary]
    out["support"] = {"counted_universe_size": len(counted), "counting_mode": tfa["case"].get("counting_mode"),
                      "support": support, "size": len(support), "ceiling": a.ceiling,
                      "within_ceiling": len(support) <= a.ceiling,
                      "active_below_eps_decimal": below_dec, "active_below_eps_binary": below_bin,
                      "min_abs_active_flux": str(min(abs(x[j]) for j in support)) if support else None,
                      "min_abs_active_flux_float": float(min(abs(x[j]) for j in support)) if support else None,
                      "uncounted_nonzero": sorted(j for j in tfa["annotations"] if j not in counted and x.get(j, 0) != 0)}

    # 3. thermodynamic sign consistency and margin
    ann = tfa["annotations"]
    names = {v["name"]: v for v in tfa["original_data"]["variables"]}
    sign_bad, dg_zero_active, absdg = [], [], []
    for j in support:
        if not ann[j]["has_dg"] or ("DG_" + j) not in x:
            continue
        dg, v = x["DG_" + j], x[j]
        if (v > 0 and dg > 0) or (v < 0 and dg < 0):
            sign_bad.append(j)
        if dg == 0:
            dg_zero_active.append(j)
        absdg.append((abs(dg), j))
    fixed_dgstd = {n[6:]: names[n]["lb"] for n in names if n.startswith("DGSTD_") and names[n]["lb"] == names[n]["ub"]}
    fixed_dg = {n[3:]: names[n]["lb"] for n in names if n.startswith("DG_") and names[n]["lb"] == names[n]["ub"]}
    out["thermodynamics"] = {
        "active_with_estimate": len(absdg), "active_without_estimate": sorted(j for j in support if not ann[j]["has_dg"]),
        "sign_inconsistent": sign_bad, "active_with_DG_exactly_zero": dg_zero_active,
        "min_abs_DG_active_kJ_per_mol": float(min(absdg)[0]) if absdg else None,
        "min_abs_DG_reaction": min(absdg)[1] if absdg else None,
        "passes_delta_1e-3": bool(absdg) and min(absdg)[0] >= Fraction(1, 1000),
        "passes_delta_1": bool(absdg) and min(absdg)[0] >= 1,
        "fixed_DGSTD_in_family": fixed_dgstd, "fixed_DG_in_family": fixed_dg,
        "margin_in_family_rows": "TD_FEAS_F: FU=1 => DG <= 0; TD_FEAS_B: BU=1 => DG >= 0 (delta = 0, non-strict)"}

    # 4. FBA nesting: flux part only (variables of the FBA family that exist in the TFA point)
    fba_vars = [v["name"] for v in fba["original_data"]["variables"]]
    shared = {n: x[n] for n in fba_vars if n in x}
    out["fba_nesting"] = evaluate_family(fba["original_data"], shared, require_all=False)
    out["fba_nesting"]["fba_variables"] = len(fba_vars)
    out["fba_nesting"]["fba_variables_matched_in_tfa_point"] = len(shared)
    out["fba_nesting"]["counted_identical"] = fba["counted"] == tfa["counted"]

    ok = (out["tfa_original_data"]["valid"] and not below_bin and
          out["support"]["within_ceiling"] and not sign_bad and out["fba_nesting"]["valid"] and
          len(shared) == len(fba_vars))
    out["verdict"] = {"valid_exact": ok, "counted_support_size": len(support),
                      "margin": "TFA (delta = 0)" + ("" if out["thermodynamics"]["passes_delta_1e-3"] else
                                                     "; NOT valid under delta > 0")}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps(out["verdict"]), "| tfa original:", out["tfa_original_data"]["valid"],
          out["tfa_original_data"]["n_failures"], "| fba nesting:", out["fba_nesting"]["valid"],
          len(shared), "/", len(fba_vars), "| min|v|:", out["support"]["min_abs_active_flux_float"],
          "| min|DG|:", out["thermodynamics"]["min_abs_DG_active_kJ_per_mol"], out["thermodynamics"]["min_abs_DG_reaction"],
          "| DG==0 active:", dg_zero_active)


if __name__ == "__main__":
    main()
