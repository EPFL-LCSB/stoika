"""Structural check that the frozen TFA family = frozen FBA family + added rows.

Compares the two archived bundles of the E. coli core comparison
(validation_campaign/frozen/core_{fba,tfa}.json.gz) and writes a JSON
report: counted universe, net-flux bounds, mass-balance rows, the thermodynamic
additions, fixed Gibbs terms (zero-energy transports and float debris), and the
source-file hashes recorded at build time versus the files on disk now.

Usage: python scripts/census/fba_tfa_benchmark/check_family_nesting.py --fba F --tfa T \
           --base-tfa B --repo R --out OUT
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path


def load(p: Path) -> dict:
    return json.load(gzip.open(p))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fba", type=Path, required=True)
    ap.add_argument("--tfa", type=Path, required=True)
    ap.add_argument("--base-tfa", type=Path, required=True, help="core_glucose_all_tfa bundle of the union_thermo records (results/census/union_thermo/)")
    ap.add_argument("--base-fba", type=Path, required=True)
    ap.add_argument("--repo", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    fba, tfa = load(a.fba), load(a.tfa)
    fo, to = fba["original_data"], tfa["original_data"]
    fv = {v["name"]: v for v in fo["variables"]}
    tv = {v["name"]: v for v in to["variables"]}
    fc = {c["name"]: c for c in fo["constraints"]}
    tc = {c["name"]: c for c in to["constraints"]}
    rep: dict = {"fba_family_sha256_field": fo.get("sha256"), "tfa_family_sha256_field": to.get("sha256"),
                 "fba_sizes": [len(fo["variables"]), len(fo["constraints"]), len(fo.get("indicators", []))],
                 "tfa_sizes": [len(to["variables"]), len(to["constraints"]), len(to.get("indicators", []))],
                 "counted_identical": fba["counted"] == tfa["counted"], "n_counted": len(tfa["counted"]),
                 "pool_identical": fba["pool"] == tfa["pool"],
                 "fba_counting_mode": fba["case"].get("counting_mode"), "tfa_counting_mode": tfa["case"].get("counting_mode"),
                 "requirement_fba": fba["case"].get("requirement"), "requirement_tfa": tfa["case"].get("requirement"),
                 "fba_case_id": fba["case"].get("case_id"), "tfa_case_id": tfa["case"].get("case_id")}
    # net-flux bounds identical?
    bound_diff = []
    for n, v in fv.items():
        w = tv.get(n)
        if w is None:
            bound_diff.append((n, "absent in TFA"))
        elif (v["lb"], v["ub"], v["type"]) != (w["lb"], w["ub"], w["type"]):
            bound_diff.append((n, [v["lb"], v["ub"]], [w["lb"], w["ub"]]))
    rep["fba_variables_bound_differences_in_tfa"] = bound_diff
    rep["fba_variable_kinds"] = sorted({v["type"] for v in fv.values()})
    # FBA rows present verbatim in TFA?
    row_diff = [n for n, c in fc.items() if tc.get(n) != c]
    rep["fba_rows_not_verbatim_in_tfa"] = row_diff[:30]
    rep["n_fba_rows_not_verbatim_in_tfa"] = len(row_diff)
    rep["fba_row_prefixes"] = sorted({n.split("_")[0] for n in fc})
    rep["fba_indicators"] = len(fo.get("indicators", []))
    # reaction bounds (net flux) as a table
    rxn = sorted(tfa["case"]["reactions"].keys())
    rep["reaction_net_bounds"] = {j: [tv[j]["lb"], tv[j]["ub"]] for j in rxn if j in tv}
    rep["exchange_bounds_nonzero"] = {j: b for j, b in rep["reaction_net_bounds"].items()
                                      if j.startswith("EX_") and (b[0] != 0 or b[1] != 0)}
    # thermodynamic additions
    lc = {n: (v["lb"], v["ub"]) for n, v in tv.items() if n.startswith("LC_")}
    rep["log_conc_bounds_distinct"] = sorted({tuple(b) for b in lc.values()})
    rep["log_conc_fixed"] = {n: b[0] for n, b in lc.items() if b[0] == b[1]}
    z = [v for n, v in tv.items() if n.startswith("Z_CC_")]
    rep["uncertainty"] = {"n_Z_CC": len(z), "Z_bounds": sorted({(v["lb"], v["ub"]) for v in z})}
    gib = [c for n, c in tc.items() if n.startswith("GIBBS_")]
    rts = sorted({abs(a) for c in gib for k, a in c["expression"].items() if k.startswith("LC_")})
    rep["RT_like_coefficients_sample"] = rts[:3]
    fixed_dgstd = {n[6:]: tv[n]["lb"] for n in tv if n.startswith("DGSTD_") and tv[n]["lb"] == tv[n]["ub"]}
    rep["fixed_DGSTD"] = fixed_dgstd
    rep["fixed_DGSTD_exact"] = {k: str(Fraction(v)) for k, v in fixed_dgstd.items()}
    rep["fixed_DG"] = {n[3:]: [tv[n]["lb"], str(Fraction(tv[n]["lb"]))] for n in tv
                       if n.startswith("DG_") and tv[n]["lb"] == tv[n]["ub"]}
    rep["reactions_without_dG"] = sorted(j for j, an in tfa["annotations"].items() if not an["has_dg"] and not an["boundary"])
    td = [i for i in to.get("indicators", []) if i["name"].startswith("TD_FEAS")]
    rep["td_feas_rhs_values"] = sorted({i["rhs"] for i in td})
    rep["td_feas_count"] = len(td)
    # base bundles and recorded source hashes
    for tag, p in (("base_tfa", a.base_tfa), ("base_fba", a.base_fba)):
        b = load(p)
        info = b.get("info", {})
        recorded = info.get("source_sha256", {})
        now = {}
        for rel, h in recorded.items():
            q = a.repo / rel
            now[rel] = {"recorded": h, "on_disk": hashlib.sha256(q.read_bytes()).hexdigest() if q.exists() else None}
            now[rel]["match"] = now[rel]["recorded"] == now[rel]["on_disk"]
        rep[tag] = {"path": str(p), "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
                    "problem_sha256_field": (b.get("problem") or {}).get("sha256"),
                    "info": {k: v for k, v in info.items() if not isinstance(v, (dict, list))},
                    "source_files": now}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(rep, indent=1, sort_keys=True, default=str) + "\n")
    brief = {k: rep[k] for k in ("counted_identical", "pool_identical", "n_counted", "fba_sizes", "tfa_sizes",
                                 "n_fba_rows_not_verbatim_in_tfa", "fba_row_prefixes", "fba_indicators",
                                 "log_conc_bounds_distinct", "uncertainty", "fixed_DG", "reactions_without_dG",
                                 "td_feas_rhs_values", "requirement_fba", "requirement_tfa", "fba_case_id", "tfa_case_id")}
    brief["n_bound_diffs"] = len(bound_diff)
    brief["bound_diffs_sample"] = bound_diff[:5]
    brief["exchange_bounds_nonzero"] = rep["exchange_bounds_nonzero"]
    for tag in ("base_tfa", "base_fba"):
        brief[tag + "_sources"] = {k: v["match"] for k, v in rep[tag]["source_files"].items()}
        brief[tag + "_problem_sha"] = rep[tag]["problem_sha256_field"]
    print(json.dumps(brief, default=str))


if __name__ == "__main__":
    main()
