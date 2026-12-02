"""Checks behind the round-1 review corrections of the report (representation caveat and backlog).

Reads campaign outputs only (main/runs/*, analysis/*.json, analysis/*.csv) and the frozen TFA family;
writes analysis/review_round1_checks.json under --out-dir. Nothing under main/ or pilot/ is modified.

1. Inventory of every exactly validated TFA (delta = 0) witness record from B, C and D: records,
   distinct supports, O2t membership and H2Ot direction.
2. Water direction in B's own FBA witnesses of its single-engine z3-UNSAT supports, and in A's complete
   FBA support sets (recomputed from events and witnesses, independently of biochemistry.json).
3. Debris dependence. A copy of the frozen TFA family with the two float-debris constants replaced by
   exact 0 (DGSTD_ACALDt = -9/2^48 and DGSTD_H2Ot = DG_H2Ot = -2^-49, in their bounds and CC_DGSTD rows).
   Every TFA W witness is shifted accordingly (DGSTD -> 0, DG -> DG - debris, which keeps the GIBBS rows)
   and re-validated exactly with tolerance 0. A witness that stays valid shows that its support does not
   need the debris. Inactive debris reactions may have their direction binaries reset (NU = 1), which is a
   free choice for a zero flux; that repair is recorded separately.
4. B tallies, final.json discrepancy, qualification timing, filter order, construction split.
5. C = 39 A/B time split, A/E CPU without the construction child, B's own outer sets, decimal band,
   external load window in C37_s0_B, and the single stuck z3 query per C/D run (for Fig. c).

Run from the repository root:  python scripts/census/benchmark/analysis/review_round1_checks.py [--data-root DIR] [--out-dir DIR]
"""
from __future__ import annotations

import copy
import csv
import json
from fractions import Fraction
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _paths  # noqa: E402  (--data-root, --out-dir: see _paths.py)

HERE = _paths.EXP / "analysis"      # recorded analysis tables (inputs)
OUT = _paths.OUT / "analysis"       # products
RUNS = _paths.EXP / "main" / "runs"
_paths.use_records()

import bench_common  # noqa: E402,F401  (sets the CENSUS import path)
from bench_family import load_core  # noqa: E402
from validate_witness import evaluate_family  # noqa: E402

EPS_DECIMAL = Fraction(1, 10**6)
TFA_SOURCES = [("C36_s0_B", "B_filter"), ("C37_s0_B", "B_filter"), ("C36_s0_C", "enumerate_tfa"),
               ("C37_s0_C", "enumerate_tfa"), ("C39_s0_C", "enumerate_tfa"), ("C36_s0_D", "census"),
               ("C36_s1_D", "census"), ("C37_s0_D", "census"), ("C39_s0_D", "census")]
DEBRIS = ("ACALDt", "H2Ot")


def jl(path):
    with open(path) as fh:
        return [json.loads(x) for x in fh if x.strip()]


def wit(rid, prefix):
    return [w for w in jl(RUNS / rid / "witnesses.jsonl") if w.get("role", "").startswith(prefix)]


def ceiling(rid):
    return int(rid[1:3])


def cleaned_family(data):
    """Return (data with the debris constants set to exact 0, list of edits, debris values)."""
    d = copy.deepcopy(data)
    edits, debris = [], {}
    for v in d["variables"]:
        for r in DEBRIS:
            if v["name"] in (f"DGSTD_{r}", f"DG_{r}") and v["lb"] == v["ub"] and v["lb"] != 0 and abs(v["lb"]) < 1e-12:
                debris[v["name"]] = Fraction(v["lb"])
                edits.append({"variable": v["name"], "old_lb_ub": v["lb"], "new_lb_ub": 0.0})
                v["lb"] = v["ub"] = 0.0
    for c in d["constraints"]:
        for r in DEBRIS:
            if c["name"] == f"CC_DGSTD_{r}" and c["lb"] == c["ub"] and c["lb"] != 0:
                edits.append({"row": c["name"], "old_lb_ub": c["lb"], "new_lb_ub": 0.0})
                c["lb"] = c["ub"] = 0.0
    return d, edits, debris


def shifted(point, debris_std):
    x = {k: Fraction(v) for k, v in point.items()}
    for r in DEBRIS:
        s = debris_std[r]
        x[f"DGSTD_{r}"] = x[f"DGSTD_{r}"] - s
        x[f"DG_{r}"] = x[f"DG_{r}"] - s
    return x


def repair_inactive(x):
    y = dict(x)
    for r in DEBRIS:
        if y[r] == 0 and y.get(f"F_{r}", 0) == 0 and y.get(f"R_{r}", 0) == 0:
            y[f"NU_{r}"], y[f"FU_{r}"], y[f"BU_{r}"] = Fraction(1), Fraction(0), Fraction(0)
    return y


def main():
    out = {"script": "analysis/review_round1_checks.py"}
    _fba, tfa, _ = load_core(rebuild=False)
    eps = Fraction(tfa.epsilon)
    counted = list(tfa.counted)
    clean, edits, debris_vals = cleaned_family(tfa.data)
    debris_std = {r: debris_vals[f"DGSTD_{r}"] for r in DEBRIS}
    out["cleaned_family"] = {"edits": edits, "debris_DGSTD": {r: str(v) for r, v in debris_std.items()},
                             "note": "sensitivity copy used only for this check; the frozen family is unchanged"}

    # 1 + 3: TFA W witness inventory and debris dependence -----------------------------------------
    inv, recs, distinct = {}, [], {}
    for rid, prefix in TFA_SOURCES:
        ws = wit(rid, prefix)
        inv[rid] = len(ws)
        for w in ws:
            m = frozenset(w["members"])
            x = {k: Fraction(v) for k, v in w["point"].items()}
            orig = evaluate_family(tfa.data, x)
            xs = shifted(w["point"], debris_std)
            strict = evaluate_family(clean, xs)
            rep = strict if strict["valid"] else evaluate_family(clean, repair_inactive(xs))
            act = [j for j in counted if x.get(j, 0) != 0]
            band = [j for j in act if eps <= abs(x[j]) < EPS_DECIMAL]
            rec = {"run_id": rid, "C": ceiling(rid), "size": len(m), "support": "+".join(sorted(m)),
                   "O2t": "O2t" in m, "H2Ot": "uptake" if x["H2Ot"] > 0 else "export" if x["H2Ot"] < 0 else "inactive",
                   "ACALDt_active": x["ACALDt"] != 0, "DG_ACALDt": float(x["DG_ACALDt"]),
                   "valid_frozen_family": orig["valid"], "valid_cleaned_strict": strict["valid"],
                   "valid_cleaned_after_inactive_repair": rep["valid"],
                   "cleaned_failures": [] if rep["valid"] else rep["failures"][:5],
                   "active_in_decimal_band": band, "n_active_exactly_at_eps": sum(1 for j in act if abs(x[j]) == eps)}
            recs.append(rec)
            distinct.setdefault(rec["support"], rec)
    n = len(recs)
    out["tfa_W_witness_inventory"] = {
        "records_per_run": inv, "n_records": n, "n_distinct_supports": len(distinct),
        "records_with_O2t": sum(r["O2t"] for r in recs), "records_H2Ot_export": sum(r["H2Ot"] == "export" for r in recs),
        "records_H2Ot_uptake": sum(r["H2Ot"] == "uptake" for r in recs),
        "records_valid_in_frozen_family": sum(r["valid_frozen_family"] for r in recs),
        "records_valid_in_cleaned_family_strict": sum(r["valid_cleaned_strict"] for r in recs),
        "records_valid_in_cleaned_family_after_inactive_repair": sum(r["valid_cleaned_after_inactive_repair"] for r in recs),
        "records_with_ACALDt_active": sum(r["ACALDt_active"] for r in recs),
        "min_abs_DG_ACALDt_when_active": min((abs(r["DG_ACALDt"]) for r in recs if r["ACALDt_active"]), default=None)}
    sub = [r for r in recs if r["size"] < r["C"]]
    out["sub_ceiling_supports"] = [{k: r[k] for k in ("run_id", "C", "size", "O2t", "H2Ot", "ACALDt_active", "DG_ACALDt",
                                                       "valid_cleaned_strict", "valid_cleaned_after_inactive_repair",
                                                       "support")} for r in sub]
    out["sub_ceiling_summary"] = {
        "size35_at_C36": sum(1 for r in sub if r["C"] == 36 and r["size"] == 35),
        "size36_at_C37_records": sum(1 for r in sub if r["C"] == 37 and r["size"] == 36),
        "size36_at_C37_distinct": len({r["support"] for r in sub if r["C"] == 37 and r["size"] == 36}),
        "all_valid_in_cleaned_family": all(r["valid_cleaned_after_inactive_repair"] for r in sub),
        "any_uses_H2Ot_export": any(r["H2Ot"] == "export" for r in sub),
        "n_with_ACALDt_active": sum(r["ACALDt_active"] for r in sub)}
    out["decimal_band_B"] = {rid: {"n_W": sum(1 for r in recs if r["run_id"] == rid),
                                   "n_with_band": sum(1 for r in recs if r["run_id"] == rid and r["active_in_decimal_band"]),
                                   "n_with_flux_exactly_eps": sum(1 for r in recs if r["run_id"] == rid and r["n_active_exactly_at_eps"])}
                             for rid in ("C36_s0_B", "C37_s0_B")}
    out["decimal_band_B"]["band_width"] = float(EPS_DECIMAL - eps)

    # 2: water direction in FBA witnesses -----------------------------------------------------------
    water = {}
    for C in (36, 37):
        rid = f"C{C}_s0_B"
        ev = jl(RUNS / rid / "events.jsonl")
        unsat = {e["support_id"] for e in ev if e["event"] == "filter" and e.get("result") == "z3_unsat_single_engine"}
        fw = {"+".join(sorted(w["members"])): w for w in wit(rid, "B_enumerate_fba")}
        h = [Fraction(fw[s]["point"]["H2Ot"]) for s in unsat]
        water[f"B_C{C}_z3_unsat"] = {"n": len(unsat), "fba_witness_exports_water": sum(1 for v in h if v < 0),
                                     "with_O2t": sum(1 for s in unsat if "O2t" in s.split("+"))}
        aw = wit(f"C{C}_s0_A", "enumerate_fba")
        aer = [w for w in aw if "O2t" in w["members"]]
        water[f"A_C{C}_fba"] = {"n": len(aw), "with_O2t": len(aer),
                                "with_O2t_and_water_export": sum(1 for w in aer if Fraction(w["point"]["H2Ot"]) < 0)}
    out["water_direction"] = water
    # reactions in the complete FBA union but in no TFA inner set: how their FBA supports use water
    ident = json.load(open(HERE / "identity_comparisons.json"))
    unconf = {}
    for C in (36, 37):
        aw = wit(f"C{C}_s0_A", "enumerate_fba")
        pooled = set(ident["tfa"][str(C)]["post_hoc_pooled"]["inner_union"])
        fba_u = set().union(*(set(w["members"]) for w in aw))
        per = {}
        for r in sorted(fba_u - pooled):
            ws = [w for w in aw if r in w["members"]]
            per[r] = {"n_fba_supports": len(ws),
                      "n_water_export_in_witness": sum(1 for w in ws if Fraction(w["point"]["H2Ot"]) < 0),
                      "n_with_O2t": sum(1 for w in ws if "O2t" in w["members"])}
        unconf[f"C{C}"] = {"n_reactions": len(per),
                           "all_supports_export_water": sorted(r for r, v in per.items()
                                                               if v["n_water_export_in_witness"] == v["n_fba_supports"]),
                           "per_reaction": per}
    out["unconfirmed_reactions_water"] = unconf

    # 4: B tallies, final.json, qualification timing, order, construction --------------------------
    rt = {r["run_id"]: r for r in json.load(open(HERE / "run_table.json"))["runs"]}
    btal = {}
    for C in (36, 37):
        rid = f"C{C}_s0_B"
        ev = jl(RUNS / rid / "events.jsonl")
        fin = json.load(open(RUNS / rid / "final.json"))
        filt = [e for e in ev if e["event"] == "filter"]
        res = {}
        for e in filt:
            res[e.get("result")] = res.get(e.get("result"), 0) + 1
        fq = [e for e in ev if e["event"] == "filter_query"]
        unknown_ext = [e for e in fq if e["status"] not in ("sat", "unsat")]
        qual = [e for e in ev if e["event"] == "filter_qualification"]
        enum_order = [e["support_id"] if "support_id" in e else "+".join(sorted(e["members"])) for e in ev
                      if e["event"] == "support"]
        filt_order = [e["support_id"] for e in filt]
        spec_sec = sum(e.get("spec_build_sec") or 0 for e in fq if e["path"] == "extension")
        fsum = fin.get("summary", {}).get("filter") or {}
        btal[rid] = {
            "filter_results": res, "n_classified": res.get("feasible", 0) + res.get("z3_unsat_single_engine", 0),
            "n_not_filtered": res.get("unresolved", 0),
            "extension_unknown": [{"t": e["t"], "native_sec": e["native_sec"], "status": e["status"]} for e in unknown_ext],
            "final_json_filter_summary": {k: v for k, v in fsum.items() if not isinstance(v, (list, dict))},
            "qualification_events": len(qual), "qualification_labels": sorted({q["label"] for q in qual}),
            "qualification_t_range": [min(q["t"] for q in qual), max(q["t"] for q in qual)] if qual else None,
            "filter_order_equals_enumeration_order": filt_order == enum_order[:len(filt_order)],
            "construction_wall_sec": rt[rid]["construction_wall_sec"], "spec_builds_ext_sec": spec_sec,
            "n_extension_queries": sum(1 for e in fq if e["path"] == "extension"),
            "wall_sec": rt[rid]["wall_sec_driver"]}
    out["B_tallies"] = btal
    # B's own outer set: union of its Q-complete FBA enumeration
    outer = {}
    for C in (36, 37):
        rid = f"C{C}_s0_B"
        ev = jl(RUNS / rid / "events.jsonl")
        u = set()
        for e in ev:
            if e["event"] == "support" and e.get("family") == "fba":
                u |= set(e["members"])
        inner = set()
        for r in recs:
            if r["run_id"] == rid:
                inner |= set(r["support"].split("+"))
        outer[rid] = {"own_outer_set_size": len(u), "inner_W": len(inner), "unresolved_vs_own_outer": len(u - inner),
                      "enumeration_evidence": rt[rid]["enum_evidence"], "run_table_unresolved_within_run": rt[rid]["unresolved_within_run"]}
    out["B_outer_sets"] = outer

    # 5: C = 39 time split, CPU without construction, load window, stuck queries --------------------
    sq = {r["run_id"]: r for r in csv.DictReader(open(HERE / "stuck_queries.csv"))}
    out["C39_AB_split"] = {rid: {k: rt[rid][k] for k in ("wall_sec_driver", "discovery_solving_wall_sec",
                                                          "witness_validation_wall_sec", "unattributed_harness_wall_sec",
                                                          "discovery_queries")}
                           | {"native_z3_sum_sec": float(sq[rid]["prior_q_sum_sec"]) if rid in sq and sq[rid]["prior_q_sum_sec"] else None}
                           for rid in ("C39_s0_A", "C39_s0_B")}
    cpu = {}
    for rid in ("C36_s0_E", "C36_s0_A", "C37_s0_E", "C37_s0_A"):
        r = rt[rid]
        cpu[rid] = {"wall": r["wall_sec_driver"], "cpu_incl_children": r["cpu_sec_incl_children"],
                    "construction_cpu": r["construction_cpu_sec"],
                    "cpu_excl_construction": r["cpu_sec_incl_children"] - r["construction_cpu_sec"]}
    for C in (36, 37):
        a, e = cpu[f"C{C}_s0_A"], cpu[f"C{C}_s0_E"]
        cpu[f"ratio_A_over_E_C{C}"] = {k: round(a[k] / e[k], 2) for k in ("wall", "cpu_incl_children", "cpu_excl_construction")}
    out["A_vs_E_cpu"] = cpu
    sm = json.load(open(RUNS / "C37_s0_B" / "samples.json"))
    cols = sm["columns"]
    it, il = cols.index("t_sec"), cols.index("load1")
    win = {}
    for thr in (2, 3):
        late = [row for row in sm["rows"] if row[il] > thr and row[it] > 200]
        win[f"load1_gt_{thr}"] = [late[0][it], late[-1][it]] if late else None
    peak = max(sm["rows"], key=lambda r: r[il])
    win["max_load1"], win["t_of_max"] = peak[il], peak[it]
    out["C37_s0_B_external_load"] = win
    stuck = {}
    for rid in ("C36_s0_C", "C37_s0_C", "C39_s0_C", "C36_s0_D", "C36_s1_D", "C37_s0_D", "C39_s0_D"):
        r = sq[rid]
        stuck[rid] = {"inflight_sec": float(r["inflight_sec"]), "inflight_start_t": float(r["inflight_start_t"]),
                      "lower_bound": r["inflight_sec_is_lower_bound"], "ended": "killed" if r["killed_by_group_deadline"] == "True" else "z3 unknown at the deadline"}
    out["stuck_query_per_run"] = stuck

    OUT.mkdir(parents=True, exist_ok=True)
    json.dump(out, open(OUT / "review_round1_checks.json", "w"), indent=1, default=str)
    s = {k: out[k] for k in ("unconfirmed_reactions_water", "tfa_W_witness_inventory", "sub_ceiling_summary", "decimal_band_B", "water_direction",
                             "B_outer_sets", "C39_AB_split", "A_vs_E_cpu", "C37_s0_B_external_load", "stuck_query_per_run")}
    print(json.dumps(s, indent=None, default=str))
    print(json.dumps({k: {kk: vv for kk, vv in v.items()} for k, v in btal.items()}, default=str))


if __name__ == "__main__":
    main()
