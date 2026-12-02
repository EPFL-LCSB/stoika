"""Final table of the targeted diagnostic (final_diagnostic_debris0) and the checks behind the final report.

Reads the frozen diagnostic (MANIFEST.json, DONE.json, ledger.jsonl, runs/*/outcome.json and run files),
the primary A runs at C = 36 and the W witness pools of both families. No solver call: the only
computation is exact evaluation of existing witnesses against existing saved queries and structural checks.

For every diagnostic support it verifies the support identity (sha256 of the '+'-joined sorted members),
the saved query (the spec saved by the run: its own digest, the recorded query sha256 and a rebuild with
``build_spec(debris0 TFA, 36, pattern=S)``), the outcome and evidence level:
* W: the witness revalidated exactly (``bench_validate.validate_point`` with pattern and FBA nesting) and
  evaluated exactly against the saved query (``exact_eval``);
* Q-negative: z3 and cvc5 UNSAT on the same query sha256, the CPC proof file present with the recorded size,
  Ethos 'correct' (from the run's calls.jsonl and Ethos log; Ethos is not re-run here);
* unresolved: process timeout, no point and no proof.
It then states the size-bound argument, the reaction-level exclusion test for FRD7 and SUCDi at C = 36 in
debris0 (three ingredients), the participants confirmed by the diagnostic, and the updated bounds.

Run from the repository root:  python scripts/census/benchmark/analysis/final_table.py [--data-root DIR] [--out-dir DIR]
Writes final/final_table.{csv,md} and final/final_checks.json.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import _paths  # noqa: E402  (--data-root, --out-dir: see _paths.py)

HERE = _paths.OUT / "final"          # products
EXP = _paths.EXP
_paths.use_records()
HERE.mkdir(parents=True, exist_ok=True)

import sens_family  # noqa: E402
from bench_family import assert_nesting, build_spec, load_core  # noqa: E402
from bench_validate import validate_point  # noqa: E402
from census_rational_smt import digest  # noqa: E402

import exact_eval as xe  # noqa: E402

FD = EXP / "final_diagnostic_debris0"
PR = EXP / "main" / "runs"
VR = EXP / "sensitivity_debris0" / "main" / "runs"
PRIMARY_TFA = ["C36_s0_B", "C37_s0_B", "C36_s0_C", "C37_s0_C", "C39_s0_C", "C36_s0_D", "C36_s1_D", "C37_s0_D",
               "C39_s0_D"]
DEBRIS0_TFA = ["C36_s0_B", "C36_s1_B", "C37_s0_B", "C36_s0_C", "C37_s0_C", "C39_s0_C", "C36_s0_D", "C36_s1_D",
               "C37_s0_D", "C39_s0_D"]
W_ROLES = {"B_filter", "enumerate_tfa", "census"}
FBA_UNION = {}  # filled from A (C = 36, 37) and E (C = 39)


def jl(p):
    p = Path(p)
    if not p.exists():
        return []
    with open(p) as fh:
        return [json.loads(x) for x in fh if x.strip()]


def sha_text(s):
    return hashlib.sha256(s.encode()).hexdigest()


def sha_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def w_supports(runs_dir, rids):
    out = []
    for rid in rids:
        for w in jl(runs_dir / rid / "witnesses.jsonl"):
            if w.get("role") in W_ROLES:
                out.append((int(rid[1:3]), frozenset(w["members"])))
    return out


def pool(ws, C):
    return {S for c, S in ws if c <= C and len(S) <= C}


def saved_spec(run):
    q = sorted((run / "queries").glob("*_spec.json.gz")) if (run / "queries").exists() else []
    if q:
        with gzip.open(q[0]) as fh:
            return json.load(fh), str(q[0].relative_to(EXP))
    r = sorted((run / "requests").glob("*_z3.json.gz"))
    with gzip.open(r[0]) as fh:
        return json.load(fh)["spec"], str(r[0].relative_to(EXP)) + " (field 'spec')"


def fba_enumeration(rid):
    ev = jl(PR / rid / "events.jsonl")
    sup = [frozenset(e["members"]) for e in ev if e["event"] == "support"]
    qual = [e for e in ev if e["event"] == "qualification" and e.get("role") == "exhaustion"]
    comp = [e for e in ev if e["event"] == "enumeration_complete"]
    fam = next(e for e in ev if e["event"] == "family_loaded") if any(e["event"] == "family_loaded" for e in ev) else {}
    union = next((e["union"] for e in ev if e["event"] == "union_complete"), None)
    return {"supports": sup, "exhaustion": qual[-1] if qual else None,
            "complete_evidence": comp[-1]["evidence"] if comp else None, "family_loaded": fam, "union": union}


def main():
    man = json.load(open(FD / "MANIFEST.json"))
    done = json.load(open(FD / "DONE.json"))
    ledger = jl(FD / "ledger.jsonl")
    fba, tfa_p, info_p = load_core(rebuild=False)
    _, tfa_v, info_v = sens_family.load_core_variant("debris0", rebuild=False)
    checks = {"_about": {"script": "final/final_table.py", "no_solver_call": True,
                         "manifest_sha256": sha_file(FD / "MANIFEST.json"),
                         "manifest_sha256_recorded_in_DONE": done["manifest_sha256"]}}
    # ------------------------------------------------------------------ nesting (structural)
    nest_v = assert_nesting(fba, tfa_v)
    nest_p = assert_nesting(fba, tfa_p)
    checks["nesting"] = {
        "debris0": nest_v, "primary": nest_p,
        "declared_debris0_fingerprints_match": info_v["variant"].get("declared_fingerprints_match"),
        "debris0_tfa_family_sha256": tfa_v.family_sha256, "fba_family_sha256": fba.family_sha256,
        "meaning": "every FBA variable with identical bounds and type, every FBA row verbatim, no FBA indicators, "
                   "identical J and epsilon: every TFA point restricted to the FBA variables is an FBA point with "
                   "the same counted activity pattern"}
    # ------------------------------------------------------------------ FBA coverage at C = 36 (A, seeds 0 and 1)
    A0, A1 = fba_enumeration("C36_s0_A"), fba_enumeration("C36_s1_A")
    A37 = fba_enumeration("C37_s0_A")
    FBA_UNION[36] = set(A0["union"])
    FBA_UNION[37] = set(A37["union"])
    e39 = jl(PR / "C39_s0_E" / "events.jsonl")
    FBA_UNION[39] = set(next(e["union"] for e in e39 if e["event"] == "union_complete"))
    S36 = set(A0["supports"])
    sizes = {}
    for S in S36:
        sizes[len(S)] = sizes.get(len(S), 0) + 1
    containing = {r: sorted(sha_text("+".join(sorted(S))) for S in S36 if r in S)
                  for r in ("FRD7", "SUCDi", "AKGDH", "SUCOAS", "ME2", "SUCCt2_2", "SUCCt3")}
    checks["fba_C36"] = {
        "run": "main/runs/C36_s0_A", "n_supports": len(A0["supports"]), "n_distinct": len(S36),
        "identical_set_seed1": set(A1["supports"]) == S36,
        "exhaustion": {k: A0["exhaustion"].get(k) for k in ("label", "ethos", "n_cuts", "query_sha256", "proof_bytes")},
        "enumeration_complete_evidence": A0["complete_evidence"],
        "size_counts": dict(sorted(sizes.items())), "min_size": min(sizes),
        "fba_family_sha256_A": (A0["family_loaded"] or {}).get("fba_family_sha256") or
        (A0["family_loaded"] or {}).get("family_sha256"),
        "supports_containing": containing,
        "union_size": len(FBA_UNION[36])}
    # ------------------------------------------------------------------ witness pools (W)
    wp = w_supports(PR, PRIMARY_TFA)
    wv = w_supports(VR, DEBRIS0_TFA)
    # ------------------------------------------------------------------ diagnostic rows
    rows, diag = [], {}
    outcomes = {}
    for s in man["supports"]:
        rid = s["run_id"]
        run = FD / "runs" / rid
        oc = json.load(open(run / "outcome.json"))
        drow = next(r for r in done["rows"] if r["run_id"] == rid)
        members = sorted(s["members"])
        sid = "+".join(members)
        spec, spec_path = saved_spec(run)
        rebuilt = build_spec(tfa_v, 36, pattern=members)
        own = digest({k: v for k, v in spec.items() if k != "sha256"})
        d = {"run_id": rid, "support_id": sid, "support_sha256": sha_text(sid),
             "support_sha256_matches_manifest": sha_text(sid) == s["support_sha256"] == drow["support_sha256"],
             "size": len(members), "position_seed0": s["position_seed0"], "selected_for": s["selected_for"],
             "target_reactions": s["target_reactions"],
             "in_A_certified_set_C36": frozenset(members) in S36,
             "saved_query_file": spec_path, "saved_query_sha256": spec["sha256"],
             "saved_query_digest_ok": own == spec["sha256"],
             "rebuilt_query_sha256_equal": rebuilt["sha256"] == spec["sha256"] == oc["existential_query"]["query_sha256"],
             "saved_query_family_sha256": spec["query"].get("family_sha256"),
             "saved_query_exact_pattern_ok": spec["query"].get("exact_pattern") == members,
             "saved_query_ceiling": spec["query"].get("ceiling"),
             "outcome": oc["outcome"], "evidence_level": oc["evidence_level"], "driver_status": oc["driver_status"],
             "outcome_matches_DONE": oc["outcome"] == drow["outcome"],
             "elapsed_wall_sec_end_to_end": oc["elapsed_wall_sec_end_to_end"],
             "existential_query": oc["existential_query"], "cost_components": oc["cost_components"],
             "counts": oc["counts"], "defects": oc["defects"],
             "ledger_support_done": [e["outcome"] for e in ledger if e.get("event") == "support_done" and e.get("run_id") == rid]}
        if oc["outcome"] == "W":
            w = jl(run / "witnesses.jsonl")[0]
            val = validate_point(tfa_v, w["point"], ceiling=36, pattern=members, nesting_family=fba)
            exact = xe.evaluate(spec, w["point"])
            pt = {k: Fraction(v) for k, v in w["point"].items()}
            d["witness"] = {"record": str((run / "witnesses.jsonl").relative_to(EXP)) + "#0",
                            "members_equal_support": sorted(w["members"]) == members,
                            "validate_point_valid": val["valid"], "validate_failures": val["failures"],
                            "nesting_valid": val["nesting_valid"], "census_audit_valid": val["census_audit_valid"],
                            "active_in_decimal_band": val["active_in_decimal_band"],
                            "min_abs_active": val["min_abs_active"],
                            "exact_eval_saved_query": {"satisfies": exact["satisfies"], "n_assertions": exact["n_assertions"]},
                            "O2t": str(pt["O2t"]), "H2Ot": str(pt["H2Ot"]),
                            "H2Ot_direction": "export (net flux < 0)" if pt["H2Ot"] < 0 else
                            ("uptake" if pt["H2Ot"] > 0 else "inactive"),
                            "ACALDt_active": pt["ACALDt"] != 0,
                            "BIOMASS": str(pt["BIOMASS_Ecoli_core_w_GAM"])}
        if oc["outcome"] == "Q-negative":
            calls = jl(run / "calls.jsonl")
            ends = {c["call"]: c for c in calls if c["event"] == "call_end"}
            starts = [c for c in calls if c["event"] == "call_start"]
            proof = run / oc["proof"]["proof_file"]
            ethos_log = sorted((run / "artifacts").glob("*_ethos.log"))
            d["negative"] = {
                "z3": [ends[c["call"]]["status"] for c in starts if c["stage"] == "worker_z3"],
                "cvc5": [ends[c["call"]]["status"] for c in starts if c["stage"] == "worker_cvc5"],
                "ethos_call": [ends[c["call"]]["status"] for c in starts if c["stage"] == "external_cpc_check"],
                "query_sha256_all_calls": sorted({c["detail"]["query_sha256"] for c in starts}),
                "same_query_for_all_calls": {c["detail"]["query_sha256"] for c in starts} == {spec["sha256"]},
                "proof_file": str(proof.relative_to(EXP)), "proof_sha256": sha_file(proof),
                "proof_bytes": proof.stat().st_size, "proof_bytes_recorded": oc["proof"]["proof_bytes"],
                "ethos_log": ethos_log[0].read_text().strip() if ethos_log else None,
                "qualification_label": oc["proof"]["qualification_label"],
                "note": "Ethos is not re-run here; the verdict is the run's recorded check"}
        diag[rid] = d
        outcomes[frozenset(members)] = oc["outcome"]
        relevant = (", ".join(s["target_reactions"]) if s["target_reactions"] else "size-34 support (H7)")
        rows.append({
            "run_id": rid, "support_sha256": sha_text(sid), "size": len(members),
            "position_seed0": s["position_seed0"], "relevant_reactions": relevant,
            "aerobic_O2t_CYTBD_NADH16": all(r in members for r in ("O2t", "CYTBD", "NADH16")),
            "outcome": oc["outcome"],
            "evidence_level": {"W": "W (exact witness; pattern + FBA nesting)",
                               "Q-negative": "Q (z3 + cvc5 UNSAT, Ethos-checked CPC proof)",
                               "unresolved": "unresolved (process timeout at 1,800 s; no point, no proof)"}[oc["outcome"]],
            "elapsed_wall_sec_end_to_end": round(oc["elapsed_wall_sec_end_to_end"], 1),
            "existential_solve_wall_sec": round(oc["existential_query"]["process_wall_sec"], 1),
            "query_sha256": spec["sha256"], "support_id": sid})
    checks["diagnostic"] = diag
    # ------------------------------------------------------------------ reaction-level exclusion test (debris0, C = 36)
    qneg = {S for S, o in outcomes.items() if o == "Q-negative"}
    excl = {}
    for r in ("FRD7", "SUCDi", "AKGDH", "SUCOAS", "ME2", "SUCCt2_2", "SUCCt3"):
        cont = {S for S in S36 if r in S}
        i1 = A0["complete_evidence"] == "Q" and A0["exhaustion"]["label"] == "qualified_negative" \
            and A0["exhaustion"]["ethos"] == "correct"
        i2 = bool(cont) and cont <= qneg
        i3 = nest_v["nested"] and checks["nesting"]["declared_debris0_fingerprints_match"] is True \
            and all(diag[k]["saved_query_family_sha256"] == tfa_v.family_sha256 for k in diag)
        excl[r] = {"n_FBA_supports_C36_containing": len(cont),
                   "n_of_them_Q_excluded_debris0": len(cont & qneg),
                   "n_of_them_unresolved_in_diagnostic": sum(1 for S in cont if outcomes.get(S) == "unresolved"),
                   "n_of_them_never_tested": sum(1 for S in cont if S not in outcomes),
                   "ingredient_1_Q_complete_FBA_enumeration_C36": i1,
                   "ingredient_2_every_containing_support_Q_excluded": i2,
                   "ingredient_3_verified_nesting_debris0_in_FBA": i3,
                   "reaction_level_exclusion_debris0_C36": i1 and i2 and i3}
    checks["reaction_exclusion_debris0_C36"] = excl
    # ------------------------------------------------------------------ size bounds
    p399 = next(S for S, o in outcomes.items() if o == "W")
    wmin = {"primary": min(len(S) for _, S in wp), "debris0_runs": min(len(S) for _, S in wv)}
    checks["size_bounds"] = {
        "debris0": {"upper": len(p399), "upper_evidence": "W witness of P399 (size 34)",
                    "lower": checks["fba_C36"]["min_size"],
                    "lower_argument": "Q-complete FBA enumeration at C = 36 (every FBA support with |S| <= 36; none "
                                      "smaller than 34) + verified structural nesting of debris0 TFA in the FBA family "
                                      "(same J, epsilon, task and bounds): any debris0 TFA support with |S| <= 33 would "
                                      "be an FBA support with |S| <= 36 of size < 34, which does not exist",
                    "minimum_if_owner_accepts_argument": 34},
        "primary": {"upper": wmin["primary"], "upper_evidence": "smallest W support in the primary pool",
                    "lower": checks["fba_C36"]["min_size"], "lower_argument": "same FBA argument with the primary "
                    "family's verified nesting", "status": "minimum in [34, 35]; the two size-34 supports were never "
                    "classified in the primary family"},
        "smallest_W_size_debris0_campaign_runs": wmin["debris0_runs"]}
    # ------------------------------------------------------------------ confirmed participants and updated bounds
    upd = {}
    for C in (36, 37, 39):
        vpool, ppool = pool(wv, C), pool(wp, C)
        comb = vpool | ppool
        conf_before = set().union(*comb)
        conf_after = conf_before | (set(p399) if len(p399) <= C else set())
        excluded = {r for r, e in excl.items() if e["reaction_level_exclusion_debris0_C36"]} if C == 36 else set()
        n_fba_supports = {36: 508, 37: 3208}.get(C)
        upd[str(C)] = {
            "debris0_runs_pool_supports": len(vpool), "combined_pool_supports": len(comb),
            "P399_support_already_in_pool": p399 in comb,
            "support_count_lower_debris0_runs_plus_P399": len(vpool | {p399}),
            "support_count_lower_combined_plus_P399": len(comb | {p399}),
            "support_count_upper": None if n_fba_supports is None else n_fba_supports - len(qneg),
            "support_count_upper_note": None if n_fba_supports is None else
            f"{n_fba_supports} Q-certified FBA supports minus the {len(qneg)} Q-negative size-36 supports (a fixed-"
            "pattern query has the same real solutions at every ceiling >= |S|)",
            "fba_union": len(FBA_UNION[C]),
            "confirmed_before_diagnostic": len(conf_before), "confirmed_after_diagnostic": len(conf_after),
            "newly_confirmed_by_P399": sorted(conf_after - conf_before),
            "reaction_level_excluded": sorted(excluded),
            "valid_outer_set_size": len(FBA_UNION[C] - excluded),
            "unresolved": sorted(FBA_UNION[C] - conf_after - excluded),
            "union_complete": not (FBA_UNION[C] - conf_after - excluded)}
    checks["debris0_union_after_diagnostic"] = upd
    checks["primary_unchanged_by_diagnostic"] = {
        str(C): {"pool_supports": len(pool(wp, C)), "confirmed": len(set().union(*pool(wp, C))),
                 "fba_union": len(FBA_UNION[C]),
                 "unresolved": sorted(FBA_UNION[C] - set().union(*pool(wp, C))),
                 "support_count_upper": {36: 508, 37: 3208}.get(C)} for C in (36, 37, 39)}
    checks["P399_members_all_in_debris0_C36_pool"] = set(p399) <= set().union(*pool(wv, 36))
    checks["integrity"] = {
        "DONE_rows": len(done["rows"]), "batch_wall_sec": done["batch_wall_sec"], "batch_budget_s": done["batch_budget_s"],
        "RUNNING_json_present_with_DONE": (FD / "RUNNING.json").exists(),
        "ledger_events": [e["event"] for e in ledger if e["event"] in ("batch_started", "batch_finished")],
        "all_outcomes_match_DONE": all(v["outcome_matches_DONE"] for v in diag.values()),
        "all_support_sha256_ok": all(v["support_sha256_matches_manifest"] for v in diag.values()),
        "all_saved_queries_ok": all(v["saved_query_digest_ok"] and v["rebuilt_query_sha256_equal"]
                                    and v["saved_query_exact_pattern_ok"] for v in diag.values()),
        "all_in_A_certified_set": all(v["in_A_certified_set_C36"] for v in diag.values()),
        "defects": sum(len(v["defects"]) for v in diag.values())}
    # ------------------------------------------------------------------ write
    with open(HERE / "final_checks.json", "w") as fh:
        json.dump(checks, fh, indent=1, default=lambda o: sorted(o) if isinstance(o, (set, frozenset)) else str(o))
    cols = ["row_type", "run_id", "support_sha256", "size", "position_seed0", "relevant_reactions",
            "aerobic_O2t_CYTBD_NADH16", "outcome", "evidence_level", "elapsed_wall_sec_end_to_end",
            "existential_solve_wall_sec", "query_sha256", "support_id"]
    sb = checks["size_bounds"]
    summary = [
        {"row_type": "size_bound", "run_id": "debris0", "relevant_reactions": "minimum TFA (δ = 0) support size",
         "outcome": f"[{sb['debris0']['lower']}, {sb['debris0']['upper']}]",
         "evidence_level": "upper: W (P399); lower: Q-complete FBA enumeration at C = 36 + verified nesting"},
        {"row_type": "size_bound", "run_id": "primary", "relevant_reactions": "minimum TFA (δ = 0) support size",
         "outcome": f"[{sb['primary']['lower']}, {sb['primary']['upper']}]",
         "evidence_level": "upper: W (size-35 supports); lower: Q-complete FBA enumeration at C = 36 + verified nesting"}]
    for r, e in excl.items():
        if e["reaction_level_exclusion_debris0_C36"]:
            summary.append({"row_type": "reaction_exclusion", "run_id": "debris0 C = 36", "relevant_reactions": r,
                            "outcome": "excluded at C = 36 in debris0 only",
                            "evidence_level": "Q-complete FBA enumeration + every containing FBA support Q-negative "
                                              "+ verified nesting"})
    for C, u in upd.items():
        summary.append({"row_type": "participants", "run_id": f"debris0 C = {C}",
                        "relevant_reactions": "newly confirmed by P399: " + (", ".join(u["newly_confirmed_by_P399"]) or "none"),
                        "outcome": f"confirmed {u['confirmed_after_diagnostic']} / outer {u['valid_outer_set_size']}; "
                                   f"unresolved: {', '.join(u['unresolved'])}",
                        "evidence_level": "W inner set; outer set = certified FBA union minus reaction-level exclusions"})
    with open(HERE / "final_table.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=cols)
        wr.writeheader()
        wr.writerows([{"row_type": "support", **r} for r in rows] + summary)
    md = ["# Final diagnostic table (debris0 family, C = 36, existential fixed-support TFA (δ = 0) query)", "",
          "Source: `../final_diagnostic_debris0/` (MANIFEST.json, DONE.json, ledger.jsonl, runs/*/outcome.json). "
          "Checks: `final_checks.json` (from `final_table.py`; no solver call). Support sha256 = sha256 of the "
          "UTF-8 '+'-joined sorted counted reactions; the full identity is in `final_table.csv` (`support_id`).", "",
          "| Run | Support sha256 | Size | Relevant reactions | Outcome | Evidence level | End-to-end wall (s) |",
          "|---|---|---|---|---|---|---|"]
    for r in rows:
        md.append(f"| {r['run_id']} | `{r['support_sha256'][:16]}…` | {r['size']} | {r['relevant_reactions']} | "
                  f"{r['outcome']} | {r['evidence_level']} | {r['elapsed_wall_sec_end_to_end']:,} |")
    sb = checks["size_bounds"]
    md += ["", "## Size bounds (minimum TFA (δ = 0) support size)", "",
           "| Family | Lower | Upper | Upper from | Lower from |", "|---|---|---|---|---|",
           f"| debris0 (sensitivity) | {sb['debris0']['lower']} | {sb['debris0']['upper']} | P399 W witness | "
           "Q-complete FBA enumeration at C = 36 (min size 34) + verified nesting |",
           f"| primary | {sb['primary']['lower']} | {sb['primary']['upper']} | W supports of size 35 | same FBA "
           "argument + verified nesting |", "",
           "## Reaction-level exclusion test at C = 36 in debris0", "",
           "| Reaction | FBA supports containing it (C = 36) | Q-excluded | Unresolved | Never tested | "
           "Q-complete FBA | All Q-excluded | Nesting | Exclusion |", "|---|---|---|---|---|---|---|---|---|"]
    for r, e in excl.items():
        md.append(f"| {r} | {e['n_FBA_supports_C36_containing']} | {e['n_of_them_Q_excluded_debris0']} | "
                  f"{e['n_of_them_unresolved_in_diagnostic']} | {e['n_of_them_never_tested']} | "
                  f"{'yes' if e['ingredient_1_Q_complete_FBA_enumeration_C36'] else 'no'} | "
                  f"{'yes' if e['ingredient_2_every_containing_support_Q_excluded'] else 'no'} | "
                  f"{'yes' if e['ingredient_3_verified_nesting_debris0_in_FBA'] else 'no'} | "
                  f"{'**excluded (debris0, C = 36 only)**' if e['reaction_level_exclusion_debris0_C36'] else 'not excluded'} |")
    md += ["", "## debris0 reaction union after the diagnostic", "",
           "| C | FBA union (Q) | Confirmed (W) | Newly confirmed by P399 | Excluded (reaction level) | Valid outer set | "
           "Unresolved | TFA support count bounds |", "|---|---|---|---|---|---|---|---|"]
    for C, u in upd.items():
        ub = "no upper bound" if u["support_count_upper"] is None else f"≤ {u['support_count_upper']:,}"
        md.append(f"| {C} | {u['fba_union']} | {u['confirmed_after_diagnostic']} | "
                  f"{', '.join(u['newly_confirmed_by_P399']) or 'none'} | {', '.join(u['reaction_level_excluded']) or 'none'} | "
                  f"{u['valid_outer_set_size']} | {len(u['unresolved'])}: {', '.join(u['unresolved'])} | "
                  f"≥ {u['support_count_lower_debris0_runs_plus_P399']} (debris0 runs + P399) or "
                  f"≥ {u['support_count_lower_combined_plus_P399']} (with transferred primary W); {ub} |")
    (HERE / "final_table.md").write_text("\n".join(md) + "\n")
    print(json.dumps(checks["integrity"]), json.dumps({r: e["reaction_level_exclusion_debris0_C36"] for r, e in excl.items()}))
    print(json.dumps(upd, default=sorted)[:3000])


if __name__ == "__main__":
    main()
