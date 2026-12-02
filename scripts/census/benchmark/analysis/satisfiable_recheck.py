"""Satisfiable recheck: every timed-out C/D query that REPORT.md or REPORT_debris0.md calls satisfiable.

For each in-flight question this script
1. rebuilds the standalone query with the campaign's own ``build_spec`` (base family + ceiling + the
   run's exact-pattern cuts so far for C, or + "some unseen counted reaction is active" for D) and
   requires its sha256 to equal the fingerprint recorded in ``inflight_queries*.json`` (the saved form
   of the query; the incremental session saved no query bytes);
2. takes the W witness records of the pool the report cites (primary: W supports with |S| <= C from
   primary runs at ceilings <= C; debris0: the same pool over debris0 runs, plus the primary records
   mapped by the declared transfer ``sens_family.transfer_witness``, with ``reset_inactive_directions``
   only when the shifted point needs it);
3. evaluates every record exactly against the complete query (``exact_eval``: every assertion, the
   counter, every cut or the unseen disjunction; tolerance 0; no solver call).

A query keeps the label "satisfiable" only if at least one record satisfies the exact query; otherwise
it becomes "unresolved". It also records the steps that the reports do NOT call satisfiable (B's
in-flight steps, the diagnostic's timed-out fixed-support queries) and why they stay unresolved.

Run from the repository root:
    python scripts/census/benchmark/analysis/satisfiable_recheck.py [--data-root DIR] [--out-dir DIR]
Writes final/satisfiable_recheck.json. Reads campaign outputs only.
"""
from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

import _paths  # noqa: E402  (--data-root, --out-dir: see _paths.py)

HERE = _paths.OUT / "final"          # products
EXP = _paths.EXP
_paths.use_records()
HERE.mkdir(parents=True, exist_ok=True)

import sens_family  # noqa: E402  (also puts scripts/census/benchmark/fba_tfa on the path)
from bench_family import build_spec, load_core  # noqa: E402

import exact_eval as xe  # noqa: E402

RUNS = {"primary": EXP / "main" / "runs", "debris0": EXP / "sensitivity_debris0" / "main" / "runs"}
INFLIGHT = {"primary": EXP / "analysis" / "inflight_queries.json",
            "debris0": EXP / "sensitivity_debris0" / "analysis" / "inflight_queries_debris0.json"}
STUCK = {"primary": EXP / "analysis" / "stuck_queries.json",
         "debris0": EXP / "sensitivity_debris0" / "analysis" / "stuck_queries_debris0.json"}
TARGETS = ["C36_s0_C", "C36_s0_D", "C36_s1_D", "C37_s0_C", "C37_s0_D", "C39_s0_C", "C39_s0_D"]
TFA_RUNS = {"primary": ["C36_s0_B", "C37_s0_B", "C36_s0_C", "C37_s0_C", "C39_s0_C",
                        "C36_s0_D", "C36_s1_D", "C37_s0_D", "C39_s0_D"],
            "debris0": ["C36_s0_B", "C36_s1_B", "C37_s0_B", "C36_s0_C", "C37_s0_C", "C39_s0_C",
                        "C36_s0_D", "C36_s1_D", "C37_s0_D", "C39_s0_D"]}
W_ROLES = {"B_filter", "enumerate_tfa", "census"}
CLAIMS = {
    "primary": {"report": "report/REPORT.md",
                "where": ["In brief, bullet 'C and D stopped on single queries' (\"one satisfiable discovery query\")",
                          "section 7 table, column 'Satisfiable post hoc?'",
                          "section 7, 'Every one of these hard queries was satisfiable'",
                          "provisional Results paragraph (\"one satisfiable z3 query\")"]},
    "debris0": {"report": "sensitivity_debris0/report/REPORT_debris0.md",
                "where": ["In brief, H6 sub-bullet ('one satisfiable query')",
                          "section 7 table, column 'Satisfiable post hoc?'",
                          "section 7, 'Every C and D in-flight question is satisfiable'",
                          "provisional Results paragraph ('a single satisfiable z3 query')"]},
}


def jl(path):
    if not Path(path).exists():
        return []
    with open(path) as fh:
        return [json.loads(x) for x in fh if x.strip()]


def ceiling_of(rid):
    return int(rid[1:3])


def sha_text(s):
    return hashlib.sha256(s.encode()).hexdigest()


def records(fam):
    out = []
    for rid in TFA_RUNS[fam]:
        for i, w in enumerate(jl(RUNS[fam] / rid / "witnesses.jsonl")):
            if w.get("role") in W_ROLES:
                out.append({"family": fam, "run_id": rid, "index": i, "role": w["role"],
                            "S": frozenset(w["members"]), "support_id": w["support_id"], "point": w["point"]})
    return out


def pool(recs, C):
    return [r for r in recs if ceiling_of(r["run_id"]) <= C and len(r["S"]) <= C]


def rebuild(fam, tfa, rid, inflight):
    ev = jl(RUNS[fam] / rid / "events.jsonl")
    C = ceiling_of(rid)
    rec = inflight[rid]
    if rid.endswith("_C"):
        cuts = [sorted(e["members"]) for e in ev if e["event"] == "support"]
        spec = build_spec(tfa, C, cuts=cuts)
        detail = {"question": "TFA point with |S| <= C outside every exact-pattern cut so far",
                  "n_cuts": len(cuts), "n_cuts_recorded": rec.get("n_blocked_supports"),
                  "blocked": {frozenset(c) for c in cuts}}
    else:
        known = set()
        for e in ev:
            if e["event"] == "union_expansion":
                known |= set(e["members"])
        unseen = sorted(set(tfa.possible) - known)
        unk = [e for e in ev if e["event"] == "discovery_query" and e.get("status") == "unknown"]
        spec = build_spec(tfa, C, unseen=unseen)
        detail = {"question": "TFA point with |S| <= C in which some unseen counted reaction is active",
                  "unseen": unseen, "unseen_size": len(unseen), "unseen_size_recorded": rec.get("unseen_size"),
                  "unseen_size_in_unknown_event": unk[-1].get("unseen_size") if unk else None,
                  "unseen_set": set(unseen)}
    detail["standalone_sha256_rebuilt"] = spec["sha256"]
    detail["standalone_sha256_recorded"] = rec["standalone_spec_sha256"]
    detail["sha256_match"] = spec["sha256"] == rec["standalone_spec_sha256"]
    detail["n_assertions"] = len(spec["assertions"])
    return spec, detail


def candidate_points(fam_query, r):
    """Points to evaluate for one record in a query of family ``fam_query``."""
    if fam_query == r["family"]:
        return [("as recorded", r["point"])]
    # primary record in a debris0 query: the declared transfer, then the declared NU reset if needed
    x = sens_family.transfer_witness("debris0", r["point"])
    y, reset = sens_family.reset_inactive_directions(x)
    pts = [("transferred", {k: str(v) for k, v in x.items()})]
    if reset:
        pts.append(("transferred + NU reset of " + ",".join(reset), {k: str(v) for k, v in y.items()}))
    return pts


def main():
    t0 = time.perf_counter()
    fba, tfa_p, _ = load_core(rebuild=False)
    _, tfa_v, vinfo = sens_family.load_core_variant("debris0", rebuild=False)
    fams = {"primary": tfa_p, "debris0": tfa_v}
    recs = {"primary": records("primary"), "debris0": records("debris0")}
    stuck = {}
    for fam in ("primary", "debris0"):
        raw = json.load(open(STUCK[fam]))
        stuck[fam] = {d["run_id"]: d for d in raw} if isinstance(raw, list) else raw
    out = {"_about": {
        "method": "exact evaluation (tolerance 0, Fraction) of existing W witness records against the rebuilt "
                  "standalone query, whose sha256 must equal the recorded fingerprint; no solver call",
        "label_rule": "'satisfiable' only if >= 1 witness record satisfies the exact saved query, including every "
                      "cut (C) or the unseen disjunction (D) and the ceiling counter; otherwise 'unresolved'",
        "in_session_note": "the in-flight incremental query held, in addition, inert guards of earlier D queries "
                           "(implications on unasserted guard literals) and learned clauses; neither changes its "
                           "models, so the standalone query has the same models (analysis/inflight_queries.json)",
        "primary_tfa_family_sha256": tfa_p.family_sha256, "debris0_tfa_family_sha256": tfa_v.family_sha256,
        "debris0_declared_fingerprints_match": vinfo["variant"].get("declared_fingerprints_match"),
        "n_W_records": {f: len(v) for f, v in recs.items()}}, "queries": {}}
    for fam in ("primary", "debris0"):
        inflight = json.load(open(INFLIGHT[fam]))
        tfa = fams[fam]
        for C in (36, 37, 39):
            rids = [r for r in TARGETS if ceiling_of(r) == C]
            specs = {rid: rebuild(fam, tfa, rid, inflight) for rid in rids}
            keys = {rid: xe.assertion_keys(specs[rid][0]) for rid in rids}
            cited = pool(recs[fam], C) + (pool(recs["primary"], C) if fam == "debris0" else [])
            res = {rid: {"records_satisfying": [], "records_failing": [], "supports_satisfying": set(),
                         "supports_cited": set()} for rid in rids}
            for r in cited:
                cache: dict = {}
                for rid in rids:
                    spec, det = specs[rid]
                    # the support-level citation rule the reports used
                    if rid.endswith("_C"):
                        cited_here = r["S"] not in det["blocked"]
                    else:
                        cited_here = bool(r["S"] & det["unseen_set"])
                    if not cited_here:
                        continue
                    res[rid]["supports_cited"].add(r["S"])
                    verdict, how = None, None
                    for how_, pt in candidate_points(fam, r):
                        verdict = xe.evaluate(spec, pt, cache=cache if how_ in ("as recorded", "transferred") else None,
                                              keys=keys[rid])
                        how = how_
                        if verdict["satisfies"]:
                            break
                    entry = {"record": f"{r['family']}/{r['run_id']}#{r['index']}", "support_sha256":
                             sha_text(r["support_id"]), "size": len(r["S"]), "point_used": how}
                    if verdict["satisfies"]:
                        res[rid]["records_satisfying"].append(entry)
                        res[rid]["supports_satisfying"].add(r["S"])
                    else:
                        entry.update(n_failed=verdict["n_failed"], failures=verdict["failures"])
                        res[rid]["records_failing"].append(entry)
            for rid in rids:
                spec, det = specs[rid]
                ph = stuck[fam][rid]["post_hoc_satisfiability"]
                claimed = next(v for k, v in ph.items() if k.startswith("n_W_supports"))
                n_sat = len(res[rid]["supports_satisfying"])
                ok = det["sha256_match"] and n_sat > 0
                d = {k: v for k, v in det.items() if k not in ("blocked", "unseen_set")}
                example = sorted(res[rid]["records_satisfying"], key=lambda e: (e["size"], e["record"]))[:1]
                d.update({
                    "family": fam, "run_id": rid, "ceiling": C,
                    "claimed_in": CLAIMS[fam]["report"], "claim_locations": CLAIMS[fam]["where"],
                    "claimed_n_W_supports": claimed,
                    "n_supports_cited_by_support_rule": len(res[rid]["supports_cited"]),
                    "n_records_evaluated": len(res[rid]["records_satisfying"]) + len(res[rid]["records_failing"]),
                    "n_records_satisfying_exactly": len(res[rid]["records_satisfying"]),
                    "n_records_failing_exactly": len(res[rid]["records_failing"]),
                    "n_supports_satisfying_exactly": n_sat,
                    "points_used": sorted({e["point_used"] for e in res[rid]["records_satisfying"]}),
                    "n_supports_satisfying_with_own_family_records": len(
                        {e["support_sha256"] for e in res[rid]["records_satisfying"] if e["point_used"] == "as recorded"}),
                    "example_satisfying_record": example[0] if example else None,
                    "failing_records": res[rid]["records_failing"][:10],
                    "label": "satisfiable" if ok else "unresolved",
                    "evidence": ("W: >= 1 exactly validated witness satisfies the exact saved query" if ok else
                                 "no witness record satisfies the exact saved query"),
                })
                out["queries"][f"{fam}/{rid}"] = d
                print(fam, rid, "sha", det["sha256_match"], "claimed", claimed, "cited",
                      len(res[rid]["supports_cited"]), "exact", n_sat, "fail", len(res[rid]["records_failing"]),
                      d["label"], f"{time.perf_counter() - t0:.0f}s", flush=True)
    # steps the reports do not call satisfiable (kept unresolved; listed for completeness)
    out["not_claimed_satisfiable"] = [
        {"query": "primary/C37_s0_B filter extension of the 119th support", "status": "z3 unknown after 1.6 ms at "
         "t = 1,797.7 s (deadline)", "label": "unresolved", "source": "report/REPORT.md section 5"},
        {"query": "debris0/C36_s0_B, C36_s1_B, C37_s0_B in-flight filter steps at the kill", "label": "unresolved",
         "note": "extension queries fix B's FBA flux vector; no W witness elsewhere for these supports "
                 "(stuck_queries_debris0.json: in_flight_support_is_W_elsewhere = false)",
         "source": "sensitivity_debris0/report/REPORT_debris0.md sections 4 and 7"},
    ]
    diag = json.load(open(EXP / "final_diagnostic_debris0" / "DONE.json"))
    allW = {r["support_id"] for f in recs for r in recs[f]}
    for row in diag["rows"]:
        if row["outcome"] == "unresolved":
            man = next(s for s in json.load(open(EXP / "final_diagnostic_debris0" / "MANIFEST.json"))["supports"]
                       if s["run_id"] == row["run_id"])
            out["not_claimed_satisfiable"].append({
                "query": f"final_diagnostic_debris0/{row['run_id']} existential fixed-support query "
                         f"{man['query_sha256'][:12]}…",
                "label": "unresolved",
                "existing_W_record_with_this_exact_support": man["support_id"] in allW,
                "note": "a fixed-support query is answered only by a point with exactly this support; no W record "
                        "of either family has it, so no existing witness can be evaluated against it"})
    out["_about"]["wall_sec"] = round(time.perf_counter() - t0, 1)
    with open(HERE / "satisfiable_recheck.json", "w") as fh:
        json.dump(out, fh, indent=1, default=sorted)
    print("done", out["_about"]["wall_sec"])


if __name__ == "__main__":
    main()
