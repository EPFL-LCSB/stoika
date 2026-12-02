"""Post-hoc analysis of the debris0 sensitivity campaign and its matched comparison with the primary campaign.

Reads campaign outputs only (under --data-root) and writes only into sensitivity_debris0/analysis/ of
--out-dir:
  ../main/{DONE.json, attempt_ledger.jsonl, runs/*/{final.json, events.jsonl, samples.json, witnesses.jsonl}}
  ../../main/runs/<paired primary run>/{events.jsonl, witnesses.jsonl, samples.json, final.json}
  ../../analysis/{run_table.json, identity_comparisons.json}      (primary analysis, as reviewed)
  ./inflight_queries_debris0.json                                (optional, from inflight_fingerprints_debris0.py)

The run table reuses the primary ``analyse_campaign.main`` unchanged (its path constants are pointed at
``../main``), then adds B's tallies recomputed from events.jsonl, the time to the first W witness, the
in-flight query at the deadline and the outer sets valid through verified nesting. Evidence levels as in
the primary report: W = exactly validated witness; Q = z3 + cvc5 UNSAT on equal bytes with an Ethos-checked
proof; U = unresolved (every single-engine z3 UNSAT is U).

Run from the repository root:
  python scripts/census/benchmark/analysis/analyse_debris0.py [--data-root DIR] [--out-dir DIR]
"""
from __future__ import annotations

import json
import statistics as st
from fractions import Fraction
from pathlib import Path

import _paths  # noqa: E402  (--data-root, --out-dir: see _paths.py)

EXP = _paths.EXP
SENS = EXP / "sensitivity_debris0"
PA = EXP / "analysis"
HERE = _paths.OUT / "sensitivity_debris0" / "analysis"   # products
HERE.mkdir(parents=True, exist_ok=True)

import analyse_campaign as ac  # noqa: E402  (primary analysis, reused)
import identity_and_diagnosis as idg  # noqa: E402

VMAIN = SENS / "main"
VRUNS = VMAIN / "runs"
PRUNS = EXP / "main" / "runs"
N_COUNTED = 75
CS = (36, 37, 39)
EPS = Fraction(4722366482869645, 2 ** 72)  # the frozen binary double of 1e-6
PAIRS = [f"C{C}_s0_{a}" for C in CS for a in "BCD"] + ["C36_s1_D"]
PRIMARY_TFA_RUNS = ["C36_s0_B", "C37_s0_B", "C39_s0_B", "C36_s0_C", "C37_s0_C", "C39_s0_C",
                    "C36_s0_D", "C36_s1_D", "C37_s0_D", "C39_s0_D"]
FAMILY = {"debris0": VRUNS, "primary": PRUNS}
COST_KEYS = ac.COST_KEYS
_EV: dict = {}


def jl(path):
    return list(idg.jl(path)) if Path(path).exists() else []


def ev(fam, rid):
    key = (fam, rid)
    if key not in _EV:
        _EV[key] = jl(FAMILY[fam] / rid / "events.jsonl")
    return _EV[key]


def final(fam, rid):
    return json.load(open(FAMILY[fam] / rid / "final.json"))


def parse(rid):
    return int(rid[1:3]), int(rid.split("_s")[1].split("_")[0]), rid.split("_")[-1]


def killed(fam, rid):
    return final(fam, rid).get("kill") is not None


# ---------------------------------------------------------------- W-level TFA evidence per run
def tfa_W(fam, rid):
    """Distinct W-level TFA supports of a run, in discovery order, with discovery time."""
    arm = parse(rid)[2]
    out, seen = [], set()
    for e in ev(fam, rid):
        hit = ((arm == "B" and e["event"] == "filter" and e.get("result") == "feasible")
               or (arm == "C" and e["event"] == "support" and e.get("stage", "").startswith("enumerate_tfa"))
               or (arm == "D" and e["event"] == "union_expansion"))
        if hit:
            s = frozenset(e["members"])
            if s not in seen:
                seen.add(s)
                out.append({"S": s, "t": e["t"], "band": e.get("active_in_decimal_band") or []})
    return out


def witness_records(fam, rid):
    arm = parse(rid)[2]
    role = {"B": "B_filter", "C": "enumerate_tfa", "D": "census"}[arm]
    return [w for w in jl(FAMILY[fam] / rid / "witnesses.jsonl") if w.get("role", "").startswith(role)]


def marker(w):
    m = set(w["members"])
    pt = w["point"]
    h = Fraction(pt.get("H2Ot", "0"))
    a = Fraction(pt.get("ACALDt", "0"))
    min_abs = min(abs(Fraction(pt[r])) for r in m)
    return {"size": len(m), "O2t": "O2t" in m,
            "H2Ot": "export" if h < 0 else ("uptake" if h > 0 else "inactive"),
            "ACALDt_active": a != 0, "PFL": "PFL" in m,
            "active_exactly_at_binary_eps": min_abs == EPS,
            "membership_consistent": (("H2Ot" in m) == (h != 0)) and (("ACALDt" in m) == (a != 0))}


def tally(markers):
    c = {"n_records": len(markers), "O2t": 0, "no_O2t": 0, "H2Ot_uptake": 0, "H2Ot_export": 0, "H2Ot_inactive": 0,
         "aerobic_export": 0, "aerobic_uptake": 0, "aerobic_inactive": 0, "anaerobic_export": 0,
         "anaerobic_uptake": 0, "anaerobic_inactive": 0, "ACALDt_active": 0, "PFL_active": 0,
         "active_exactly_at_binary_eps": 0, "membership_inconsistent": 0, "sizes": {}}
    for k in markers:
        c["O2t" if k["O2t"] else "no_O2t"] += 1
        c["H2Ot_" + k["H2Ot"]] += 1
        c[("aerobic_" if k["O2t"] else "anaerobic_") + k["H2Ot"]] += 1
        c["ACALDt_active"] += k["ACALDt_active"]
        c["PFL_active"] += k["PFL"]
        c["active_exactly_at_binary_eps"] += k["active_exactly_at_binary_eps"]
        c["membership_inconsistent"] += not k["membership_consistent"]
        c["sizes"][str(k["size"])] = c["sizes"].get(str(k["size"]), 0) + 1
    c["sizes"] = dict(sorted(c["sizes"].items()))
    return c


def first_W_t(fam, rid):
    w = tfa_W(fam, rid)
    return round(min(x["t"] for x in w), 3) if w else None


def inner_from_final(fam, rid):
    u = final(fam, rid)["summary"].get("union") or {}
    return set(u.get("complete_union") or u.get("inner") or [])


# ---------------------------------------------------------------- B tallies from events.jsonl
def b_tallies(fam, rid):
    E = ev(fam, rid)
    sup = [e for e in E if e["event"] == "support" and e.get("stage", "").startswith("B_enumerate_fba")]
    enum_done = next((e for e in E if e["event"] == "enumeration_complete"), None)
    filt = [e for e in E if e["event"] == "filter"]
    started = not any(e["event"] == "filter_not_started" for e in E)
    res = [e.get("result") for e in filt]
    unres_deadline = sum(1 for e in filt if e.get("result") == "unresolved" and str(e.get("reason", "")).startswith("deadline"))
    unres_other = sum(1 for e in filt if e.get("result") == "unresolved" and not str(e.get("reason", "")).startswith("deadline"))
    order = [e["support_id"] for e in filt]
    in_flight = 1 if (started and killed(fam, rid) and len(filt) < len(sup)) else 0
    out = {
        "B_n_fba_supports_enumerated": len(sup),
        "B_fba_enum_complete": enum_done is not None, "B_fba_enum_evidence": enum_done and enum_done.get("evidence"),
        "B_t_fba_enum_complete": enum_done and round(enum_done["t"], 3),
        "B_filter_started_recomputed": started,
        "B_n_feasible_W_recomputed": res.count("feasible"),
        "B_n_z3_unsat_single_engine_U": res.count("z3_unsat_single_engine"),
        "B_n_infeasible_Q_recomputed": res.count("infeasible_Q"),
        "B_n_classified_recomputed": res.count("feasible") + res.count("z3_unsat_single_engine") + res.count("infeasible_Q"),
        "B_n_unresolved_other": unres_other,
        "B_n_in_flight_at_kill": in_flight,
        "B_n_not_reached": (len(sup) - len(filt) - in_flight + unres_deadline) if started else len(sup),
        "B_filter_order_equals_enumeration_order": order == [s["support_id"] for s in sup][:len(order)],
        "B_n_filter_qualifications_pending": sum(1 for e in E if e["event"] == "filter_qualification"),
        "B_n_filter_qualifications_Q": sum(1 for e in E if e["event"] == "filter_qualification"
                                           and e.get("label") == "qualified_negative"),
    }
    out["B_in_flight_support_index"] = len(filt) + 1 if in_flight else None
    out["B_in_flight_support_id"] = sup[len(filt)]["support_id"] if in_flight else None
    return out


# ---------------------------------------------------------------- in-flight (stuck) step at the deadline
def in_flight(fam, rid, wall):
    C, seed, arm = parse(rid)
    E = ev(fam, rid)
    last = E[-1]
    dq = [e for e in E if e["event"] == "discovery_query"]
    sat_t = [e["native_sec"] for e in dq if e.get("status") == "sat"]
    d = {"prior_completed_queries": idg.qstats(sat_t)}
    if arm in ("C", "D"):
        unk = [e for e in dq if e.get("status") == "unknown"]
        if unk:
            q = unk[-1]
            d.update({"kind": "single discovery query; z3 returned unknown (canceled) at the runner deadline",
                      "ended_by": "z3 unknown (canceled)", "index": q["n"], "start_t": round(q["t"] - q["native_sec"], 3),
                      "sec_lower_bound": round(q["native_sec"], 2)})
        elif killed(fam, rid):
            d.update({"kind": "single discovery query; runner killed by the group deadline while z3 ran",
                      "ended_by": "group kill", "index": len(dq) + 1, "start_t": round(last["t"], 3),
                      "sec_lower_bound": round(wall - last["t"], 2),
                      "note": "driver wall minus last event t; includes <= 2 s SIGTERM grace"})
        else:
            d.update({"kind": "none", "ended_by": None})
        if arm == "D":
            known = set()
            for e in E:
                if e["event"] == "union_expansion":
                    known |= set(e["members"])
            d["unseen_size"] = N_COUNTED - len(known)
            d["n_expansions_before"] = sum(1 for e in E if e["event"] == "union_expansion")
        else:
            d["n_cuts_before"] = sum(1 for e in E if e["event"] == "support")
    else:  # B
        if any(e["event"] == "filter_not_started" for e in E):
            d.update({"kind": "budget consumed by FBA enumeration (no single stuck query); filter not started",
                      "ended_by": "runner deadline", "n_fba_supports_enumerated":
                          sum(1 for e in E if e["event"] == "support"),
                      "median_fba_query_sec": round(st.median(sat_t), 5) if sat_t else None})
        elif killed(fam, rid):
            bt = b_tallies(fam, rid)
            d.update({"kind": "filter step in flight in the runner process (no child process open) when the group "
                              "deadline killed the run",
                      "ended_by": "group kill", "index": bt["B_in_flight_support_index"],
                      "support_id": bt["B_in_flight_support_id"], "start_t": round(last["t"], 3),
                      "sec_lower_bound": round(wall - last["t"], 2),
                      "note": "fixed-pattern spec build + fresh z3 session + extension query of the next support; "
                              "the runner records the step only when it ends"})
        else:
            d.update({"kind": "filter loop reached the runner deadline (no query cut off)", "ended_by": "runner deadline"})
    if d.get("start_t") is not None:
        d["fraction_of_budget_in_flight"] = round(d["sec_lower_bound"] / 1800.0, 3)
        d["samples_during_inflight"] = idg.window(idg.samples(FAMILY[fam], rid), d["start_t"])
    return d


def query_times(fam, rid):
    """Per-query native times: completed discovery queries (C, D) or per-support filter steps (B)."""
    C, seed, arm = parse(rid)
    E = ev(fam, rid)
    if arm in ("C", "D"):
        return {"completed_discovery_native_sec": [round(e["native_sec"], 4) for e in E if e["event"] == "discovery_query"
                                                   and e.get("status") == "sat"]}
    fq = [e for e in E if e["event"] == "filter_query"]
    filt = [e for e in E if e["event"] == "filter"]
    t0 = next((e["t"] for e in E if e["event"] == "enumeration_complete"), None)
    walls, prev = [], t0
    for e in filt:
        if e.get("result") == "unresolved":
            continue
        if prev is not None:
            walls.append(round(e["t"] - prev, 4))
        prev = e["t"]
    return {"extension_native_sec": [round(e["native_sec"], 4) for e in fq if e["path"] == "extension"
                                     and e.get("native_sec") is not None],
            "existential_native_sec": [round(e["native_sec"], 4) for e in fq if e["path"] == "existential"
                                       and e.get("native_sec") is not None],
            "per_classified_support_wall_sec": walls}


def dist(v):
    return idg.qstats(v) if v else None


# ---------------------------------------------------------------- pooling (rule of the primary analysis)
def pooled(fam_runs, C):
    """Union of W supports with |S| <= C from runs at ceilings <= C (same rule as the primary analysis)."""
    pool = set()
    for fam, rid in fam_runs:
        if parse(rid)[0] <= C:
            pool |= {x["S"] for x in tfa_W(fam, rid) if len(x["S"]) <= C}
    return pool


def main():
    prim_ident = json.load(open(PA / "identity_comparisons.json"))
    prim_rt = {r["run_id"]: r for r in json.load(open(PA / "run_table.json"))["runs"]}
    fba_union = {C: set(prim_ident["fba"]["fba_union_by_C"][str(C)]) for C in CS}
    h3 = {C: prim_ident["tfa"][str(C)]["post_hoc_pooled"]["fba_union_not_yet_confirmed_under_TFA"] for C in CS}
    fba_complete = {C: {frozenset(e["members"]) for e in jl(PRUNS / f"C{C}_s0_A" / "events.jsonl")
                        if e["event"] == "support"} for C in (36, 37)}

    # ------------------------------------------------------------ run table (primary script reused)
    ac.MAIN, ac.RUNS = VMAIN, VRUNS
    rows, detail, done, order = ac.main()
    executed = [r["run_id"] for r in rows if r["state"] != "not_started"]
    inflight_fp = {}
    if (HERE / "inflight_queries_debris0.json").exists():
        inflight_fp = json.load(open(HERE / "inflight_queries_debris0.json"))
    stuck, qtimes = {}, {}
    for r in rows:
        rid = r["run_id"]
        C, seed, arm = r["ceiling_C"], r["seed"], r["arm"]
        r["family_label"] = "core_glucose_floor_1e-06_debris0"
        r["paired_primary_run"] = rid if rid in PAIRS else None
        if r["state"] == "not_started":
            continue
        W = tfa_W("debris0", rid)
        inner = set().union(*[x["S"] for x in W]) if W else set()
        assert inner == inner_from_final("debris0", rid), rid
        recs = [marker(w) for w in witness_records("debris0", rid)]
        r.update({"n_W_records": len(recs), "n_distinct_W_supports": len(W),
                  "time_to_first_W_sec": first_W_t("debris0", rid),
                  "W_support_sizes": json.dumps(tally(recs)["sizes"]),
                  "n_W_with_O2t": sum(k["O2t"] for k in recs),
                  "n_W_H2Ot_export": sum(k["H2Ot"] == "export" for k in recs),
                  "n_W_decimal_band_nonempty": sum(1 for x in W if x["band"]),
                  "confirmed_reactions_W": len(inner),
                  "confirmed_reaction_ids": "+".join(sorted(inner)),
                  "certified_fba_union_size": len(fba_union[C]),
                  "confirmed_outside_fba_union": len(inner - fba_union[C]),
                  "unresolved_vs_certified_fba_union": len(fba_union[C] - inner),
                  "outer_set_valid_source": ("own Q-complete FBA enumeration (nesting)"
                                             if r.get("outer_set_own_source", "").startswith("own Q")
                                             else "certified FBA union of primary E (W+Q) through verified nesting"),
                  "h3_confirmed_here": "+".join(sorted(set(h3[C]) & inner)),
                  "n_h3_confirmed_here": len(set(h3[C]) & inner),
                  "evidence_level": "W inner set; every other counted reaction U (no Q in either direction)"})
        if arm == "B":
            bt = b_tallies("debris0", rid)
            r["B_n_not_reached_final_json"] = r.get("B_n_not_filtered_deadline")
            r.pop("B_n_not_filtered_deadline", None)
            r.update(bt)
            r["B_n_unresolved_total_recomputed"] = (bt["B_n_fba_supports_enumerated"] - bt["B_n_feasible_W_recomputed"]
                                                    - bt["B_n_infeasible_Q_recomputed"])
        d = in_flight("debris0", rid, r["wall_sec_driver"])
        if rid in inflight_fp:
            d["standalone_query"] = inflight_fp[rid]
        stuck[rid] = d
        r.update({"inflight_kind": d["kind"], "inflight_ended_by": d.get("ended_by"),
                  "inflight_index": d.get("index"), "inflight_start_t": d.get("start_t"),
                  "inflight_sec_lower_bound": d.get("sec_lower_bound"),
                  "inflight_fraction_of_budget": d.get("fraction_of_budget_in_flight"),
                  "inflight_standalone_sha256": (inflight_fp.get(rid) or {}).get("standalone_spec_sha256")})
        qtimes[rid] = {"debris0": query_times("debris0", rid)}
        if rid in PAIRS:
            qtimes[rid]["primary"] = query_times("primary", rid)
    # load samples per run
    loads = []
    for rid in executed:
        sm = idg.samples(VRUNS, rid)
        lv = [x["load1"] for x in sm]
        loads.append({"run_id": rid, "n_samples": len(sm), "load1_mean": round(st.mean(lv), 3),
                      "load1_median": st.median(lv), "load1_max": max(lv),
                      "fraction_samples_load1_above_2": round(sum(1 for x in lv if x > 2) / len(lv), 4),
                      "group_rss_mib_max": max(x["group_rss_mib"] for x in sm),
                      "n_processes_max": max(x["n_processes"] for x in sm)})
    lb = {x["run_id"]: x for x in loads}
    for r in rows:
        if r["run_id"] in lb:
            r.update({"load1_median": lb[r["run_id"]]["load1_median"],
                      "fraction_samples_load1_above_2": lb[r["run_id"]]["fraction_samples_load1_above_2"]})
    idg.write_csv(HERE / "run_table_debris0.csv", rows)
    json.dump({"source": "../main/DONE.json, attempt_ledger.jsonl, runs/*/final.json, events.jsonl, samples.json, "
                         "witnesses.jsonl; primary ../../analysis/identity_comparisons.json for the certified FBA unions",
               "family": "core_glucose_floor_1e-06_debris0 (TFA (δ = 0), debris removed)",
               "notes": [
                   "27 planned runs (arms B, C, D x C in {36, 37, 39} x seeds {0, 1, 2}); 11 timed out, 16 not started",
                   "state=timeout runs are censored at the 1,800 s per-run limit; nothing is imputed",
                   "costs_reconstructed_lower_bounds=true: the runner was killed before arm_end; costs were rebuilt "
                   "from events.jsonl and calls.jsonl and exclude the step in flight at the kill",
                   "B tallies (suffix _recomputed, B_n_not_reached, B_n_in_flight_at_kill) are recomputed from "
                   "events.jsonl; final.json's n_not_reached counts the in-flight support as not reached",
                   "confirmed_reactions_W = union of the run's W-level TFA supports (equals final.json inner set, asserted)",
                   "unresolved_vs_certified_fba_union: the certified FBA union (primary E, W+Q) is a valid outer set of "
                   "every TFA run through verified nesting (the FBA family is the primary one; ADDENDUM section 3)",
                   "inflight_*: the step in flight when the run ended; seconds are lower bounds",
               ], "runs": rows}, open(HERE / "run_table_debris0.json", "w"), indent=1, default=list)
    idg.write_csv(HERE / "machine_load_debris0.csv", loads)

    # ------------------------------------------------------------ costs (long form, both families for pairs)
    long = []
    for r in rows:
        if r["state"] == "not_started":
            continue
        for fam, src in (("debris0", r), ("primary", prim_rt.get(r["run_id"]) if r["run_id"] in PAIRS else None)):
            if not src:
                continue
            for c in COST_KEYS:
                if src.get(f"{c}_wall_sec") is None:
                    continue
                long.append({"family": fam, "run_id": r["run_id"], "arm": r["arm"], "C": r["ceiling_C"],
                             "seed": r["seed"], "component": c, "wall_sec": src[f"{c}_wall_sec"],
                             "cpu_sec": src.get(f"{c}_cpu_sec"), "censored_lower_bound": True,
                             "reconstructed_after_kill": src.get("costs_reconstructed_lower_bounds")})
    idg.write_csv(HERE / "costs_long_debris0.csv", long)

    # ------------------------------------------------------------ witness markers (H1, H2, H7)
    markers = {"note": "One entry per W witness record (B filter, C enumeration, D expansion). H2Ot sign from the "
                       "saved exact witness: + = uptake (h2o_e -> h2o_c), - = export. O2t in S = aerobic support.",
               "debris0": {}, "primary": {}}
    for rid in executed:
        markers["debris0"][rid] = tally([marker(w) for w in witness_records("debris0", rid)])
    for rid in PRIMARY_TFA_RUNS:
        markers["primary"][rid] = tally([marker(w) for w in witness_records("primary", rid)])
    for fam in ("debris0", "primary"):
        allm = []
        for rid in (executed if fam == "debris0" else PRIMARY_TFA_RUNS):
            if parse(rid)[2] in "BCD":
                allm += [marker(w) for w in witness_records(fam, rid)]
        markers[fam]["ALL_RECORDS"] = tally(allm)
    # distinct supports, pooled per family
    vruns = [("debris0", rid) for rid in executed]
    pruns = [("primary", rid) for rid in PRIMARY_TFA_RUNS]
    for fam, runs_ in (("debris0", vruns), ("primary", pruns)):
        allS = set()
        for f, rid in runs_:
            allS |= {x["S"] for x in tfa_W(f, rid)}
        markers[fam]["DISTINCT_SUPPORTS"] = {"n": len(allS), "with_O2t": sum("O2t" in s for s in allS),
                                             "with_H2Ot": sum("H2Ot" in s for s in allS)}
    json.dump(markers, open(HERE / "witness_markers_debris0.json", "w"), indent=1)

    # ------------------------------------------------------------ identities, pooling, H3, H5, H7
    pools = {}
    ident = {"rule": "post_hoc_pooled = union of W supports with |S| <= C from runs at ceilings <= C (primary rule). "
                     "combined = debris0 pool plus the primary W supports, which stay exactly valid in this family "
                     "(ADDENDUM section 7; family/variant_check.json).", "by_C": {}}
    for C in CS:
        vp, pp = pooled(vruns, C), pooled(pruns, C)
        comb = vp | pp
        vi, pi_, ci = (set().union(*x) if x else set() for x in (vp, pp, comb))
        e = {"certified_fba_union_size": len(fba_union[C]),
             "debris0_pooled": {"n_distinct_W_supports": len(vp), "inner_union_size": len(vi),
                                "inner_union": sorted(vi), "inside_fba_union": vi <= fba_union[C],
                                "fba_union_not_confirmed": sorted(fba_union[C] - vi)},
             "primary_pooled_recomputed": {"n_distinct_W_supports": len(pp), "inner_union_size": len(pi_),
                                           "matches_primary_identity_json":
                                               len(pp) == prim_ident["tfa"][str(C)]["post_hoc_pooled"]["n_distinct_W_supports"]
                                               and sorted(pi_) == prim_ident["tfa"][str(C)]["post_hoc_pooled"]["inner_union"]},
             "combined_pooled": {"n_distinct_W_supports": len(comb), "inner_union_size": len(ci),
                                 "fba_union_not_confirmed": sorted(fba_union[C] - ci)},
             "reactions_debris0_only_vs_primary_pool": sorted(vi - pi_),
             "reactions_primary_only_vs_debris0_pool": sorted(pi_ - vi),
             "supports_shared": len(vp & pp), "supports_debris0_only": len(vp - pp), "supports_primary_only": len(pp - vp),
             "H3_list_primary": h3[C],
             "H3_confirmed_in_debris0_pool": sorted(set(h3[C]) & vi),
             "H3_still_unconfirmed_in_debris0_pool": sorted(set(h3[C]) - vi),
             "H3_confirmed_by_run": {rid: sorted(set(h3[C]) & set().union(*[x["S"] for x in tfa_W("debris0", rid)]))
                                     for rid in executed if parse(rid)[0] == C and tfa_W("debris0", rid)},
             "certified_TFA_exclusions": []}
        h3_where = {}
        for rx in h3[C]:
            hits = []
            for rid in executed:
                if parse(rid)[0] > C:
                    continue
                for x in tfa_W("debris0", rid):
                    if rx in x["S"] and len(x["S"]) <= C:
                        hits.append(len(x["S"]))
            h3_where[rx] = {"n_W_supports_in_pool": len(hits), "min_size": min(hits) if hits else None}
        e["H3_detail"] = h3_where
        if C in fba_complete:
            e["debris0_W_supports_inside_certified_FBA_support_set (nesting)"] = all(s in fba_complete[C] for s in vp)
            sizes_fba = {}
            for s in fba_complete[C]:
                sizes_fba[len(s)] = sizes_fba.get(len(s), 0) + 1
            small = [s for s in fba_complete[C] if len(s) < 36]
            e["fba_supports_below_36"] = {"n": len(small), "W_in_debris0": sum(s in vp for s in small),
                                          "W_in_primary": sum(s in pp for s in small),
                                          "by_size": {str(k): {"fba": sum(1 for s in small if len(s) == k),
                                                               "W_debris0": sum(1 for s in small if len(s) == k and s in vp),
                                                               "W_primary": sum(1 for s in small if len(s) == k and s in pp)}
                                                      for k in sorted({len(s) for s in small})}}
        # H7: W supports smaller than 36 in this family (from any run)
        below = []
        for rid in executed:
            for w in witness_records("debris0", rid):
                k = marker(w)
                if k["size"] < 36 and parse(rid)[0] == C:
                    below.append({"run_id": rid, "support_id": idg.sid(w["members"]), **k})
        e["H7_W_records_below_36_from_runs_at_this_C"] = below
        if C in fba_complete:
            # where the reactions still unconfirmed in this family sit among the certified FBA supports,
            # and whether any debris0 B run classified those supports (B's closure argument, spec section 7)
            cls = {}
            for rid in executed:
                if parse(rid)[0] == C and parse(rid)[2] == "B":
                    for x in ev("debris0", rid):
                        if x["event"] == "filter" and x.get("result") != "unresolved":
                            cls.setdefault(frozenset(x["members"]), set()).add(x["result"])
            e["still_unconfirmed_in_fba_supports"] = {
                rx: {"n_fba_supports": sum(rx in s for s in fba_complete[C]),
                     "n_classified_by_debris0_B": sum(1 for s in cls if rx in s),
                     "results": sorted({r_ for s in cls if rx in s for r_ in cls[s]})}
                for rx in sorted(fba_union[C] - vi)}
            e["B_closure_argument_holds"] = not (fba_union[C] - vi)  # no Q exclusion exists in this family
            e["B_closure_note"] = ("closure would need every FBA support containing a still-unconfirmed reaction to be "
                                   "classified Q-infeasible; none is Q, so the argument cannot hold here")
        ident["by_C"][str(C)] = e
        pools[C] = comb
    # post-hoc satisfiability of every in-flight question, from the combined W pool at the run's C
    for rid, d in stuck.items():
        C, seed, arm = parse(rid)
        pool = pools[C]
        E = ev("debris0", rid)
        if arm == "C" and d.get("start_t") is not None:
            blocked = {frozenset(e["members"]) for e in E if e["event"] == "support"}
            sat_by = [s for s in pool if s not in blocked]
            d["post_hoc_satisfiability"] = {"n_W_supports_outside_all_cuts": len(sat_by),
                                            "satisfiable_by_W_evidence": bool(sat_by)}
        elif arm == "D" and d.get("start_t") is not None:
            known = set()
            for e in E:
                if e["event"] == "union_expansion":
                    known |= set(e["members"])
            sat_by = [s for s in pool if s - known]
            d["post_hoc_satisfiability"] = {"n_W_supports_with_an_unseen_reaction": len(sat_by),
                                            "unseen_reactions_witnessed": sorted(set().union(*sat_by) - known) if sat_by else [],
                                            "satisfiable_by_W_evidence": bool(sat_by)}
        elif arm == "B" and d.get("support_id"):
            S = frozenset(d["support_id"].split("+"))
            d["post_hoc_satisfiability"] = {
                "in_flight_support_is_W_elsewhere": S in pool,
                "note": "the extension query fixes B's FBA flux vector, so a W realisation elsewhere answers the "
                        "existential question for this support, not the extension query itself"}
        if "post_hoc_satisfiability" in d:
            d["post_hoc_satisfiability"]["pool"] = ("combined W pool at this C: debris0 runs plus primary W supports "
                                                    "(valid in this family by ADDENDUM section 7)")
    # FBA stage of B: identical to the primary? (same FBA family)
    fba_check = {}
    for rid in ("C36_s0_B", "C37_s0_B", "C39_s0_B", "C36_s1_B"):
        v = [e["support_id"] for e in ev("debris0", rid) if e["event"] == "support"]
        p_rid = rid if (PRUNS / rid).exists() and rid != "C36_s1_B" else None
        p = [e["support_id"] for e in ev("primary", p_rid) if e["event"] == "support"] if p_rid else None
        k = min(len(v), len(p)) if p else 0
        fba_check[rid] = {"n_debris0": len(v), "n_primary_same_run_id": len(p) if p else None,
                          "same_order_on_common_prefix": (v[:k] == p[:k]) if p else None,
                          "common_prefix_len": k}
        C = parse(rid)[0]
        if C in fba_complete:
            fba_check[rid]["equals_primary_A_certified_set"] = {frozenset(s.split("+")) for s in v} == fba_complete[C]
    v0 = [e["support_id"] for e in ev("debris0", "C36_s0_B") if e["event"] == "support"]
    v1 = [e["support_id"] for e in ev("debris0", "C36_s1_B") if e["event"] == "support"]
    fba_check["C36_seed0_vs_seed1_B_same_order"] = v0 == v1
    ident["B_fba_stage_checks"] = fba_check
    json.dump(ident, open(HERE / "identity_debris0.json", "w"), indent=1)

    # ------------------------------------------------------------ matched pairs
    pairs = []
    vrow = {r["run_id"]: r for r in rows}
    for rid in PAIRS:
        C, seed, arm = parse(rid)
        vr, pr = vrow[rid], prim_rt[rid]
        VW, PW = tfa_W("debris0", rid), tfa_W("primary", rid)
        vS, pS = {x["S"] for x in VW}, {x["S"] for x in PW}
        vi = set().union(*vS) if vS else set()
        pi_ = set().union(*pS) if pS else set()
        vm = tally([marker(w) for w in witness_records("debris0", rid)])
        pm = tally([marker(w) for w in witness_records("primary", rid)])
        p_pool_all = pooled(pruns, C) | {s for s in pooled(pruns, 39) if len(s) <= C}
        d = {"pair": rid, "arm": arm, "C": C, "seed": seed,
             "state_primary": pr["state"], "state_debris0": vr["state"],
             "union_complete_primary": pr.get("union_complete"), "union_complete_debris0": vr.get("union_complete"),
             "wall_primary": round(pr["wall_sec_driver"], 1), "wall_debris0": round(vr["wall_sec_driver"], 1),
             "cpu_primary": round(pr["cpu_sec_incl_children"], 1), "cpu_debris0": round(vr["cpu_sec_incl_children"], 1),
             "confirmed_primary": len(pi_), "confirmed_debris0": len(vi),
             "confirmed_ids_primary": sorted(pi_), "confirmed_ids_debris0": sorted(vi),
             "confirmed_shared": len(vi & pi_), "confirmed_debris0_only": sorted(vi - pi_),
             "confirmed_primary_only": sorted(pi_ - vi),
             "W_supports_primary": len(pS), "W_supports_debris0": len(vS), "W_supports_shared": len(vS & pS),
             "W_supports_debris0_only": len(vS - pS), "W_supports_primary_only": len(pS - vS),
             "debris0_only_supports_W_in_primary_pool_elsewhere": len((vS - pS) & p_pool_all),
             "W_sizes_primary": pm["sizes"], "W_sizes_debris0": vm["sizes"],
             "W_O2t_primary": pm["O2t"], "W_O2t_debris0": vm["O2t"],
             "W_H2Ot_export_primary": pm["H2Ot_export"], "W_H2Ot_export_debris0": vm["H2Ot_export"],
             "W_H2Ot_uptake_primary": pm["H2Ot_uptake"], "W_H2Ot_uptake_debris0": vm["H2Ot_uptake"],
             "W_H2Ot_inactive_primary": pm["H2Ot_inactive"], "W_H2Ot_inactive_debris0": vm["H2Ot_inactive"],
             "W_ACALDt_active_primary": pm["ACALDt_active"], "W_ACALDt_active_debris0": vm["ACALDt_active"],
             "H3_in_primary": sorted(set(h3[C]) & pi_), "H3_in_debris0": sorted(set(h3[C]) & vi),
             "Q_negatives_primary": 0, "Q_negatives_debris0": 0,
             "time_to_first_W_primary": first_W_t("primary", rid), "time_to_first_W_debris0": first_W_t("debris0", rid),
             "discovery_queries_primary": pr.get("discovery_queries"), "discovery_queries_debris0": vr.get("discovery_queries"),
             "filter_queries_primary": pr.get("filter_queries"), "filter_queries_debris0": vr.get("filter_queries"),
             "inflight_primary": in_flight("primary", rid, pr["wall_sec_driver"]),
             "inflight_debris0": stuck[rid]}
        for c in COST_KEYS:
            d[f"{c}_wall_primary"] = pr.get(f"{c}_wall_sec")
            d[f"{c}_wall_debris0"] = vr.get(f"{c}_wall_sec")
        if arm == "B":
            pb, vb = b_tallies("primary", rid), b_tallies("debris0", rid)
            d["B_primary"], d["B_debris0"] = pb, vb
            pres = {e["support_id"]: e.get("result") for e in ev("primary", rid) if e["event"] == "filter"}
            vres = {e["support_id"]: e.get("result") for e in ev("debris0", rid) if e["event"] == "filter"}
            pext = {e["support_id"]: e["native_sec"] for e in ev("primary", rid) if e["event"] == "filter_query"
                    and e["path"] == "extension" and e.get("native_sec") is not None}
            vext = {e["support_id"]: e["native_sec"] for e in ev("debris0", rid) if e["event"] == "filter_query"
                    and e["path"] == "extension" and e.get("native_sec") is not None}
            both = [s for s in vres if s in pres and vres[s] != "unresolved" and pres[s] != "unresolved"]
            xt = {}
            for s in both:
                k = f"primary {pres[s]} -> debris0 {vres[s]}"
                xt[k] = xt.get(k, 0) + 1
            d["B_common_classified_crosstab"] = xt
            d["B_common_classified_n"] = len(both)
            com = [s for s in both if s in pext and s in vext]
            d["B_common_extension_native_sec"] = {"n": len(com),
                                                  "primary": dist([pext[s] for s in com]),
                                                  "debris0": dist([vext[s] for s in com])}
            # FBA-witness water direction of supports that changed class (B's own FBA witness, debris0 run)
            fbaw = {idg.sid(w["members"]): w for w in jl(VRUNS / rid / "witnesses.jsonl")
                    if w.get("role", "").startswith("B_enumerate_fba")}
            changed = [s for s in both if pres[s] == "z3_unsat_single_engine" and vres[s] == "feasible"]
            d["B_primary_unsat_now_W"] = {"n": len(changed),
                                          "FBA_witness_exports_water": sum(marker(fbaw[s])["H2Ot"] == "export"
                                                                           for s in changed if s in fbaw),
                                          "with_O2t": sum("O2t" in s.split("+") for s in changed)}
            vun = [s for s in vres if vres[s] == "z3_unsat_single_engine"]
            d["B_debris0_z3_unsat_supports"] = [{"support_id": s, "size": len(s.split("+")),
                                                 "O2t": "O2t" in s.split("+"),
                                                 "FBA_witness_H2Ot": marker(fbaw[s])["H2Ot"] if s in fbaw else None,
                                                 "primary_result": pres.get(s)} for s in vun]
        pairs.append(d)
    json.dump(pairs, open(HERE / "matched_pairs_debris0.json", "w"), indent=1, default=list)
    flat = []
    for d in pairs:
        f = {k: (json.dumps(v) if isinstance(v, (list, dict)) and k not in ("inflight_primary", "inflight_debris0",
                                                                             "B_primary", "B_debris0") else v)
             for k, v in d.items() if k not in ("inflight_primary", "inflight_debris0", "B_primary", "B_debris0")}
        for fam in ("primary", "debris0"):
            q = d[f"inflight_{fam}"]
            f[f"inflight_kind_{fam}"] = q["kind"]
            f[f"inflight_sec_lb_{fam}"] = q.get("sec_lower_bound")
            f[f"inflight_start_t_{fam}"] = q.get("start_t")
        flat.append(f)
    idg.write_csv(HERE / "matched_pairs_debris0.csv", flat)

    # ------------------------------------------------------------ stuck queries and per-query times
    json.dump(stuck, open(HERE / "stuck_queries_debris0.json", "w"), indent=1)
    sflat = []
    for rid, d in stuck.items():
        p = d.get("prior_completed_queries") or {}
        w = d.get("samples_during_inflight") or {}
        sflat.append({"run_id": rid, "kind": d["kind"], "ended_by": d.get("ended_by"), "index": d.get("index"),
                      "start_t": d.get("start_t"), "sec_lower_bound": d.get("sec_lower_bound"),
                      "fraction_of_budget": d.get("fraction_of_budget_in_flight"),
                      "unseen_size": d.get("unseen_size"), "n_cuts_before": d.get("n_cuts_before"),
                      "n_expansions_before": d.get("n_expansions_before"),
                      "prior_q_n": p.get("n"), "prior_q_median_sec": p.get("median_sec"),
                      "prior_q_max_sec": p.get("max_sec"), "prior_q_sum_sec": p.get("sum_sec"),
                      "inflight_cpu_per_wall": w.get("cpu_sec_per_wall_sec"),
                      "inflight_rss_start_mib": w.get("group_rss_mib_at_start"),
                      "inflight_rss_end_mib": w.get("group_rss_mib_at_end"), "inflight_load1_mean": w.get("load1_mean"),
                      "standalone_sha256": (d.get("standalone_query") or {}).get("standalone_spec_sha256"),
                      "post_hoc_satisfiable_by_W": (d.get("post_hoc_satisfiability") or {}).get(
                          "satisfiable_by_W_evidence", (d.get("post_hoc_satisfiability") or {}).get("in_flight_support_is_W_elsewhere"))})
    idg.write_csv(HERE / "stuck_queries_debris0.csv", sflat)
    qt = {"note": "native z3 seconds of completed queries (C, D) or per-support filter steps (B); the in-flight "
                  "step at the deadline is censored and listed in stuck_queries_debris0.json", "runs": {}}
    for rid, fams in qtimes.items():
        qt["runs"][rid] = {fam: {k: {"values": v, "stats": dist(v)} for k, v in x.items()} for fam, x in fams.items()}
    json.dump(qt, open(HERE / "query_times_debris0.json", "w"), indent=1)
    print("wrote", sorted(p.name for p in HERE.iterdir() if p.suffix in (".csv", ".json")))


if __name__ == "__main__":
    main()
