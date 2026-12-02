"""Identity comparisons, stuck-query diagnosis, cost tables and witness biochemistry.

Called by analyse_campaign.py. Every set below is built from exactly validated (level W)
supports and witnesses or from level-Q completion records in the campaign outputs. Sets
pooled across runs are labelled ``post_hoc_pooled``: they are analysis-level unions of
W-level evidence, not results of any single timed run.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path
import statistics as st

N_COUNTED = 75
ENGINE = "z3 4.15.8 (in-process incremental QF_LRA session, threads=1)"


def jl(path):
    with open(path) as fh:
        for line in fh:
            if line.strip():
                yield json.loads(line)


def sid(members):
    return "+".join(sorted(members))


def qstats(values):
    v = sorted(x for x in values if x is not None)
    if not v:
        return None
    return {"n": len(v), "sum_sec": round(sum(v), 4), "median_sec": round(st.median(v), 4),
            "p90_sec": round(v[min(len(v) - 1, int(0.9 * len(v)))], 4), "max_sec": round(v[-1], 4),
            "min_sec": round(v[0], 6)}


def write_csv(path, rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in keys})


def samples(runs, rid):
    p = runs / rid / "samples.json"
    s = json.load(open(p))
    return [dict(zip(s["columns"], r)) for r in s["rows"]]


def window(rows, t_from, t_to=None):
    after = [r for r in rows if r["t_sec"] >= t_from and (t_to is None or r["t_sec"] <= t_to)]
    before = [r for r in rows if r["t_sec"] <= t_from]
    if not after or not before:
        return None
    a, b = before[-1], after[-1]
    dt = b["t_sec"] - a["t_sec"]
    return {"t_first_sample": a["t_sec"], "t_last_sample": b["t_sec"],
            "group_cpu_sec_gained": round(b["group_cpu_sec"] - a["group_cpu_sec"], 2),
            "cpu_sec_per_wall_sec": round((b["group_cpu_sec"] - a["group_cpu_sec"]) / dt, 3) if dt > 0 else None,
            "group_rss_mib_at_start": a["group_rss_mib"], "group_rss_mib_at_end": b["group_rss_mib"],
            "group_rss_mib_max": max(r["group_rss_mib"] for r in after),
            "n_processes_max": max(r["n_processes"] for r in after),
            "load1_mean": round(st.mean(r["load1"] for r in after), 2),
            "load1_max": max(r["load1"] for r in after)}


def run(rows, detail, done, out: Path, runs: Path):
    byid = {r["run_id"]: r for r in rows}
    ev = {rid: d["events"] for rid, d in detail.items()}
    fin = {rid: d["final"] for rid, d in detail.items()}

    # ------------------------------------------------------------------ run table
    write_csv(out / "run_table.csv", rows)
    json.dump({"source": "main/DONE.json, main/attempt_ledger.jsonl, main/runs/*/final.json, events.jsonl, samples.json",
               "notes": [
                   "state=timeout runs are censored at the 1,800 s per-run limit; no time or count is imputed",
                   "costs_reconstructed_lower_bounds=true: the runner was killed before arm_end; its cost components "
                   "were rebuilt from events.jsonl and calls.jsonl and exclude the step in flight at the kill",
                   "unresolved_within_run = 75 counted reactions minus confirmed ones when the union is not complete "
                   "(no run has a certified TFA exclusion, so its own outer set is trivial)",
                   "B_tfa_support_count_upper is set only when B's FBA enumeration is certified exhaustive (Q)",
                   "outer_set_own_valid_size / unresolved_vs_own_valid_outer (added after review round 1): B's own "
                   "Q-complete FBA enumeration gives a valid outer set (65 at C = 36, 71 at C = 37) through verified "
                   "nesting, although its final.json outer_note says 'no valid outer set beyond the trivial one'",
                   "final.json filter summaries of B report n_not_reached = 0 because supports skipped at the deadline "
                   "are counted inside n_unresolved; B_n_not_filtered_deadline and B_n_classified are recomputed "
                   "from events.jsonl (filter result=unresolved, reason=deadline)",
               ], "runs": rows}, open(out / "run_table.json", "w"), indent=1)

    # ------------------------------------------------------------------ supports and unions per run
    def supports(rid, stage_prefix):
        return [frozenset(e["members"]) for e in ev.get(rid, []) if e["event"] == "support"
                and e.get("stage", "").startswith(stage_prefix)]

    def b_classes(rid):
        out_ = {"feasible_W": set(), "z3_unsat_single_engine": set(), "not_filtered_deadline": set(),
                "unknown_extension": set()}
        for e in ev.get(rid, []):
            if e["event"] != "filter":
                continue
            if e.get("result") == "feasible":
                out_["feasible_W"].add(frozenset(e["members"]))
            elif e.get("result") == "z3_unsat_single_engine":
                out_["z3_unsat_single_engine"].add(frozenset(e["members"]))
            elif e.get("reason") == "deadline":
                out_["not_filtered_deadline"].add(e["support_id"])
            else:
                out_["unknown_extension"].add(e["support_id"])
        return out_

    def census_witness_supports(rid):
        return [frozenset(e["members"]) for e in ev.get(rid, []) if e["event"] == "union_expansion"]

    def inner(rid):
        u = fin[rid]["summary"].get("union") or {}
        return set(u.get("complete_union") or u.get("inner") or [])

    fba_union, fba_residual = {}, {}
    for C in (36, 37, 39):
        rid = f"C{C}_s0_E"
        fba_union[C] = inner(rid)
        cen = fin[rid]["summary"]["census"]
        fba_residual[C] = sorted(cen["residual"])
    ident = {"evidence_note": "W = exactly validated witness; Q = z3+cvc5 UNSAT on equal query bytes with an Ethos-checked "
                              "cvc5 proof; U = unresolved. Single-engine z3 UNSAT is U.", "fba": {}, "tfa": {}}

    # FBA: A vs E, seeds, A vs B stage 1
    for C in (36, 37, 39):
        a = f"C{C}_s0_A"
        A_sup = supports(a, "enumerate_fba")
        A_union = set().union(*A_sup) if A_sup else set()
        entry = {"E_union_size": len(fba_union[C]), "E_union_evidence": byid[f"C{C}_s0_E"]["union_evidence"],
                 "E_residual_excluded_under_FBA_at_C": fba_residual[C],
                 "A_complete": byid[a].get("enum_complete") is True, "A_n_supports": len(A_sup),
                 "A_union_size": len(A_union), "A_union_equals_E_union": A_union == fba_union[C],
                 "A_union_minus_E": sorted(A_union - fba_union[C]), "E_minus_A_union": sorted(fba_union[C] - A_union)}
        b = f"C{C}_s0_B"
        B1 = supports(b, "B_enumerate_fba")
        entry["B_stage1_n_supports"] = len(B1)
        k = min(len(A_sup), len(B1))
        entry["A_and_B_stage1_identical_prefix_len"] = sum(1 for i in range(k) if A_sup[i] == B1[i]) if k else 0
        entry["A_and_B_stage1_same_order_on_common_prefix"] = all(A_sup[i] == B1[i] for i in range(k))
        entry["A_and_B_stage1_identical_sets"] = set(A_sup) == set(B1)
        ident["fba"][str(C)] = entry
    s1 = supports("C36_s1_A", "enumerate_fba")
    s0 = supports("C36_s0_A", "enumerate_fba")
    ident["fba"]["36"]["A_seed0_vs_seed1_identical_support_sets"] = set(s0) == set(s1)
    ident["fba"]["36"]["A_seed0_vs_seed1_same_discovery_order"] = s0 == s1
    ident["fba"]["36"]["A_seed1_n_supports"] = len(s1)
    # union growth with C
    ident["fba"]["union_nested_36_in_37_in_39"] = fba_union[36] <= fba_union[37] <= fba_union[39]
    ident["fba"]["union_added_36_to_37"] = sorted(fba_union[37] - fba_union[36])
    ident["fba"]["union_added_37_to_39"] = sorted(fba_union[39] - fba_union[37])
    ident["fba"]["fba_union_by_C"] = {str(C): sorted(fba_union[C]) for C in fba_union}

    fba_supports_complete = {36: set(s0), 37: set(supports("C37_s0_A", "enumerate_fba"))}

    # TFA: per C, every W-level TFA support from B (filter), C, D (witness supports)
    tfa_W_by_C = {}
    for C in (36, 37, 39):
        e = {}
        bc_ = b_classes(f"C{C}_s0_B")
        Csup = set(supports(f"C{C}_s0_C", "enumerate_tfa"))
        Dsup = set(census_witness_supports(f"C{C}_s0_D"))
        if C == 36:
            Dsup |= set(census_witness_supports("C36_s1_D"))
        e["B_feasible_W"] = len(bc_["feasible_W"])
        e["B_z3_unsat_single_engine_U"] = len(bc_["z3_unsat_single_engine"])
        e["B_not_filtered_deadline"] = len(bc_["not_filtered_deadline"])
        e["B_unknown_extension_U"] = len(bc_["unknown_extension"])
        e["C_supports_W"] = len(Csup)
        e["D_witness_supports_W"] = len(Dsup)
        e["C_and_B_feasible_common"] = len(Csup & bc_["feasible_W"])
        e["C_supports_found_by_B_as_feasible"] = len(Csup & bc_["feasible_W"])
        e["C_supports_labelled_z3_unsat_by_B (contradiction if >0)"] = len(Csup & bc_["z3_unsat_single_engine"])
        e["D_supports_labelled_z3_unsat_by_B (contradiction if >0)"] = len(Dsup & bc_["z3_unsat_single_engine"])
        all_ids = set(fin[f"C{C}_s0_B"]["summary"].get("filter", {}).get("classes", {}).keys())
        e["C_supports_not_reached_by_B_filter"] = len({sid(s) for s in Csup} & bc_["not_filtered_deadline"])
        e["C_supports_absent_from_B_stage1_list"] = len({sid(s) for s in Csup} - all_ids) if all_ids else None
        if C in fba_supports_complete:
            e["C_supports_inside_complete_FBA_support_set (nesting)"] = all(s in fba_supports_complete[C] for s in Csup)
            e["D_supports_inside_complete_FBA_support_set (nesting)"] = all(s in fba_supports_complete[C] for s in Dsup)
            e["B_feasible_inside_complete_FBA_support_set (nesting)"] = all(
                s in fba_supports_complete[C] for s in bc_["feasible_W"])
        inner_B = set().union(*bc_["feasible_W"]) if bc_["feasible_W"] else set()
        inner_C, inner_D = inner(f"C{C}_s0_C"), inner(f"C{C}_s0_D")
        e["inner_B"], e["inner_C"], e["inner_D_seed0"] = sorted(inner_B), sorted(inner_C), sorted(inner_D)
        e["inner_sizes"] = {"B": len(inner_B), "C": len(inner_C), "D_seed0": len(inner_D)}
        e["inner_B_equals_run_summary"] = inner_B == inner(f"C{C}_s0_B")
        if C == 36:
            e["inner_D_seed1"] = sorted(inner("C36_s1_D"))
            e["inner_sizes"]["D_seed1"] = len(e["inner_D_seed1"])
        arms_union = inner_B | inner_C | inner_D | (inner("C36_s1_D") if C == 36 else set())
        e["inner_union_across_arms_same_C"] = sorted(arms_union)
        e["inner_union_across_arms_same_C_size"] = len(arms_union)
        e["inner_intersection_B_C_D"] = sorted(inner_B & inner_C & inner_D)
        e["only_in_B"] = sorted(inner_B - inner_C - inner_D)
        e["only_in_C"] = sorted(inner_C - inner_B - inner_D)
        e["only_in_D_seed0"] = sorted(inner_D - inner_B - inner_C)
        e["participants_inside_complete_FBA_union (nesting)"] = arms_union <= fba_union[C]
        e["participants_outside_FBA_union"] = sorted(arms_union - fba_union[C])
        tfa_W_by_C[C] = bc_["feasible_W"] | Csup | Dsup
        e["distinct_W_TFA_supports_same_C"] = len(tfa_W_by_C[C])
        ident["tfa"][str(C)] = e
    # post-hoc pooling: a W-level TFA support with |S| <= C' is a TFA support for every C >= C'
    pooled = {}
    for C in (36, 37, 39):
        pool = set()
        for Cp in (36, 37, 39):
            if Cp <= C:
                pool |= {s for s in tfa_W_by_C[Cp] if len(s) <= C}
        pooled[C] = pool
        pu = set().union(*pool) if pool else set()
        n_fba = len(fba_supports_complete[C]) if C in fba_supports_complete else None
        ident["tfa"][str(C)]["post_hoc_pooled"] = {
            "rule": "union of W-level TFA supports with |S| <= C from every run at ceilings <= C (B, C, D, both seeds)",
            "n_distinct_W_supports": len(pool), "inner_union": sorted(pu), "inner_union_size": len(pu),
            "inside_FBA_union": pu <= fba_union[C],
            "fba_union_not_yet_confirmed_under_TFA": sorted(fba_union[C] - pu),
            "n_fba_union_not_yet_confirmed": len(fba_union[C] - pu),
            "certified_TFA_exclusions": [],
            "tfa_support_count_bounds": None if n_fba is None else {
                "lower_W": len(pool), "upper": n_fba,
                "upper_basis": "certified exhaustive FBA support set (Q) and zero Q-level TFA infeasibilities",
                "fraction_of_FBA_supports_retained_bounds": [round(len(pool) / n_fba, 4), 1.0]},
        }
    json.dump(ident, open(out / "identity_comparisons.json", "w"), indent=1)

    # ------------------------------------------------------------------ stuck-query diagnosis
    inflight_path = out / "inflight_queries.json"
    inflight = json.load(open(inflight_path)) if inflight_path.exists() else {}
    diag = []
    for r in rows:
        if r["state"] != "timeout":
            continue
        rid = r["run_id"]
        E = ev[rid]
        comp = next((e for e in E if e["event"] == "compiled"), {})
        dq = [e for e in E if e["event"] == "discovery_query"]
        fq = [e for e in E if e["event"] == "filter_query"]
        last = E[-1]
        d = {"run_id": rid, "arm": r["arm"], "C": r["ceiling_C"], "seed": r["seed"],
             "wall_sec_driver": round(r["wall_sec_driver"], 2), "runner_finished": r["runner_finished"],
             "killed_by_group_deadline": r["killed_by_group_deadline"],
             "base_query_sha256": comp.get("base_query_sha256"), "base_assertions": comp.get("assertions"),
             "engine": ENGINE, "last_event": last["event"], "last_event_t": last["t"]}
        sat_times = [e["native_sec"] for e in dq if e.get("status") == "sat"]
        d["prior_discovery_query_times"] = qstats(sat_times)
        unk = [e for e in dq if e.get("status") == "unknown"]
        if r["arm"] in ("C", "D"):
            stage = "enumerate_tfa (discovery query with all exact-pattern cuts so far)" if r["arm"] == "C" else \
                "census expansion (is any unseen counted reaction active?)"
            n_prior = len(dq) - len(unk)
            if unk:
                q = unk[-1]
                d.update({"class": "single long discovery query; z3 returned unknown (canceled) at the runner deadline",
                          "inflight_query_index": q["n"], "inflight_start_t": round(q["t"] - q["native_sec"], 3),
                          "inflight_sec": round(q["native_sec"], 2), "inflight_sec_is_lower_bound": True,
                          "reason_unknown": q.get("reason_unknown"), "unseen_size": q.get("unseen_size")})
            else:
                d.update({"class": "single long discovery query; runner killed by the group deadline while z3 ran",
                          "inflight_query_index": n_prior + 1, "inflight_start_t": round(last["t"], 3),
                          "inflight_sec": round(r["wall_sec_driver"] - last["t"], 2),
                          "inflight_sec_is_lower_bound": True,
                          "inflight_sec_note": "driver wall minus last event t; includes <= 2 s SIGTERM grace"})
                if r["arm"] == "D":
                    known = set()
                    for e in E:
                        if e["event"] == "union_expansion":
                            known |= set(e["members"])
                    d["unseen_size"] = N_COUNTED - len(known)
            d["stage"] = stage
            d["n_cuts_or_guards"] = n_prior
            d["fraction_of_budget_in_flight"] = round(d["inflight_sec"] / 1800.0, 3)
            d["prior_queries_total_sec"] = d["prior_discovery_query_times"]["sum_sec"] if sat_times else 0.0
            info = inflight.get(rid)
            if info:
                d["inflight_query"] = info
            # Post-hoc: is the in-flight question satisfiable? W-level TFA supports from other runs
            # (|S| <= C, pooled) that satisfy it are exact witnesses that it is.
            pool = pooled[r["ceiling_C"]]
            if r["arm"] == "C":
                blocked = {frozenset(e["members"]) for e in E if e["event"] == "support"}
                sat_by = [s for s in pool if s not in blocked]
                d["post_hoc_satisfiability"] = {
                    "n_W_supports_elsewhere_outside_all_cuts": len(sat_by),
                    "satisfiable_by_W_evidence": bool(sat_by),
                    "note": "W-level TFA supports from B/D/other C runs not blocked by this run's cuts; each is an "
                            "exact point answering the in-flight query"}
            else:
                known = set()
                for e in E:
                    if e["event"] == "union_expansion":
                        known |= set(e["members"])
                sat_by = [s for s in pool if s - known]
                d["post_hoc_satisfiability"] = {
                    "n_W_supports_elsewhere_with_an_unseen_reaction": len(sat_by),
                    "unseen_reactions_witnessed_elsewhere": sorted(set().union(*sat_by) - known) if sat_by else [],
                    "satisfiable_by_W_evidence": bool(sat_by),
                    "note": "W-level TFA supports from other runs containing a reaction unseen by this run"}
            sm = samples(runs, rid)
            d["samples_during_inflight"] = window(sm, d["inflight_start_t"])
        elif r["arm"] == "B":
            ext = [e["native_sec"] for e in fq if e["path"] == "extension" and e.get("native_sec") is not None]
            exi = [e.get("process_wall_sec") for e in fq if e["path"] == "existential"]
            exi_native = [e.get("native_sec") for e in fq if e["path"] == "existential"]
            spec_b = [e.get("spec_build_sec") for e in fq if e.get("spec_build_sec") is not None]
            d.update({"stage_times": {"extension_native": qstats(ext), "existential_worker_wall": qstats(exi),
                                      "existential_native": qstats(exi_native), "fixed_pattern_spec_build": qstats(spec_b)}})
            filt = [e for e in E if e["event"] == "filter"]
            if any(e["event"] == "filter_not_started" for e in E):
                d["class"] = "budget consumed by FBA enumeration (no single stuck query); filter not started"
                d["n_fba_supports_enumerated"] = len([e for e in E if e["event"] == "support"])
                d["last_discovery_query_sec"] = round(dq[-1]["native_sec"], 4) if dq else None
            else:
                t_enum = next((e["t"] for e in E if e["event"] == "enumeration_complete"), None)
                fil_t = [e["t"] for e in filt if e.get("result") in ("feasible", "z3_unsat_single_engine")]
                d["class"] = ("filter loop reached the deadline (no query was cut off by the kill; "
                              "per-support cost accumulated)")
                d["t_fba_enumeration_certified"] = t_enum
                d["n_supports_filtered"] = len(fil_t)
                d["n_supports_not_filtered"] = sum(1 for e in filt if e.get("result") == "unresolved")
                d["per_support_filter_sec_mean"] = round((max(fil_t) - t_enum) / len(fil_t), 3) if fil_t else None
                d["pending_negatives_never_qualified"] = sum(1 for e in E if e["event"] == "filter_qualification")
                if any(e.get("status") == "unknown" for e in fq):
                    u = [e for e in fq if e.get("status") == "unknown"][0]
                    d["unknown_extension_query"] = {"native_sec": u["native_sec"], "query_sha256": u["query_sha256"],
                                                    "note": "returned unknown at the deadline; existential step not started"}
        else:  # A at C = 39
            d["class"] = "budget consumed by FBA enumeration volume (no single stuck query)"
            d["n_supports_enumerated"] = len([e for e in E if e["event"] == "support"])
            d["last_discovery_query_sec"] = round(dq[-1]["native_sec"], 4) if dq else None
        diag.append(d)
    json.dump(diag, open(out / "stuck_queries.json", "w"), indent=1)
    flat = []
    for d in diag:
        f = {k: v for k, v in d.items() if not isinstance(v, (dict, list))}
        p = d.get("prior_discovery_query_times") or {}
        f.update({"prior_q_n": p.get("n"), "prior_q_median_sec": p.get("median_sec"), "prior_q_max_sec": p.get("max_sec"),
                  "prior_q_sum_sec": p.get("sum_sec")})
        iq = d.get("inflight_query") or {}
        for k in ("standalone_spec_sha256", "n_assertions", "n_real_vars", "n_bool_vars", "n_blocked_supports",
                  "unseen_size"):
            if k in iq:
                f["inflight_" + k] = iq[k]
        w = d.get("samples_during_inflight") or {}
        f.update({"inflight_cpu_per_wall": w.get("cpu_sec_per_wall_sec"), "inflight_rss_start_mib": w.get("group_rss_mib_at_start"),
                  "inflight_rss_end_mib": w.get("group_rss_mib_at_end"), "inflight_load1_mean": w.get("load1_mean")})
        flat.append(f)
    write_csv(out / "stuck_queries.csv", flat)

    # ------------------------------------------------------------------ costs (long form)
    comps = ["construction", "discovery_solving", "filter_solving", "witness_validation", "qualification_solving",
             "proof_production_export", "independent_checking", "unattributed_harness"]
    long = []
    for r in rows:
        if r["state"] == "not_started":
            continue
        for c in comps:
            if r.get(f"{c}_wall_sec") is None:
                continue
            long.append({"run_id": r["run_id"], "arm": r["arm"], "C": r["ceiling_C"], "seed": r["seed"],
                         "state": r["state"], "component": c, "wall_sec": r[f"{c}_wall_sec"],
                         "cpu_sec": r.get(f"{c}_cpu_sec"),
                         "censored_lower_bound": r["state"] == "timeout",
                         "reconstructed_after_kill": r.get("costs_reconstructed_lower_bounds")})
    write_csv(out / "costs_long.csv", long)
    ratios = []
    for C in (36, 37):
        e_, a_ = byid[f"C{C}_s0_E"], byid[f"C{C}_s0_A"]
        ratios.append({"C": C, "seed": 0, "endpoint": "complete FBA reaction union (A: Q exhaustion of supports; E: W+Q residual)",
                       "E_t_union_complete_sec": e_["t_union_complete"], "A_t_union_complete_sec": a_["t_union_complete"],
                       "E_wall_sec": e_["wall_sec_driver"], "A_wall_sec": a_["wall_sec_driver"],
                       "E_cpu_sec_incl_children": e_["cpu_sec_incl_children"], "A_cpu_sec_incl_children": a_["cpu_sec_incl_children"],
                       "ratio_A_over_E_wall": round(a_["wall_sec_driver"] / e_["wall_sec_driver"], 2),
                       "ratio_A_over_E_cpu": round(a_["cpu_sec_incl_children"] / e_["cpu_sec_incl_children"], 2)})
    a1 = byid["C36_s1_A"]
    ratios.append({"C": 36, "seed": 1, "endpoint": "A only (E seed 1 not started)", "A_wall_sec": a1["wall_sec_driver"],
                   "A_t_union_complete_sec": a1["t_union_complete"], "A_cpu_sec_incl_children": a1["cpu_sec_incl_children"]})
    json.dump({"comparable_pairs": ratios,
               "note": "Only E vs A at C = 36 and 37 (seed 0) reach the same endpoint (complete FBA union) at matching "
                       "certified evidence (exact witnesses + Ethos-checked negative). No TFA endpoint was completed by "
                       "any arm, so no TFA timing ratio exists. n = 1 per cell."},
              open(out / "timing_ratios.json", "w"), indent=1)

    # ------------------------------------------------------------------ biochemistry from witnesses
    bio = {"note": "Support-level markers. O2t in S means oxygen enters the cytosol (aerobic support); "
                   "H2Ot sign is taken from the saved exact witness (+ = water uptake h2o_e -> h2o_c).",
           "by_source": {}}

    def wit(rid, role_prefix):
        p = runs / rid / "witnesses.jsonl"
        for w in jl(p):
            if w.get("role", "").startswith(role_prefix):
                yield w

    from fractions import Fraction

    def classify(ws, label):
        cnt = {"n": 0, "aerobic_O2t": 0, "no_O2t": 0, "H2Ot_active": 0, "H2Ot_positive_uptake": 0,
               "H2Ot_negative_export": 0, "aerobic_with_H2Ot_export": 0, "aerobic_without_H2Ot": 0,
               "aerobic_with_H2Ot_uptake": 0, "PFL_active": 0, "sizes": {}}
        for w in ws:
            m = set(w["members"])
            pt = w["point"]
            cnt["n"] += 1
            cnt["sizes"][str(len(m))] = cnt["sizes"].get(str(len(m)), 0) + 1
            aer = "O2t" in m
            cnt["aerobic_O2t" if aer else "no_O2t"] += 1
            cnt["PFL_active"] += "PFL" in m
            h = Fraction(pt.get("H2Ot", "0"))
            if h != 0:
                cnt["H2Ot_active"] += 1
                if h > 0:
                    cnt["H2Ot_positive_uptake"] += 1
                    cnt["aerobic_with_H2Ot_uptake"] += aer
                else:
                    cnt["H2Ot_negative_export"] += 1
                    cnt["aerobic_with_H2Ot_export"] += aer
            elif aer:
                cnt["aerobic_without_H2Ot"] += 1
        bio["by_source"][label] = cnt

    classify(wit("C36_s0_A", "enumerate_fba"), "FBA supports, A C=36 seed 0 (complete, 508)")
    classify(wit("C37_s0_A", "enumerate_fba"), "FBA supports, A C=37 seed 0 (complete, 3208)")
    for C in (36, 37):
        classify(wit(f"C{C}_s0_B", "B_filter"), f"TFA W witnesses, B filter C={C}")
    for C in (36, 37, 39):
        classify(wit(f"C{C}_s0_C", "enumerate_tfa"), f"TFA W witnesses, C C={C}")
    for rid in ("C36_s0_D", "C36_s1_D", "C37_s0_D", "C39_s0_D"):
        classify(wit(rid, "census"), f"TFA W witnesses, D {rid}")
    # B's single-engine z3 UNSAT supports at C = 36/37, classified by B's own FBA witness of that support
    for C in (36, 37):
        rid = f"C{C}_s0_B"
        unsat = {sid(e["members"]) for e in ev[rid] if e["event"] == "filter" and e.get("result") == "z3_unsat_single_engine"}
        feas = {sid(e["members"]) for e in ev[rid] if e["event"] == "filter" and e.get("result") == "feasible"}
        fba_w = {sid(w["members"]): w for w in wit(rid, "B_enumerate_fba")}
        classify((fba_w[s] for s in sorted(unsat)), f"B C={C}: FBA witnesses of supports with z3 single-engine UNSAT (level U)")
        classify((fba_w[s] for s in sorted(feas)), f"B C={C}: FBA witnesses of supports later W-feasible under TFA")
        # support-identity markers independent of witness direction
        def frac(ids, key):
            return sum(1 for s in ids if key in s.split("+"))
        bio["by_source"][f"B C={C}: support markers"] = {
            "z3_unsat_n": len(unsat), "z3_unsat_with_O2t": frac(unsat, "O2t"), "z3_unsat_with_H2Ot": frac(unsat, "H2Ot"),
            "feasible_n": len(feas), "feasible_with_O2t": frac(feas, "O2t"), "feasible_with_H2Ot": frac(feas, "H2Ot")}
    # archived exclusions (not from this campaign)
    pooled37 = set(ident["tfa"]["37"]["post_hoc_pooled"]["inner_union"])
    bio["archived_exclusions"] = {
        "reactions": ["FRD7", "FUM", "SUCDi"],
        "source": "results/census/union_thermo/README.md and reaction_comparison.tsv (core_glucose_all, C = 37); "
                  "results/census/participation_study/validation_scip_core_tfa.json (SCIP 'infeasible' per target)",
        "evidence_level_under_this_protocol": "N (floating-point Gurobi / SCIP statuses, activity floor 1e-5, "
                                              "not 1e-6; no Ethos-checked proof); not a certified exclusion here",
        "in_FBA_union_C37_here": {r: r in fba_union[37] for r in ("FRD7", "FUM", "SUCDi")},
        "in_post_hoc_pooled_TFA_inner_C37_here": {r: r in pooled37 for r in ("FRD7", "FUM", "SUCDi")},
        "in_FBA_union_C36_here": {r: r in fba_union[36] for r in ("FRD7", "FUM", "SUCDi")},
        "in_FBA_union_C39_here": {r: r in fba_union[39] for r in ("FRD7", "FUM", "SUCDi")},
    }
    json.dump(bio, open(out / "biochemistry.json", "w"), indent=1)

    # ------------------------------------------------------------------ machine load
    lrows = []
    for r in rows:
        if r["state"] == "not_started":
            continue
        sm = samples(runs, r["run_id"])
        loads = [x["load1"] for x in sm]
        lrows.append({"run_id": r["run_id"], "n_samples": len(sm), "load1_mean": round(st.mean(loads), 3),
                      "load1_median": st.median(loads), "load1_max": max(loads),
                      "fraction_samples_load1_above_2": round(sum(1 for x in loads if x > 2) / len(loads), 4),
                      "group_rss_mib_max": max(x["group_rss_mib"] for x in sm),
                      "n_processes_max": max(x["n_processes"] for x in sm)})
    write_csv(out / "machine_load.csv", lrows)
    print("wrote", sorted(p.name for p in out.iterdir() if p.suffix in (".csv", ".json")))
