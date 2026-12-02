"""Post-hoc analysis of the main FBA/TFA benchmark campaign (spec sections 7-9).

Reads only campaign outputs (main/DONE.json, main/attempt_ledger.jsonl, main/runs/*/
{final.json, events.jsonl, calls.jsonl, samples.json, witnesses.jsonl}) and writes
machine-readable tables into analysis/ of --out-dir. It never writes into main/ or pilot/.

Run from the repository root:  python scripts/census/benchmark/analysis/analyse_campaign.py [--data-root DIR] [--out-dir DIR]
"""
from __future__ import annotations

import json
import statistics as st

import _paths  # noqa: E402  (--data-root, --out-dir: see _paths.py)

HERE = _paths.OUT / "analysis"      # products (the original wrote next to itself)
EXP = _paths.EXP
MAIN = EXP / "main"
RUNS = MAIN / "runs"
N_COUNTED = 75

COST_KEYS = [
    "construction", "discovery_solving", "filter_solving", "witness_validation",
    "qualification_solving", "proof_production_export", "independent_checking", "unattributed_harness",
]


def jl(path):
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line:
                yield json.loads(line)


def load(path):
    with open(path) as fh:
        return json.load(fh)


def qstats(values):
    v = [x for x in values if x is not None]
    if not v:
        return None
    v.sort()
    return {"n": len(v), "sum": sum(v), "median": st.median(v), "p90": v[min(len(v) - 1, int(0.9 * len(v)))],
            "max": v[-1], "min": v[0]}


def ledger_times():
    out = {}
    for e in jl(MAIN / "attempt_ledger.jsonl"):
        rid = e.get("run_id")
        if not rid:
            continue
        rec = out.setdefault(rid, {})
        if e["event"] == "run_started":
            rec["start_utc"] = e["utc"]
            rec["pgid"] = e.get("pgid")
        elif e["event"] == "run_finished":
            rec["end_utc"] = e["utc"]
        elif e["event"] == "run_not_started":
            rec["not_started_reason"] = e.get("reason")
            rec["remaining_global_s_at_skip"] = e.get("remaining_global_s")
            rec["skip_utc"] = e["utc"]
    return out


def run_events(rid):
    p = RUNS / rid / "events.jsonl"
    return list(jl(p)) if p.exists() else []


def samples_info(rid, t_from=None):
    p = RUNS / rid / "samples.json"
    if not p.exists():
        return None
    s = load(p)
    cols = s["columns"]
    rows = [dict(zip(cols, r)) for r in s["rows"]]
    loads = [r["load1"] for r in rows]
    info = {"n_samples": len(rows), "load1_mean": st.mean(loads), "load1_max": max(loads),
            "load1_min": min(loads), "rss_mib_max": max(r["group_rss_mib"] for r in rows),
            "t_last_sample": rows[-1]["t_sec"]}
    if t_from is not None:
        after = [r for r in rows if r["t_sec"] >= t_from]
        before = [r for r in rows if r["t_sec"] <= t_from]
        if after and before:
            a, b = before[-1], after[-1]
            dt = b["t_sec"] - a["t_sec"]
            info["inflight_window"] = {
                "t_start_sample": a["t_sec"], "t_end_sample": b["t_sec"],
                "group_cpu_sec_start": a["group_cpu_sec"], "group_cpu_sec_end": b["group_cpu_sec"],
                "cpu_per_wall": (b["group_cpu_sec"] - a["group_cpu_sec"]) / dt if dt > 0 else None,
                "group_rss_mib_start": a["group_rss_mib"], "group_rss_mib_end": b["group_rss_mib"],
                "group_rss_mib_max_in_window": max(r["group_rss_mib"] for r in after),
                "n_processes_max_in_window": max(r["n_processes"] for r in after),
                "load1_mean_in_window": st.mean(r["load1"] for r in after),
            }
    return info


def support_ids_from_events(ev, stage_prefix=None):
    out = []
    for e in ev:
        if e["event"] == "support" and (stage_prefix is None or e.get("stage", "").startswith(stage_prefix)):
            out.append(frozenset(e["members"]))
    return out


def main():
    done = load(MAIN / "DONE.json")
    ledger = ledger_times()
    order = [r["run_id"] for r in done["status_table"]]
    rows, detail = [], {}
    for idx, st_row in enumerate(done["status_table"], start=1):
        rid = st_row["run_id"]
        C = int(rid[1:3])
        seed = int(rid.split("_s")[1].split("_")[0])
        arm = rid.split("_")[-1]
        row = {"order": idx, "run_id": rid, "arm": arm, "ceiling_C": C, "seed": seed, "state": st_row["state"]}
        row.update({k: ledger.get(rid, {}).get(k) for k in ("start_utc", "end_utc", "not_started_reason",
                                                           "remaining_global_s_at_skip")})
        if st_row["state"] == "not_started":
            rows.append(row)
            continue
        fin = load(RUNS / rid / "final.json")
        s, drv = fin["summary"], fin["driver"]
        ev = run_events(rid)
        cost = s.get("cost", {})
        counts = s.get("counts", {})
        row.update({
            "method": s.get("method"), "family": s.get("family"), "runner_finished": s.get("runner_finished"),
            "killed_by_group_deadline": fin.get("kill") is not None, "returncode": fin.get("returncode"),
            "deadline_reached_in_runner": s.get("deadline_reached"), "costs_reconstructed_lower_bounds":
                "cost_note" in s, "last_event_t_sec": s.get("last_event_t"),
            "wall_sec_driver": drv["wall_sec"], "cpu_sec_incl_children": drv["cpu_sec_rusage_incl_children"],
            "peak_group_rss_mib_sampled": drv["peak_group_rss_mib_sampled"],
            "ru_maxrss_mib_max_single_process": drv["ru_maxrss_mib_max_single_process"],
            "max_group_processes_sampled": drv["max_group_processes_sampled"],
            "load1_mean": drv["load1_mean"], "load1_max": drv["load1_max"], "n_load_samples": drv["n_samples"],
        })
        for k in COST_KEYS:
            row[f"{k}_wall_sec"] = cost.get(f"{k}_wall_sec")
            row[f"{k}_cpu_sec"] = cost.get(f"{k}_cpu_sec")
        for k in ("discovery_queries", "filter_queries", "qualification_queries", "solver_processes",
                  "checker_processes", "spec_builds", "proof_bytes_total"):
            row[k] = counts.get(k)
        row["rejected_witnesses"] = sum(1 for e in ev if e["event"] == "rejected_witness")
        row["duplicate_supports"] = sum(1 for e in ev if e["event"] == "duplicate_support")
        row["defects"] = len(s.get("defects") or []) + sum(1 for e in ev if e["event"] == "defect")
        row["unknown_queries"] = sum(1 for e in ev if e["event"] in ("discovery_query", "filter_query")
                                     and e.get("status") == "unknown")
        # enumeration
        enum = s.get("enumeration") or {}
        en = next(iter(enum.values()), None) if enum else None
        if en:
            row.update({"enum_stage": next(iter(enum.keys())), "enum_family": en.get("family"),
                        "enum_status": en.get("status"), "enum_complete": en.get("complete"),
                        "enum_evidence": en.get("evidence"), "support_count": en.get("support_count"),
                        "support_count_lower_bound": en.get("support_count_lower_bound"),
                        "t_enum_complete": en.get("t_complete")})
            ex = en.get("exhaustion_qualification") or {}
            row.update({"exhaustion_query_sha256": ex.get("query_sha256"), "exhaustion_label": ex.get("label"),
                        "exhaustion_ethos": ex.get("ethos"), "exhaustion_proof_bytes": ex.get("proof_bytes")})
            sizes = en.get("support_sizes") or []
            row["support_size_histogram"] = json.dumps({str(k): sizes.count(k) for k in sorted(set(sizes))})
        census = s.get("census")
        if census:
            rq = census.get("residual_qualification") or {}
            row.update({"census_status": census.get("status"), "census_expansions": census.get("n_expansions"),
                        "residual_size": len(census["residual"]) if census.get("residual") is not None else None,
                        "residual_query_sha256": rq.get("query_sha256"), "residual_label": rq.get("label"),
                        "residual_ethos": rq.get("ethos"), "residual_proof_bytes": rq.get("proof_bytes")})
        flt = s.get("filter")
        if flt is not None:
            n_single = sum(1 for e in ev if e["event"] == "filter" and e.get("result") == "z3_unsat_single_engine")
            n_not_reached = sum(1 for e in ev if e["event"] == "filter" and e.get("result") == "unresolved"
                                and str(e.get("reason", "")).startswith("deadline"))
            row.update({
                "B_filter_started": not flt.get("filter_not_started", False),
                "B_n_fba_supports": flt.get("n_fba_supports"), "B_n_feasible_W": flt.get("n_feasible_W"),
                "B_n_infeasible_Q": flt.get("n_infeasible_Q"),
                "B_n_z3_unsat_single_engine_unqualified": n_single,
                "B_n_not_filtered_deadline": n_not_reached, "B_n_unresolved_total": flt.get("n_unresolved"),
                "B_tfa_support_count_complete": flt.get("tfa_support_count_complete"),
            })
            enum_ok = row.get("enum_complete") is True
            row["B_tfa_support_count_lower"] = flt.get("n_feasible_W")
            row["B_tfa_support_count_upper"] = (flt["n_fba_supports"] - (flt.get("n_infeasible_Q") or 0)) \
                if enum_ok else None
        elif any(e["event"] == "filter_not_started" for e in ev):
            row["B_filter_started"] = False
        un = s.get("union") or {}
        row.update({"union_family": un.get("union_family"), "union_complete": un.get("complete"),
                    "union_evidence": un.get("evidence"), "confirmed_reactions": un.get("inner_size"),
                    "t_union_complete": un.get("t_complete"),
                    "unresolved_within_run": (0 if un.get("complete") else N_COUNTED - (un.get("inner_size") or 0)),
                    "outer_set_size": len(un["outer"]) if un.get("outer") else None})
        # Valid outer set from the run's own evidence (added after review round 1). B's FBA enumeration,
        # when Q-complete, bounds its TFA union by the union of its FBA supports through verified nesting,
        # although final.json says "no valid outer set beyond the trivial one". Other incomplete runs
        # have only the trivial outer set (all counted reactions).
        if un.get("complete"):
            own_outer, src = un.get("inner_size"), "own complete union"
        elif flt is not None and row.get("enum_complete") is True and row.get("enum_evidence") == "Q":
            own_outer = len({m for e in ev if e["event"] == "support" and e.get("family") == "fba" for m in e["members"]})
            src = "own Q-complete FBA enumeration (nesting)"
        else:
            own_outer, src = N_COUNTED, "trivial (all counted reactions)"
        row.update({"outer_set_own_valid_size": own_outer, "outer_set_own_source": src,
                    "unresolved_vs_own_valid_outer": own_outer - (un.get("inner_size") or 0)})
        if flt is not None:
            row["B_n_classified"] = sum(1 for e in ev if e["event"] == "filter"
                                        and e.get("result") in ("feasible", "z3_unsat_single_engine", "infeasible_Q"))
        rows.append(row)
        detail[rid] = {"events": ev, "final": fin}
    return rows, detail, done, order


if __name__ == "__main__":
    import identity_and_diagnosis as idg  # sibling module

    rows, detail, done, order = main()
    HERE.mkdir(parents=True, exist_ok=True)
    idg.run(rows, detail, done, HERE, RUNS)
