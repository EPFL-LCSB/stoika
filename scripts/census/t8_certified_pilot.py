#!/usr/bin/env python
"""The certified on/off control, on the biological cases, plus two diagnostics.

Three things the chapter needs and the 2026-09-14 replay could not supply,
because every arm it recorded ran at ``certified=False``.

**The control.**  ``certified`` selects the superset pipeline's residual
certification pass.  At ``False`` the residual is REPORTED unresolved rather
than excluded, which is why five of six superset arms delivered ``A+ = J`` in
all 21 runs each with zero exclusions between them.  That is an API reporting
policy, not a statement about what those algorithms could prove -- and the only
way to tell the two apart is to run the pass.  Every arm here runs at both
settings on the same case, the same seed and the same shared Stage-1-3 context,
so the pair differs in exactly one thing.

**The family enumerator, on a biological case.**  The matched fixtures
calibrate the SHAPE of the cost; this says whether the arm runs at all on a
real model, and what proving exhaustion costs there.

**Two diagnostics, each on the case that exhibits it.**

``topology_grouping``  ``preprocess_for_enumeration`` collapses flux-coupled
    components into one pool slot, after which the master minimises the number
    of coupled GROUPS rather than of counted COMPONENTS.  On fixture F2 the
    size-1 support ``{a}`` then ties with the size-2 support ``{b,c}`` and the
    merged answer establishes two of three components falsely.  Run against the
    same arm with the flag off, on the same fixture, so the difference is the
    flag.

``dense_phi_cut``  the legacy dense flip-forcing cut "can let MILP presolve
    certify a false infeasibility and silently under-count the support at
    biological flux scales" (``strategy_runners.py``).  ``sparse_phi=False``
    against ``True``, on the biological cases, where the flux scale is the one
    the warning names.

Neither diagnostic is publication-eligible as a method.  Both are eligible as
documented negative results, which is what they are run for.

    python scripts/census/t8_certified_pilot.py --plan
    python scripts/census/t8_certified_pilot.py --run
"""

from __future__ import annotations

import argparse
import json
import logging
import os
from pathlib import Path
import sys
import time

REPO = Path(__file__).resolve().parents[2]


def census_folder(name):
    """The folder under results/census/ of a phase named as the records name it
    (recorded_names.json); any other name is returned unchanged."""
    import json
    import os
    spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'recorded_names.json')
    with open(spec, encoding="utf-8") as handle:
        return json.load(handle)["folders"].get(name, name)

sys.path.insert(0, str(REPO / "scripts" / "census"))

from census_fixtures import BY_NAME  # noqa: E402
from census_ledger import CensusLedger  # noqa: E402

CFG = REPO / "configs" / "census" / "first_figures"
REF = REPO / "results" / "census" / "first_figures" / "exact_reference"
PHASE_ID = "census_pilot_20260925"
RES = REPO / "results" / "census" / census_folder(PHASE_ID)
DOC = REPO / "results" / "census" / census_folder(PHASE_ID)
LEDGER = RES / "phase_ledger.jsonl"
CALL_CAP, WALL_CAP = 3_000, 4 * 3600

PER_SOLVE_SEC = 120.0
FIXTURE_SOLVE_SEC = 30.0
CONDITIONING = 8

#: The superset arms the control applies to.  ``per_reaction_scan`` is absent:
#: it is quarantined, and it is self-certifying anyway, so the flag is not its
#: control.
CERTIFIED_ARMS = (
    "superset.expansion",
    "superset.max_coverage",
    "superset.maxflip",
    "superset.convergence_kbest",
    "superset.exhaustive_enumeration",
)
#: One partition producer, as the reference an exclusion can be checked against.
PARTITION_ARM = "backbone.probing.two_pass"
FAMILY_ARM = "census.family_enumeration"

#: The arm that EXHIBITS the topology-grouping failure.  Not the one above:
#: `topology_preprocessing_changes_the_family.md` measured four entries
#: returning A- = {a,b,c} on F2 -- backbone.maxflip, backbone.maxflip.concurrent4
#: and the two hybrids -- and says in terms that "both backbone.probing.*
#: configurations" return the correct A- = {a}.  Running the diagnostic on
#: probing would have produced a clean pair and no diagnostic, which is what
#: the first attempt here did.
TOPOLOGY_DIAGNOSTIC_ARM = "backbone.maxflip"

BIOLOGICAL = ("iJN1462_uptake_only", "iJN1462_carbon_uptake_only")

log = logging.getLogger("census.t8")


# ---------------------------------------------------------------------------
def truth() -> dict[str, dict]:
    """The exact references, which are what an exclusion is judged against."""
    out: dict[str, dict] = {}
    for name, cid in (("ijn1462_subset_reference.json", "iJN1462_uptake_only"),
                      ("ijn1462_carbon_subset_reference.json",
                       "iJN1462_carbon_uptake_only")):
        sr = json.loads((REF / name).read_text())["variants"]["uptake_only"]
        out[cid] = {"k_star": sr["k_star"], "union": sr["union"],
                    "family": sr["family"], "family_size": sr["family_size"]}
    ctl = json.loads((REF / "exact_controls.json").read_text())
    for f in ctl["fixtures"]:
        sr = f["subset_reference"]
        out[f["fixture"]] = {"k_star": sr["k_star"], "union": sr["union"],
                             "family": sr["family"],
                             "family_size": sr["family_size"]}
    return out


def build_biological(case_id: str):
    """The frozen case, applied exactly as the replay applied it."""
    import cobra

    from census_engine_adapter import cobra_case_to_thermo_model

    if case_id == "iJN1462_carbon_uptake_only":
        man = json.loads((CFG / "case_manifest_carbon.json").read_text())
        from run_carbon_source_case import build_case as _build_carbon

        cm = cobra.io.read_sbml_model(
            str(REPO / "data" / "census" / "working" / "iJN1462.working.xml"))
        counted = man["counted_universe"]
        req = (man["requirement"]["reaction"],
               man["requirement"]["lower_bound"])
        case = _build_carbon(cm, counted, req[1], req[0],
                             man["closed_undeclared_open_exchanges"], True)
        for rid, (_st, lb, ub) in case.reactions.items():
            r = cm.reactions.get_by_id(rid)
            r.lower_bound, r.upper_bound = lb, ub
    else:
        man = json.loads((CFG / "case_manifest.json").read_text())
        cm = cobra.io.read_sbml_model(str(REPO / man["model"]["working_file"]))
        counted = man["counted_universe"]
        req = (man["requirement"]["reaction"],
               man["requirement"]["lower_bound"])
    return cobra_case_to_thermo_model(cm, counted, req, uptake_only=True), counted


def plan(tr: dict) -> dict:
    """The arms, and what each reserves, before anything is launched."""
    arms: list[dict] = []
    for case_id in BIOLOGICAL:
        n = 12  # both biological cases count twelve exchanges
        for mid in CERTIFIED_ARMS:
            for cert in (False, True):
                arms.append({"block": "certified_control", "case_id": case_id,
                             "method_id": mid, "certified": cert,
                             "call_block": 2 * n + CONDITIONING,
                             "budget_rule": "2*|J| + 8"})
        arms.append({"block": "certified_control", "case_id": case_id,
                     "method_id": PARTITION_ARM, "certified": None,
                     "call_block": 2 * n + CONDITIONING,
                     "budget_rule": "2*|J| + 8"})
        fsize = tr[case_id]["family_size"]
        arms.append({"block": "family_on_biology", "case_id": case_id,
                     "method_id": FAMILY_ARM, "certified": None,
                     "family_size": fsize,
                     "call_block": fsize + 1 + CONDITIONING,
                     "budget_rule": "|F_min| + 1 + 8"})
        for sparse in (True, False):
            arms.append({"block": "diag_dense_phi_cut", "case_id": case_id,
                         "method_id": "superset.maxflip", "certified": False,
                         "sparse_phi": sparse,
                         "call_block": 2 * n + CONDITIONING,
                         "budget_rule": "2*|J| + 8"})
    for mid in (TOPOLOGY_DIAGNOSTIC_ARM, PARTITION_ARM):
        for grouping in (False, True):
            arms.append({"block": "diag_topology_grouping",
                         "case_id": "f2_minimum_vs_inclusion_minimal",
                         "method_id": mid, "certified": None,
                         "topology_grouping": grouping,
                         "call_block": 2 * 3 + CONDITIONING,
                         "budget_rule": "2*|J| + 8"})
    return {
        "phase_id": PHASE_ID,
        "n_arms": len(arms),
        "max_calls": sum(a["call_block"] for a in arms),
        "call_cap": CALL_CAP,
        "arms": arms,
        "what_it_settles": (
            "whether the superset arms' A+ = J is a reporting policy or a "
            "limit of the algorithms; what a family enumeration costs on a "
            "real model; and two named failure modes, each on the case that "
            "exhibits it."),
    }


# ---------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--plan", action="store_true")
    g.add_argument("--run", action="store_true")
    ap.add_argument("--blocks", nargs="*", default=None,
                    help="certified_control family_on_biology "
                         "diag_dense_phi_cut diag_topology_grouping")
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)-7s %(message)s")

    tr = truth()
    p = plan(tr)
    if a.blocks:
        p["arms"] = [x for x in p["arms"] if x["block"] in a.blocks]
        p["n_arms"] = len(p["arms"])
        p["max_calls"] = sum(x["call_block"] for x in p["arms"])
    DOC.mkdir(parents=True, exist_ok=True)
    (DOC / "t8_plan.json").write_text(json.dumps(p, indent=2) + "\n")

    print(f"phase {PHASE_ID} | {p['n_arms']} arms | {p['max_calls']} native "
          f"calls maximum (cap {CALL_CAP})")
    hdr = f"{'block':24s} {'case':30s} {'method':34s} {'cert':>5s} {'blk':>4s}"
    print(hdr)
    print("-" * len(hdr))
    for x in p["arms"]:
        extra = ""
        if "sparse_phi" in x:
            extra = f"  sparse_phi={x['sparse_phi']}"
        if "topology_grouping" in x:
            extra = f"  topology_grouping={x['topology_grouping']}"
        print(f"{x['block']:24s} {x['case_id']:30s} {x['method_id']:34s} "
              f"{str(x['certified']):>5s} {x['call_block']:>4d}{extra}")
    print("\nwrote", (DOC / "t8_plan.json").relative_to(REPO))
    if a.plan:
        print("\nPLAN ONLY. No solver was started.")
        return 0

    # ------------------------------------------------------------- execution
    from census_engine_adapter import (
        FAMILY_A, SolveTrace, build_shared_context, cobra_case_to_thermo_model,
        fixture_to_thermo_model, make_solver_config, run_family_a, run_family_b,
    )
    from census_family_enumerator import attempts_needed_for_proof, enumerate_family
    from census_reference import check_bounds
    from census_resources import classify, parse_arm_log, read_trace

    assert cobra_case_to_thermo_model is not None  # used via build_biological

    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[var] = "1"

    RES.mkdir(parents=True, exist_ok=True)
    led = CensusLedger.open(LEDGER, phase_id=PHASE_ID, call_cap=CALL_CAP,
                            wall_cap_sec=WALL_CAP)
    rows: list[dict] = []
    models: dict[str, tuple] = {}
    t0 = time.time()
    try:
        for x in p["arms"]:
            cid, mid = x["case_id"], x["method_id"]
            if not led.block_headroom(x["call_block"] + CONDITIONING):
                log.error("budget headroom exhausted before %s/%s", cid, mid)
                break
            if cid not in models:
                if cid in BIOLOGICAL:
                    models[cid] = build_biological(cid)
                else:
                    fx = BY_NAME[cid]
                    models[cid] = (fixture_to_thermo_model(fx),
                                   list(fx.counted))
            tm, counted = models[cid]
            budget = (PER_SOLVE_SEC if cid in BIOLOGICAL else FIXTURE_SOLVE_SEC)
            tag = (f"{x['block']}__{cid}__{mid}"
                   f"__cert{x['certified']}"
                   f"__sp{x.get('sparse_phi', '')}"
                   f"__tg{x.get('topology_grouping', '')}")
            root = RES / "_solve_traces" / tag

            # ---- the family enumerator -------------------------------------
            if mid == FAMILY_ARM:
                need = attempts_needed_for_proof(int(x["family_size"]))
                blk = led.reserve_block(x["call_block"], stage=f"t8:{cid}",
                                        kind="milp",
                                        detail={"method": mid,
                                                "attempts_requested": need})
                cfg = make_solver_config(budget, seed=0)
                with SolveTrace(root, mid):
                    fam = enumerate_family(
                        tm, counted, case_id=cid, solver_config=cfg,
                        max_attempts=need,
                        expected_family_size=int(x["family_size"]))
                t = read_trace(root / mid)
                led.settle_block(blk, event_ids=t["event_ids"])
                v = check_bounds(fam.a_minus, fam.a_plus,
                                 tr[cid]["union"]).to_json()
                ref_family = {frozenset(f) for f in tr[cid]["family"]}
                rows.append({
                    **x, "state": fam.state,
                    "n_a_minus": len(fam.a_minus), "n_a_plus": len(fam.a_plus),
                    "n_supports": len(fam.supports),
                    "family_closed": fam.family_complete,
                    "completeness_state": fam.completeness_state,
                    "completeness_reason": fam.completeness_reason,
                    "terminal_state": fam.terminal_state,
                    "engine_last_status": fam.engine_last_status,
                    "proof_resolve": fam.proof_resolve,
                    "defects": fam.defects,
                    "k_star": fam.k_star,
                    "k_star_reference": tr[cid]["k_star"],
                    "family_exact": ({frozenset(sp.members)
                                      for sp in fam.supports} == ref_family),
                    "supports_all_in_reference": all(
                        frozenset(sp.members) in ref_family
                        for sp in fam.supports),
                    "verdict": v, "n_solves": t["n_solves"],
                    "solver_seconds": t["solver_seconds"],
                    "wall_sec": round(fam.wall_sec, 3),
                    "resource_evidence": classify(
                        t, parse_arm_log(root / f"{mid}.log"),
                        "serial_one_thread", requested_threads=1),
                })
                log.info("%-30s %-24s: %d solves, %.1fs, supports %d/%d, "
                         "engine %s -> %s", cid, "family_enumeration",
                         t["n_solves"], fam.wall_sec, len(fam.supports),
                         x["family_size"], fam.engine_last_status,
                         fam.completeness_state)
                continue

            # ---- the superset and backbone arms ----------------------------
            ctx = None
            if mid in FAMILY_A:
                cblk = led.reserve_block(CONDITIONING,
                                         stage=f"t8_conditioning:{cid}",
                                         kind="milp", detail={"method": mid})
                ctx, _c, _ = build_shared_context(
                    tm, counted, time_limit_sec=budget, gap=float("inf"),
                    trace_root=root, seed=0)
                led.settle_block(
                    cblk,
                    event_ids=read_trace(root / "shared_context")["event_ids"])
            blk = led.reserve_block(x["call_block"], stage=f"t8:{cid}",
                                    kind="milp",
                                    detail={"method": mid,
                                            "certified": x["certified"]})
            if ctx is not None:
                res = run_family_a(mid, tm, ctx, counted, cid,
                                   budget_sec=budget, trace_root=root, seed=0,
                                   certified=bool(x["certified"]),
                                   sparse_phi=bool(x.get("sparse_phi", True)))
            else:
                res = run_family_b(mid, tm, counted, cid, budget_sec=budget,
                                   trace_root=root, seed=0,
                                   topology_grouping=bool(
                                       x.get("topology_grouping", False)))
            t = read_trace(root / mid)
            led.settle_block(blk, event_ids=t["event_ids"])
            v = check_bounds(res.a_minus, res.a_plus, tr[cid]["union"]).to_json()
            rows.append({
                **x, "state": res.state, "why": res.why,
                "n_a_minus": len(res.a_minus), "n_a_plus": len(res.a_plus),
                "n_d_union": len(set(res.a_plus) - set(res.a_minus)),
                "n_excluded": len(res.excluded),
                "a_plus_is_everything": len(res.a_plus) == len(counted),
                "n_supports": len(res.supports),
                "family_closed": res.family_closed,
                "union_closed": res.union_closed,
                "terminal_state": res.terminal_state,
                "k_star": res.k_star, "k_star_reference": tr[cid]["k_star"],
                "false_established": v["false_established_members"],
                "verdict": v, "n_solves": t["n_solves"],
                "solver_seconds": t["solver_seconds"],
                "wall_sec": round(res.wall_sec, 3),
                "native_stats": {k: val for k, val in
                                 (res.native_stats or {}).items()
                                 if k != "extras"},
                "resource_evidence": classify(
                    t, parse_arm_log(root / f"{mid}.log"),
                    "serial_one_thread", requested_threads=1),
            })
            log.info("%-30s %-34s cert=%-5s: %d solves, %.1fs, A-=%d A+=%d "
                     "excl=%d%s", cid, mid, str(x["certified"]),
                     t["n_solves"], res.wall_sec, len(res.a_minus),
                     len(res.a_plus), len(res.excluded),
                     "  FALSE ESTABLISHMENT" if v["false_established_members"]
                     else "")
    finally:
        summary = led.summary()
        led.close(note="t8_certified_pilot")

    payload = {"phase_id": PHASE_ID, "plan": p, "rows": rows,
               "wall_sec": round(time.time() - t0, 2),
               "ledger_summary": summary,
               "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ",
                                              time.gmtime())}
    (DOC / "t8_certified_pilot.json").write_text(
        json.dumps(payload, indent=2, default=str) + "\n")
    log.info("wrote %s", (DOC / "t8_certified_pilot.json").relative_to(REPO))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
