#!/usr/bin/env python
"""CENSUS stage C3 -- the short strategy screen (preliminary Figure 3).

Runs every eligible historical registry entry on the analytic controls and on
the one qualified iJN1462 case, at seed 0, on a common per-method budget, with
one solver thread and one method worker.  Four-core configurations are run in
their own labelled resource stratum and are never ranked against the serial
matrix.

    python scripts/census/run_method_pilot.py --cases fixtures ijn1462

Every arm receives a fresh method state.  Family-A arms share one immutable
Stage-1-3 context whose measured conditioning cost is reported alongside each of
them.  Family-B arms build their own master, which is part of their cost.
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "census"))
sys.path.insert(0, str(REPO / "src"))

from census_engine_adapter import (  # noqa: E402
    FAMILY_A, FAMILY_B, FAMILY_C_UNAVAILABLE, RESOURCE_STRATUM, EntryResult,
    build_shared_context, cobra_case_to_thermo_model, fixture_to_thermo_model,
    run_family_a, run_family_b,
)
from census_fixtures import ALL_FIXTURES, BY_NAME  # noqa: E402
from census_ledger import CensusLedger  # noqa: E402
from census_reference import Case, NumericalPolicy, check_bounds  # noqa: E402
from census_resources import classify, parse_arm_log, read_trace  # noqa: E402

OUT = REPO / "results" / "census" / "first_figures"
CFG = REPO / "configs" / "census" / "first_figures"
PHASE_ID = "census_soundness_replay_20260914"
LEDGER = REPO / "results" / "census" / "soundness_replay" / "phase_ledger.jsonl"
CALL_CAP, WALL_CAP = 10_000, 6 * 3600
#: pre-authorised native calls per arm and per conditioning step.  The block is
#: charged BEFORE the method runs, so the cap binds in advance; the unused
#: remainder is returned on settlement against unique per-call event ids.
CONDITIONING_BLOCK = 8
#: Calibrated from the observed maxima of this phase (28 native calls in the
#: heaviest arm, hybrid_lprefix_probe on the carbon case).  A block that is far
#: larger than any arm needs wastes headroom while it is held; an arm that
#: exceeds it is still charged for the excess and the overrun is recorded.
METHOD_BLOCK = 40
TRACE_ROOT = (REPO / "results" / "census" / "soundness_replay" / "runs" / "_solve_traces")

ALL_ENTRIES = list(FAMILY_A) + list(FAMILY_B) + list(FAMILY_C_UNAVAILABLE)

log = logging.getLogger("census.pilot")


# ---------------------------------------------------------------------------
def load_truth() -> dict[str, dict]:
    """The exact references, keyed by case id."""
    truth: dict[str, dict] = {}
    p = OUT / "exact_reference" / "exact_controls.json"
    if p.exists():
        for f in json.loads(p.read_text())["fixtures"]:
            r = f["subset_reference"]
            truth[f["fixture"]] = {
                "k_star": r["k_star"],
                "union": set(r["union"]) if r["union"] is not None else None,
                "family": [set(s) for s in r["family"]],
                "scope": r["completeness_scope"],
                "counted": f["counted"]}
    for fn, prefix in (("ijn1462_subset_reference.json", "iJN1462"),
                       ("ijn1462_carbon_subset_reference.json", "iJN1462_carbon")):
        q = OUT / "exact_reference" / fn
        if not q.exists():
            continue
        d = json.loads(q.read_text())
        for key, r in d["variants"].items():
            truth[f"{prefix}_{key}"] = {
                "k_star": r["k_star"],
                "union": set(r["union"]) if r["union"] is not None else None,
                "family": [set(s) for s in r["family"]],
                "scope": r["completeness_scope"],
                "counted": None}
    return truth


def _publication_gate(res: EntryResult, v: dict) -> dict:
    """Refuse an arm that was allowed to read a status as an absence proof.

    ``STOIKA_TRUST_PRUNED_STATUS=1`` restores the pre-2026-09-14 behaviour
    so the defect stays reproducible.  A run made under it is a labelled
    diagnostic and must never become an accepted exclusion or completeness
    claim, so the gate is on PERMISSION, not on use: an arm that merely might
    have taken an uncertified absence cannot be distinguished afterwards from
    one that did.
    """
    ns = res.native_stats or {}
    if ns.get("legacy_pruned_status_permitted"):
        v["valid"] = False
        v["publication_eligible"] = False
        v["why_invalid"] = (
            "run with STOIKA_TRUST_PRUNED_STATUS set: a pruned solver "
            "status could be accepted as an absence proof without a "
            f"certificate ({ns.get('legacy_pruned_status_acceptances_logged')} "
            "such acceptances were logged). Diagnostic only.")
    else:
        v.setdefault("publication_eligible", True)
    return v


def judge(res: EntryResult, truth: dict | None) -> dict:
    if truth is None or truth.get("union") is None:
        return _publication_gate(res, {"state": "no_exact_reference"})
    v = check_bounds(res.a_minus, res.a_plus, truth["union"]).to_json()
    v["k_star_agrees"] = (res.k_star == truth["k_star"])
    v["k_star_method"] = res.k_star
    v["k_star_reference"] = truth["k_star"]
    if res.supports:
        fam = {frozenset(s) for s in truth["family"]}
        got = {frozenset(s) for s in res.supports}
        v["supports_all_in_reference_family"] = got <= fam
        v["supports_found"] = len(got)
        v["reference_family_size"] = len(fam)
        v["supports_missing"] = len(fam - got)
        # A support that is not in the reference family is a FALSE MEMBER: the
        # arm has established something the exact reference proves is not a
        # minimum-cardinality support.  The 2026-09-14 replay recorded this on
        # nine arms and accepted them anyway, because `check_bounds` only looks
        # at A- and A+.  It is a harder failure than a loose bound and it
        # invalidates the arm.
        if not v["supports_all_in_reference_family"]:
            bad = sorted(sorted(s) for s in (got - fam))
            v["valid"] = False
            v["why_invalid"] = (
                f"{len(got - fam)} of {len(got)} reported supports are not "
                f"members of the reference family F_min: {bad[:3]}")
    return _publication_gate(res, v)


# ---------------------------------------------------------------------------
def run_case(case_id: str, tm, counted: list[str], truth: dict | None,
             led: CensusLedger, *, budget_sec: float, gap: float,
             entries: list[str], seed: int, profile: str = "common",
             topology_grouping: bool = False) -> dict:
    rec: dict = {"case_id": case_id, "n_counted": len(counted),
                 "counted": list(counted), "seed": seed,
                 "budget_sec": budget_sec, "entries": {}}
    trace_root = TRACE_ROOT / f"{case_id}__seed{seed}"

    # -- common conditioning, once, cost reported against every arm that used it
    ctx = None
    cond_sec, cond_trace = 0.0, {}
    fam_a = [e for e in entries if e in FAMILY_A]
    if fam_a:
        if not led.block_headroom(CONDITIONING_BLOCK):
            rec["shared_context"] = {"state": "budget_exhausted"}
        else:
            try:
                t0 = time.time()
                _blk = led.reserve_block(
                    CONDITIONING_BLOCK, stage=f"s3_conditioning:{case_id}",
                    kind="milp", detail={"case": case_id, "seed": seed})
                ctx, cond_sec, cond_trace = build_shared_context(
                    tm, counted, time_limit_sec=budget_sec, gap=gap,
                    trace_root=trace_root, seed=seed, profile=profile)
                led.settle_block(
                    _blk,
                    event_ids=read_trace(trace_root / "shared_context")["event_ids"])
                rec["shared_context"] = {
                    "state": "built", "conditioning_sec": round(cond_sec, 4),
                    "z_star": ctx.z_star, "s_max": ctx.s_max,
                    "p_floor": ctx.p_floor, "p_slack": ctx.p_slack,
                    "p_floor_certified": ctx.p_floor_certified,
                    "gap": ctx.gap,
                    "k_star_implied": len(counted) - int(ctx.z_star),
                    "solves": {k: v for k, v in cond_trace.items()
                               if k != "records"},
                    "note": ("in_subsystem_rxn_ids is EMPTY so Stage 2's "
                             "in-subsystem lock is skipped, and gap is large so "
                             "the Stage-3 parsimony row is non-binding; both "
                             "are needed for the family-A arms to address F0 "
                             "rather than a subset of it")}
                log.info("  shared context: z*=%s -> k*=%d | %.2f s | %d solves",
                         ctx.z_star, len(counted) - int(ctx.z_star), cond_sec,
                         cond_trace["n_solves"])
            except Exception as exc:  # noqa: BLE001
                rec["shared_context"] = {"state": "error",
                                         "why": f"{type(exc).__name__}: {exc}"}
                log.error("  shared context failed: %s", exc)

    for mid in entries:
        if mid in FAMILY_C_UNAVAILABLE:
            rec["entries"][mid] = {"method_id": mid, "case_id": case_id,
                                   "state": "unavailable",
                                   "why": FAMILY_C_UNAVAILABLE[mid]}
            log.info("  %-42s unavailable", mid)
            continue
        if not led.block_headroom(METHOD_BLOCK):
            rec["entries"][mid] = {"method_id": mid, "case_id": case_id,
                                   "state": "budget_exhausted",
                                   "why": f"a block of {METHOD_BLOCK} native "
                                          f"calls would exceed the phase cap"}
            log.info("  %-42s budget exhausted", mid)
            continue
        _blk = led.reserve_block(METHOD_BLOCK, stage=f"s3_method:{case_id}",
                                 kind="milp",
                                 detail={"method": mid, "seed": seed})
        try:
            if mid in FAMILY_A:
                if ctx is None:
                    led.settle_block(_blk, event_ids=[],
                                     detail={"outcome": "blocked"})
                    rec["entries"][mid] = {
                        "method_id": mid, "case_id": case_id, "state": "blocked",
                        "why": "the shared Stage-1-3 context could not be built"}
                    log.info("  %-42s blocked (no context)", mid)
                    continue
                res = run_family_a(mid, tm, ctx, counted, case_id,
                                   budget_sec=budget_sec, trace_root=trace_root,
                                   seed=seed, profile=profile)
                res.conditioning_sec = cond_sec
            else:
                res = run_family_b(mid, tm, counted, case_id,
                                   budget_sec=budget_sec, trace_root=trace_root,
                                   seed=seed, profile=profile,
                                   topology_grouping=topology_grouping)
        except Exception as exc:  # noqa: BLE001
            led.settle_block(
                _blk, event_ids=read_trace(trace_root / mid)["event_ids"],
                detail={"outcome": "error"})
            rec["entries"][mid] = {"method_id": mid, "case_id": case_id,
                                   "state": "error",
                                   "why": f"{type(exc).__name__}: {exc}"}
            log.error("  %-42s ERROR %s", mid, exc)
            continue
        _tr = read_trace(trace_root / mid)
        led.settle_block(_blk, event_ids=_tr["event_ids"],
                         detail={"method": mid})
        entry = res.to_json()
        _lg = parse_arm_log(trace_root / f"{mid}.log")
        entry["resource_evidence"] = classify(
            _tr, _lg,
            "four_core" if mid in RESOURCE_STRATUM else "serial_one_thread",
            requested_threads=(4 if mid in RESOURCE_STRATUM else 1))
        entry["verdict"] = judge(res, truth)
        entry["resource_stratum"] = ("four_core" if mid in RESOURCE_STRATUM
                                     else "serial_one_thread")
        rec["entries"][mid] = entry
        v = entry["verdict"]
        log.info("  %-42s %-7s A-=%d A+=%d k*=%s %s | %5.2fs %3d solves "
                 "%d proc | %s",
                 mid, res.state, len(res.a_minus), len(res.a_plus), res.k_star,
                 ("ok" if v.get("valid") else
                  ("?" if v.get("state") else "INVALID")),
                 res.wall_sec, res.trace.get("n_solves", 0),
                 res.trace.get("n_processes_observed", 0), res.terminal_state)
    return rec


# ---------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cases", nargs="*", default=["fixtures", "ijn1462"])
    ap.add_argument("--entries", nargs="*", default=ALL_ENTRIES)
    ap.add_argument("--budget-sec", type=float, default=300.0)
    ap.add_argument("--fixture-budget-sec", type=float, default=60.0)
    ap.add_argument("--gap", type=float, default=float("inf"),
                    help="Stage-3 parsimony slack multiplier; inf OMITS the row "
                         "(a large finite value leaves a badly conditioned "
                         "dense row and produces false infeasibilities)")
    ap.add_argument("--seeds", nargs="*", type=int, default=[0])
    ap.add_argument("--out", default="method_pilot.json")
    ap.add_argument("--profile", choices=["common", "shipped"],
                    default="common",
                    help="'common' pins the reference-eligible numerical base "
                         "of SUPPORT_CONTRACT.md for every arm; 'shipped' "
                         "leaves the engine defaults for the labelled "
                         "default-diagnostic stratum")
    ap.add_argument("--topology-grouping", action="store_true",
                    help="re-enable the enumeration preprocessing that "
                         "minimises coupled GROUPS rather than components; "
                         "produces a NON-MATCHING family (diagnostic only)")
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)-7s %(message)s")
    for noisy in ("stoika", "cobra", "gurobipy"):
        logging.getLogger(noisy).setLevel(logging.ERROR)

    truth = load_truth()
    led = CensusLedger.open(LEDGER, phase_id=PHASE_ID, call_cap=CALL_CAP,
                            wall_cap_sec=WALL_CAP)
    payload: dict = {"phase_id": PHASE_ID,
                     "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ",
                                                    time.gmtime()),
                     "entries_requested": list(a.entries),
                     "gap": a.gap, "profile": a.profile,
                     "topology_grouping": a.topology_grouping,
                     "cases": []}
    t0 = time.time()
    try:
        for seed in a.seeds:
            if "fixtures" in a.cases:
                for fx in ALL_FIXTURES:
                    if not fx.feasible:
                        payload["cases"].append({
                            "case_id": fx.name, "state": "skipped",
                            "why": "the case is infeasible, so there is no "
                                   "common cardinality family to address"})
                        continue
                    log.info("--- %s (seed %d) ---", fx.name, seed)
                    tm = fixture_to_thermo_model(fx)
                    payload["cases"].append(run_case(
                        fx.name, tm, list(fx.counted), truth.get(fx.name), led,
                        budget_sec=a.fixture_budget_sec, gap=a.gap,
                        entries=list(a.entries), seed=seed,
                        profile=a.profile,
                        topology_grouping=a.topology_grouping))
            if "carbon" in a.cases:
                man = json.loads((CFG / "case_manifest_carbon.json").read_text())
                sys.path.insert(0, str(REPO / "scripts" / "census"))
                from run_carbon_source_case import build_case as _build_carbon
                import cobra
                cmc = cobra.io.read_sbml_model(
                    str(REPO / "data" / "census" / "working" /
                        "iJN1462.working.xml"))
                counted = man["counted_universe"]
                req = (man["requirement"]["reaction"],
                       man["requirement"]["lower_bound"])
                # apply the frozen carbon case to the cobra model, then wrap it
                case = _build_carbon(cmc, counted, req[1], req[0],
                                     man["closed_undeclared_open_exchanges"],
                                     True)
                for rid, (_st, lb, ub) in case.reactions.items():
                    r = cmc.reactions.get_by_id(rid)
                    r.lower_bound, r.upper_bound = lb, ub
                log.info("--- iJN1462_carbon_uptake_only (seed %d) ---", seed)
                tm = cobra_case_to_thermo_model(cmc, counted, req,
                                                uptake_only=True)
                payload["cases"].append(run_case(
                    "iJN1462_carbon_uptake_only", tm, counted,
                    truth.get("iJN1462_carbon_uptake_only"), led,
                    budget_sec=a.budget_sec, gap=a.gap,
                    entries=list(a.entries), seed=seed,
                    profile=a.profile,
                    topology_grouping=a.topology_grouping))
            if "ijn1462" in a.cases:
                man = json.loads((CFG / "case_manifest.json").read_text())
                import cobra
                cm = cobra.io.read_sbml_model(
                    str(REPO / man["model"]["working_file"]))
                counted = man["counted_universe"]
                req = (man["requirement"]["reaction"],
                       man["requirement"]["lower_bound"])
                log.info("--- iJN1462_uptake_only (seed %d) ---", seed)
                tm = cobra_case_to_thermo_model(cm, counted, req,
                                                uptake_only=True)
                payload["cases"].append(run_case(
                    "iJN1462_uptake_only", tm, counted,
                    truth.get("iJN1462_uptake_only"), led,
                    budget_sec=a.budget_sec, gap=a.gap,
                    entries=list(a.entries), seed=seed,
                    profile=a.profile,
                    topology_grouping=a.topology_grouping))
    finally:
        payload["ledger_summary"] = led.summary()
        payload["wall_sec"] = round(time.time() - t0, 2)
        led.close(note="c3_method_pilot")
        dst = (REPO / "results" / "census" / "soundness_replay" / "runs" / a.out)
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_text(json.dumps(payload, indent=2, default=str) + "\n")
        log.info("wrote %s | %d native calls used of %d",
                 dst.relative_to(REPO), payload["ledger_summary"]["reserved"],
                 CALL_CAP)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
