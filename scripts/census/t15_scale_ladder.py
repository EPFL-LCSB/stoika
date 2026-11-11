#!/usr/bin/env python
"""Stage S — the scale ladder, at ``Presolve = 0``, reporting brackets.

Stage S turns Stage C's cost calibration into a scale result: one organism,
one medium, three counted universes that differ only in size, every qualified
method, with the residual certification pass off AND on.

**Why this is not the Stage S the plan first described.**  That version would
have run at ``Presolve = 2`` like everything before it.  On 2026-09-28 the
whole-network cardinality master was measured returning ``optimal`` at 2001
with a bound of 2001.0 while an AUDITED feasible point reaches 2002 -- every
one of its 2 002 supposedly-inactive reactions carrying exactly zero flux.
The bound was invalid and ``k* = 374`` was wrong.  So:

1. **Every reported integer here comes from ``Presolve = 0``.**  Not just the
   certificates -- the discovery too, because in Stage S the discovery IS the
   reported answer.
2. **Where ``Presolve = 0`` cannot certify, the output is a bracket, not a
   number.**  ``build_superset_context`` refuses to proceed on an uncertified
   ``z*``, and it is right to; but a refusal still carries an incumbent and a
   bound, and ``z* in [incumbent, floor(bound)]`` is a true statement worth
   recording.  A tier that cannot certify is reported as a bracket and its
   ten strategy cells are not run, because there is no sound polytope to run
   them over.

That second point is the chapter's own evidence vocabulary applied to itself:
a bounded answer is a result, and a number that cannot be certified is not
improved by printing it without its bracket.

THE COST IS EXPECTED TO BE WORSE THAN THE PLAN'S 4.5 H.  That projection came
from ``Presolve = 2`` timings, and C2 measured ``Presolve = 0`` running
1.25x-12.6x slower per solve.  The ladder is therefore self-terminating in the
same way Stage C was -- smallest tier first, a tier that exceeds its cap stops
that arm -- and cells within one tier can run in parallel across processes.

PARALLELISM IS ACROSS CELLS, NEVER INSIDE A SOLVE.  ``Threads = 1`` everywhere:
raising it changes Gurobi's search path, which is the variable under suspicion
after 2026-09-28, and breaks comparability with every recorded number.  Workers
are spawned (never forked -- Gurobi is not fork-safe) and each builds its own
model and its own solver.  THE LEDGER IS WRITTEN ONLY BY THE PARENT: blocks are
reserved before dispatch and settled from the workers' trace files after, so
the budget counter stays a single series.

    python scripts/census/t15_scale_ladder.py --plan
    python scripts/census/t15_scale_ladder.py --run --workers 6
    python scripts/census/t15_scale_ladder.py --run --tiers R1 --arms fba
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import logging
import math
import multiprocessing as mp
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

from census_engine_adapter import ENUMERATING_STRATEGIES  # noqa: E402
from census_ledger import CensusLedger  # noqa: E402
from t10_scale_calibration import SCALE_TIERS, counted_for  # noqa: E402

#: The 'b' run.  The first attempt (``census_scale_s_20260928``) completed
#: the whole fba arm and both cheap tfba tiers, then ran 34 minutes on ONE
#: wave of tfba R2 cells without finishing one: the runner inherited the
#: engine's ``k_hard_cap = 200``, and at Presolve = 0 a tfba R2 solve costs
#: ~4.5 min, so each cell was on course for ~15 h.  That is a defect in this
#: runner and not a property of the instance -- the plan had always specified
#: a DECLARED enumeration cap and this script did not pass one.  Aborted, the
#: cap made explicit below, and restarted under a new phase id so the first
#: ledger stays intact as the record of the aborted attempt.
PHASE_ID = "census_scale_s_20260928b"
RES = REPO / "results" / "census" / census_folder(PHASE_ID)
DOC = REPO / "results" / "census" / census_folder(PHASE_ID)
LEDGER = RES / "phase_ledger.jsonl"

#: The contract setting.  Not a knob: see the module docstring.
PRESOLVE = 0

CALL_CAP = 4000
WALL_CAP = 12 * 3600
PER_SOLVE_SEC = 300.0
#: A tier's conditioning may cost more than one solve; this is the wall after
#: which the tier is recorded as a boundary for that arm.
PER_TIER_WALL_SEC = 1800.0
PER_CELL_WALL_SEC = 900.0
CONDITIONING_BLOCK = 24
CELL_BLOCK = 40

#: The DECLARED enumeration cap, uniform across every cell so the tiers stay
#: comparable.  Small on purpose: what closes the coverage bracket is the
#: residual certification pass, not enumeration depth, so the cap bounds how
#: many supports are listed and a cell that reaches it reports a lower bound.
#: Worst case per cell is K_ALTERNATIVES x PER_SOLVE_SEC.
K_ALTERNATIVES = 8

#: `per_reaction_scan` is quarantined for a seed-dependent false exclusion and
#: is deliberately absent: the qualified five are the strategies that
#: enumerate the family.
METHODS = sorted(ENUMERATING_STRATEGIES)
CERTIFIED = [False, True]
TIERS = ["R1", "R2", "R3"]
ARMS = ["fba", "tfba"]

log = logging.getLogger("census.t15")


# ---------------------------------------------------------------------------
def bracket_from_trace(records: list[dict], n_counted: int) -> dict:
    """``z*`` and ``k*`` as intervals, from the master's incumbent and bound.

    A certified master gives a degenerate interval -- the point is that it is
    reported in the SAME shape as an uncertified one, so a reader never has to
    infer which they are looking at.
    """
    if not records:
        return {"state": "no_solve", "z_star_lo": None, "z_star_hi": None,
                "k_star_lo": None, "k_star_hi": None, "certified": False}
    m = records[0]
    obj, bound, status = m.get("obj"), m.get("best_bound"), m.get("status")
    certified = status == "optimal"
    z_lo = None if obj is None else int(round(float(obj)))
    # A valid upper bound on max Sum NU; floor it because the objective is
    # integral.  If the solver gave none, the only honest ceiling is |J|.
    z_hi = (int(math.floor(float(bound) + 1e-9)) if bound is not None
            else n_counted)
    if z_lo is not None:
        z_hi = max(z_hi, z_lo)
    return {
        "state": "certified" if certified else "bracket",
        "master_status": status,
        "z_star_lo": z_lo, "z_star_hi": z_hi,
        # k = |J| - z, so the interval inverts.
        "k_star_lo": None if z_hi is None else n_counted - z_hi,
        "k_star_hi": None if z_lo is None else n_counted - z_lo,
        "k_star_exact": (n_counted - z_lo) if (certified and z_lo is not None)
                        else None,
        "certified": certified,
        "master_gap_abs": m.get("mip_gap_abs"),
        "master_runtime_sec": m.get("gurobi_runtime"),
    }


# -- the worker -------------------------------------------------------------
_W: dict = {}


def _init_worker(arm: str, tier: str, growth_fraction: float) -> None:
    """One model per worker process, built once and reused across its cells."""
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[var] = "1"
    sys.path.insert(0, str(REPO / "scripts" / "census"))
    from t10_scale_calibration import build_instance

    tm, info = build_instance(arm, growth_fraction=growth_fraction)
    _W["tm"] = tm
    _W["info"] = info
    _W["counted"] = counted_for(tm, tier)


def _run_cell(payload: dict) -> dict:
    """One (method, certified) cell, over the context the parent computed."""
    from census_engine_adapter import run_family_a
    from census_resources import read_trace

    method, certified = payload["method"], payload["certified"]
    ctx = payload["ctx"]
    root = Path(payload["trace_root"])
    tm, counted = _W["tm"], _W["counted"]
    case_id = payload["case_id"]
    t0 = time.time()
    try:
        res = run_family_a(
            method, tm, ctx, counted, case_id,
            budget_sec=payload["budget_sec"], trace_root=root, seed=0,
            certified=certified, presolve=PRESOLVE,
            k_alternatives=payload["k_alternatives"])
    except Exception as exc:  # noqa: BLE001
        return {**payload_meta(payload), "state": "error",
                "why": f"{type(exc).__name__}: {exc}",
                "wall_sec": round(time.time() - t0, 2), "event_ids": []}
    tr = read_trace(root / method)
    a_minus, a_plus = list(res.a_minus), list(res.a_plus)
    return {
        **payload_meta(payload),
        "state": res.state, "why": res.why,
        "wall_sec": round(res.wall_sec, 2),
        "n_a_minus": len(a_minus), "n_a_plus": len(a_plus),
        "n_unresolved_remainder": len(set(a_plus) - set(a_minus)),
        "a_plus_is_everything": len(a_plus) == len(counted),
        "n_supports": len(res.supports),
        "family_closed": res.family_closed,
        "union_closed": res.union_closed,
        "terminal_state": res.terminal_state,
        "k_star_reported": res.k_star,
        "n_solves": tr["n_solves"], "solver_sec": tr["solver_seconds"],
        "event_ids": tr["event_ids"],
    }


def payload_meta(p: dict) -> dict:
    return {"arm": p["arm"], "tier": p["tier"], "method": p["method"],
            "certified": p["certified"], "n_counted": p["n_counted"]}


# ---------------------------------------------------------------------------
def plan(arms, tiers) -> dict:
    cells = [{"arm": a, "tier": t, "label": SCALE_TIERS[t]["label"],
              "method": m, "certified": c}
             for a in ARMS if a in arms
             for t in TIERS if t in tiers
             for m in METHODS for c in CERTIFIED]
    contexts = [(a, t) for a in ARMS if a in arms for t in TIERS if t in tiers]
    return {
        "phase_id": PHASE_ID, "stage": "S", "presolve": PRESOLVE,
        "n_contexts": len(contexts), "n_cells": len(cells),
        "max_calls": (len(contexts) * CONDITIONING_BLOCK
                      + len(cells) * CELL_BLOCK),
        "call_cap": CALL_CAP,
        "per_solve_sec": PER_SOLVE_SEC,
        "per_tier_wall_sec": PER_TIER_WALL_SEC,
        "per_cell_wall_sec": PER_CELL_WALL_SEC,
        "methods": METHODS, "certified_settings": CERTIFIED,
        "k_alternatives_declared": K_ALTERNATIVES,
        "worst_case_cell_sec": K_ALTERNATIVES * PER_SOLVE_SEC,
        "tiers": [t for t in TIERS if t in tiers],
        "arms": [a for a in ARMS if a in arms],
        "cells": cells,
        "reporting": (
            "every reported integer at Presolve = 0; z* and k* as intervals; "
            "a tier whose master does not certify is reported as a bracket "
            "and its cells are NOT run, because there is no sound polytope "
            "to run them over"),
        "self_terminating": (
            "tiers run smallest first; a tier that exceeds its wall cap stops "
            "that arm and is recorded as the boundary"),
    }


def write_evidence(payload: dict) -> Path:
    """Write the evidence file.  Called after EVERY tier, not just at the end.

    The aborted first run had thirty finished cells in memory and lost all of
    them, because the payload was written once at exit.  Evidence that only
    exists if the process ends cleanly is evidence that a long run cannot
    keep.
    """
    DOC.mkdir(parents=True, exist_ok=True)
    out = DOC / "t15_scale_ladder.json"
    out.write_text(json.dumps(payload, indent=2, default=str) + "\n")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--plan", action="store_true")
    g.add_argument("--run", action="store_true")
    ap.add_argument("--arms", nargs="*", default=ARMS)
    ap.add_argument("--tiers", nargs="*", default=TIERS)
    ap.add_argument("--workers", type=int, default=10,
                    help="parallel CELLS, each at Threads = 1; never threads "
                         "inside a solve")
    ap.add_argument("--growth-fraction", type=float, default=0.1)
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)-7s %(message)s")

    p = plan(set(a.arms), set(a.tiers))
    DOC.mkdir(parents=True, exist_ok=True)
    (DOC / "t15_plan.json").write_text(json.dumps(p, indent=2) + "\n")
    print(f"phase {PHASE_ID} | Stage S at Presolve = {PRESOLVE} | "
          f"{p['n_contexts']} contexts + {p['n_cells']} cells | "
          f"<= {p['max_calls']} native calls (cap {CALL_CAP})")
    for c in p["cells"][:6]:
        print(f"   {c['arm']:5s} {c['tier']} {c['method']:34s} "
              f"certified={c['certified']}")
    if len(p["cells"]) > 6:
        print(f"   ... {len(p['cells']) - 6} more")
    print("\nwrote", (DOC / "t15_plan.json").relative_to(REPO))
    if a.plan:
        print("\nPLAN ONLY. No solver was started.")
        return 0

    # ----------------------------------------------------------- execution
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[var] = "1"
    from census_engine_adapter import build_shared_context
    from census_resources import read_trace
    from t10_scale_calibration import InstanceRefused, build_instance

    RES.mkdir(parents=True, exist_ok=True)
    led = CensusLedger.open(LEDGER, phase_id=PHASE_ID, call_cap=CALL_CAP,
                            wall_cap_sec=WALL_CAP)
    tiers_out: list[dict] = []
    cells_out: list[dict] = []
    stopped: dict[str, str] = {}
    t_phase = time.time()
    ctxmp = mp.get_context("spawn")

    try:
        for arm in [x for x in ARMS if x in set(a.arms)]:
            tm = None
            for tier in [t for t in TIERS if t in set(a.tiers)]:
                if arm in stopped:
                    log.warning("arm %s stopped at %s; skipping %s",
                                arm, stopped[arm], tier)
                    break
                if tm is None:
                    log.info("building the %s instance (parent)", arm)
                    try:
                        tm, _info = build_instance(
                            arm, growth_fraction=a.growth_fraction)
                    except InstanceRefused as exc:
                        log.error("  REFUSED: %s", exc)
                        stopped[arm] = "instance refused"
                        break
                counted = counted_for(tm, tier)
                n_j = len(counted)
                root = RES / "_solve_traces" / f"{arm}_{tier}"
                log.info("[%s/%s] %s: |J| = %d, conditioning at Presolve = %d",
                         arm, tier, SCALE_TIERS[tier]["label"], n_j, PRESOLVE)

                blk = led.reserve_block(
                    CONDITIONING_BLOCK, stage=f"t15_condition:{arm}:{tier}",
                    kind="milp", detail={"n_counted": n_j})
                t0 = time.time()
                ctx, why = None, None
                try:
                    ctx, cond_wall, _t = build_shared_context(
                        tm, counted, time_limit_sec=PER_SOLVE_SEC,
                        gap=float("inf"), trace_root=root, seed=0,
                        presolve=PRESOLVE)
                except Exception as exc:  # noqa: BLE001
                    cond_wall = time.time() - t0
                    why = f"{type(exc).__name__}: {exc}"
                    log.warning("  did not certify after %.1f s: %s",
                                cond_wall, why)
                tr = read_trace(root / "shared_context")
                led.settle_block(blk, event_ids=tr["event_ids"])

                br = bracket_from_trace(tr.get("records") or [], n_j)
                trow = {"arm": arm, "tier": tier,
                        "label": SCALE_TIERS[tier]["label"], "n_counted": n_j,
                        "presolve": PRESOLVE,
                        "conditioning_wall_sec": round(cond_wall, 2),
                        "conditioning_solves": tr["n_solves"],
                        "why": why, **br}
                tiers_out.append(trow)
                log.info("  %s | z* in [%s, %s] -> k* in [%s, %s]%s",
                         br["state"], br["z_star_lo"], br["z_star_hi"],
                         br["k_star_lo"], br["k_star_hi"],
                         "" if br["certified"] else "  (NOT certified)")

                if ctx is None:
                    # A bracket is the result for this tier.  Running the ten
                    # strategy cells over an uncertified z* would report ten
                    # answers resting on a foundation the engine refused.
                    log.warning("  tier reported as a bracket; its %d cells "
                                "are not run", len(METHODS) * len(CERTIFIED))
                    if cond_wall > PER_TIER_WALL_SEC:
                        stopped[arm] = f"{tier} (conditioning {cond_wall:.0f} s)"
                    continue
                if cond_wall > PER_TIER_WALL_SEC:
                    stopped[arm] = f"{tier} (conditioning {cond_wall:.0f} s)"
                    log.warning("  BOUNDARY: exceeded the %.0f s tier cap",
                                PER_TIER_WALL_SEC)
                    continue

                # -- the cells, in parallel, ledger written by the parent ----
                jobs = []
                for method in METHODS:
                    for cert in CERTIFIED:
                        if not led.block_headroom(CELL_BLOCK):
                            log.error("budget headroom exhausted at %s/%s",
                                      arm, tier)
                            stopped[arm] = f"{tier} (budget)"
                            break
                        cid = f"{arm}:{tier}:{method}:cert={int(cert)}"
                        b = led.reserve_block(
                            CELL_BLOCK, stage=f"t15_cell:{cid}", kind="milp",
                            detail={"method": method, "certified": cert})
                        jobs.append((b, {
                            "arm": arm, "tier": tier, "method": method,
                            "certified": cert, "n_counted": n_j,
                            "case_id": cid, "ctx": ctx,
                            "budget_sec": PER_CELL_WALL_SEC,
                            "k_alternatives": K_ALTERNATIVES,
                            "trace_root": str(root / f"cell_{method}_"
                                              f"c{int(cert)}"),
                        }))
                if not jobs:
                    continue
                nw = max(1, min(int(a.workers), len(jobs)))
                log.info("  %d cells on %d worker(s)", len(jobs), nw)
                with ProcessPoolExecutor(
                        max_workers=nw, mp_context=ctxmp,
                        initializer=_init_worker,
                        initargs=(arm, tier, a.growth_fraction)) as pool:
                    futs = {pool.submit(_run_cell, pl): b
                            for b, pl in jobs}
                    for fut, b in futs.items():
                        try:
                            out = fut.result()
                        except Exception as exc:  # noqa: BLE001
                            led.settle_block(b, event_ids=[])
                            log.exception("  cell worker raised")
                            cells_out.append({"arm": arm, "tier": tier,
                                              "state": "worker_error",
                                              "why": f"{type(exc).__name__}: "
                                                     f"{exc}"})
                            continue
                        led.settle_block(b, event_ids=out.pop("event_ids", []))
                        out["k_star_bracket"] = {
                            "lo": br["k_star_lo"], "hi": br["k_star_hi"],
                            "certified": br["certified"]}
                        cells_out.append(out)
                        log.info("    %-34s cert=%-5s %-10s A- %s / A+ %s "
                                 "(D %s) | %s supports | %s solves, %.0f s",
                                 out["method"], out["certified"],
                                 out["state"], out.get("n_a_minus"),
                                 out.get("n_a_plus"),
                                 out.get("n_unresolved_remainder"),
                                 out.get("n_supports"),
                                 out.get("n_solves"), out.get("wall_sec", 0))
                write_evidence({
                    "phase_id": PHASE_ID, "stage": "S", "presolve": PRESOLVE,
                    "k_alternatives_declared": K_ALTERNATIVES,
                    "status": "in_progress", "plan": p,
                    "tiers": tiers_out, "cells": cells_out,
                    "stopped_at": stopped,
                    "wall_sec": round(time.time() - t_phase, 2)})
    finally:
        summary = led.summary()
        led.close(note="t15_scale_ladder")

    n_cert = sum(1 for t in tiers_out if t["certified"])
    payload = {
        "phase_id": PHASE_ID, "stage": "S", "presolve": PRESOLVE,
        "k_alternatives_declared": K_ALTERNATIVES, "status": "complete",
        "plan": p, "tiers": tiers_out, "cells": cells_out,
        "stopped_at": stopped,
        "n_tiers_certified": n_cert,
        "n_tiers_bracketed": len(tiers_out) - n_cert,
        "wall_sec": round(time.time() - t_phase, 2),
        "ledger_summary": summary,
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    out = write_evidence(payload)
    log.info("wrote %s", out.relative_to(REPO))
    log.info("%d of %d tiers certified at Presolve = 0; %d reported as "
             "brackets", n_cert, len(tiers_out), len(tiers_out) - n_cert)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
