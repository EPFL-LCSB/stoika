#!/usr/bin/env python
"""Stage K — the slack sweep: what does near-minimality cost?

Every CENSUS arm on record has run at ``m = 0``: strictly minimum-cardinality
supports only.  That is a stated limitation of the chapter and the one axis
nothing has ever varied.  Stage K varies it and nothing else -- one model, one
medium, one counted universe, one arm, one seed -- so a cost difference has
exactly one possible cause.

**Where.**  The plan left the tier open, "at whichever tier Stage S shows to be
the interesting one -- not at R4 if R4 does not close, and not at R1 if R1 is
trivial."  Stage S answered it: R1 (``k*`` = 4) and R3 (``k*`` = 2) close on
every certified cell, R2 (``k*`` = 15) closes on two of ten and on none at all
under thermodynamics.  **R2 is the interesting tier**, and it is where the
sweep runs.

**What is measured.**  For ``m`` = 0..4, the family enumerator's own numbers:
how many supports it finds inside a declared attempt cap, what sizes they
have, what it cost, and which evidence state the audit assigns.  At ``m`` = 0
every member of ``F_min`` has the same size and the enumerator asserts it; at
``m`` > 0 the family is the union of cardinalities ``k*`` .. ``k* + m`` and the
size spread is itself a result.

**The criteria, from the plan, unchanged:**

* **Pass** -- cost degrades monotonically in ``m``.
* **Sharp transition** -- stronger than a classification rule; characterise it.
* **Fail (no degradation)** -- degeneracy is not the right variable, and the
  chapter's claim 6 needs rethinking.

``Presolve = 0`` throughout, because every number here is reported.

    python scripts/census/t16_slack_sweep.py --plan
    python scripts/census/t16_slack_sweep.py --run
    python scripts/census/t16_slack_sweep.py --run --arm tfba --slack 0 2 4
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

from census_engine_adapter import make_solver_config  # noqa: E402
from census_ledger import CensusLedger  # noqa: E402
from t10_scale_calibration import SCALE_TIERS, counted_for  # noqa: E402

PHASE_ID = "census_slack_k_20260928"
RES = REPO / "results" / "census" / census_folder(PHASE_ID)
DOC = REPO / "results" / "census" / census_folder(PHASE_ID)
LEDGER = RES / "phase_ledger.jsonl"

PRESOLVE = 0
CALL_CAP = 800
WALL_CAP = 6 * 3600
PER_SOLVE_SEC = 300.0
PER_CELL_WALL_SEC = 1200.0

#: The declared attempt cap, uniform across every ``m`` so the comparison is
#: on one budget.  A cell that reaches it reports a lower bound -- which is
#: expected at larger ``m``, where the family is strictly bigger, and is
#: itself part of the answer.
MAX_ATTEMPTS = 10

#: The tier Stage S identified.  Not a free choice: see the module docstring.
TIER = "R2"
SLACKS = [0, 1, 2, 3, 4]

log = logging.getLogger("census.t16")


def plan(arm: str, slacks: list[int]) -> dict:
    return {
        "phase_id": PHASE_ID, "stage": "K", "presolve": PRESOLVE,
        "arm": arm, "tier": TIER, "tier_label": SCALE_TIERS[TIER]["label"],
        "slacks": slacks, "n_cells": len(slacks),
        "max_attempts_declared": MAX_ATTEMPTS,
        "per_solve_sec": PER_SOLVE_SEC,
        "call_cap": CALL_CAP,
        "max_calls": len(slacks) * (MAX_ATTEMPTS + 4),
        "why_this_tier": (
            "Stage S: R1 (k*=4) and R3 (k*=2) close on every certified cell; "
            "R2 (k*=15) closes on 2 of 10 and on none under thermodynamics"),
        "criteria": {
            "pass": "cost degrades monotonically in m",
            "sharp_transition": "characterise it rather than classify it",
            "fail": "no degradation -- degeneracy is not the right variable",
        },
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--plan", action="store_true")
    g.add_argument("--run", action="store_true")
    ap.add_argument("--arm", default="fba", choices=["fba", "tfba"])
    ap.add_argument("--slack", nargs="*", type=int, default=SLACKS)
    ap.add_argument("--attempts", type=int, default=MAX_ATTEMPTS)
    ap.add_argument("--growth-fraction", type=float, default=0.1)
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)-7s %(message)s")

    p = plan(a.arm, list(a.slack))
    DOC.mkdir(parents=True, exist_ok=True)
    (DOC / "t16_plan.json").write_text(json.dumps(p, indent=2) + "\n")
    print(f"phase {PHASE_ID} | Stage K at Presolve = {PRESOLVE} | arm "
          f"{a.arm} | tier {TIER} ({p['tier_label']}) | m = "
          f"{', '.join(map(str, a.slack))} | <= {p['max_calls']} calls "
          f"(cap {CALL_CAP})")
    print("\nwrote", (DOC / "t16_plan.json").relative_to(REPO))
    if a.plan:
        print("\nPLAN ONLY. No solver was started.")
        return 0

    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[var] = "1"
    from census_engine_adapter import SolveTrace
    from census_family_enumerator import enumerate_family
    from census_resources import read_trace
    from t10_scale_calibration import InstanceRefused, build_instance

    RES.mkdir(parents=True, exist_ok=True)
    led = CensusLedger.open(LEDGER, phase_id=PHASE_ID, call_cap=CALL_CAP,
                            wall_cap_sec=WALL_CAP)
    rows: list[dict] = []
    t_phase = time.time()
    try:
        log.info("building the %s instance", a.arm)
        try:
            tm, info = build_instance(a.arm,
                                      growth_fraction=a.growth_fraction)
        except InstanceRefused as exc:
            log.error("REFUSED: %s", exc)
            return 1
        counted = counted_for(tm, TIER)
        log.info("  |J| = %d at tier %s", len(counted), TIER)

        for m in a.slack:
            blk = led.reserve_block(a.attempts + 4,
                                    stage=f"t16_slack:{a.arm}:m={m}",
                                    kind="milp", detail={"min_plus_p": m})
            root = RES / "_solve_traces" / f"{a.arm}_{TIER}_m{m}"
            cfg = make_solver_config(PER_SOLVE_SEC, seed=0, presolve=PRESOLVE)
            log.info("[m = %d] enumerating, cap %d attempts", m, a.attempts)
            t0 = time.time()
            with SolveTrace(root, "family"):
                fam = enumerate_family(
                    tm, counted, case_id=f"{a.arm}:{TIER}:m={m}",
                    solver_config=cfg, max_attempts=a.attempts,
                    min_plus_p=m, proof_resolve=True)
            tr = read_trace(root / "family")
            led.settle_block(blk, event_ids=tr["event_ids"])
            n_solves = tr["n_solves"] or 0
            sizes = sorted({s.size for s in fam.supports})
            row = {
                "arm": a.arm, "tier": TIER, "min_plus_p": m,
                "n_counted": len(counted),
                "max_attempts_declared": a.attempts,
                "state": fam.state,
                "completeness_state": fam.completeness_state,
                "terminal_state": fam.terminal_state,
                "engine_last_status": fam.engine_last_status,
                "n_supports": len(fam.supports),
                "support_sizes": sizes,
                "size_spread": (max(sizes) - min(sizes)) if sizes else None,
                "k_star_here": min(sizes) if sizes else None,
                "n_solves": n_solves,
                "wall_sec": round(fam.wall_sec, 2),
                "solver_sec": tr["solver_seconds"],
                "per_solve_sec": (round(tr["solver_seconds"] / n_solves, 3)
                                  if n_solves else None),
                "defects": fam.defects,
                "hit_attempt_cap": n_solves >= a.attempts,
            }
            rows.append(row)
            log.info("  %d supports of sizes %s | %s | %d solves, %.1f s "
                     "(%s s/solve)%s", len(fam.supports), sizes,
                     fam.completeness_state, n_solves, fam.wall_sec,
                     row["per_solve_sec"],
                     "  [CAP]" if row["hit_attempt_cap"] else "")
            # write after every cell: a long sweep must not lose finished m
            (DOC / "t16_slack_sweep.json").write_text(json.dumps(
                {"phase_id": PHASE_ID, "stage": "K", "status": "in_progress",
                 "plan": p, "instance": info, "rows": rows}, indent=2,
                default=str) + "\n")
            if time.time() - t0 > PER_CELL_WALL_SEC:
                log.warning("  m = %d exceeded the %.0f s cell cap; stopping "
                            "the sweep here", m, PER_CELL_WALL_SEC)
                break
    finally:
        summary = led.summary()
        led.close(note="t16_slack_sweep")

    # ---------------------------------------------------------- the verdict
    costs = [(r["min_plus_p"], r["per_solve_sec"], r["wall_sec"],
              r["n_supports"]) for r in rows if r["per_solve_sec"] is not None]
    verdict = "not determined"
    if len(costs) >= 2:
        per = [c[1] for c in costs]
        walls = [c[2] for c in costs]
        mono_per = all(b >= a_ for a_, b in zip(per, per[1:]))
        mono_wall = all(b >= a_ for a_, b in zip(walls, walls[1:]))
        # A reversed direction is not the same as "no relationship", and a
        # step is not the same as a slope.  Say which of the three happened.
        dec_per = all(b <= a_ * 1.05 for a_, b in zip(per, per[1:]))
        step = (len(per) >= 3 and per[0] > 0
                and per[1] / per[0] < 0.75
                and max(per[1:]) / max(min(per[1:]), 1e-9) < 1.35)
        trail = " | ".join(f"m={c[0]}: {c[1]} s/solve, {c[2]} s wall"
                           for c in costs)
        if mono_per or mono_wall:
            verdict = (f"PASS as the plan defines it: cost degrades "
                       f"monotonically in m. {trail}")
        elif step:
            verdict = (
                f"SHARP TRANSITION, and in the OPPOSITE direction to the "
                f"plan's expectation: cost FALLS by {per[0] / per[1]:.2f}x "
                f"from m=0 to m=1 and is then flat "
                f"({min(per[1:])}-{max(per[1:])} s/solve). The variable is "
                f"not the size of the allowance but whether the cardinality "
                f"row is an EQUALITY (m=0, Sum NU = z*) or an inequality "
                f"(m>0, Sum NU >= z* - m). Asking for strictly minimal "
                f"supports is the most expensive thing one can ask for. "
                f"{trail}")
        elif dec_per:
            verdict = (f"cost DECREASES in m rather than degrading, without "
                       f"a clean step. {trail}")
        else:
            verdict = (
                f"cost is not monotone in m in either direction, so the "
                f"allowance is not the variable governing this instance's "
                f"cost. {trail}")
    payload = {"phase_id": PHASE_ID, "stage": "K", "status": "complete",
               "presolve": PRESOLVE, "plan": p, "instance": info,
               "rows": rows, "verdict": verdict,
               "wall_sec": round(time.time() - t_phase, 2),
               "ledger_summary": summary,
               "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ",
                                              time.gmtime())}
    out = DOC / "t16_slack_sweep.json"
    out.write_text(json.dumps(payload, indent=2, default=str) + "\n")
    log.info("wrote %s", out.relative_to(REPO))
    log.info("VERDICT: %s", verdict)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
