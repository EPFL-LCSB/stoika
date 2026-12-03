#!/usr/bin/env python
"""The Figure 4 measurement plan: independent problems, in parallel.

A variability analysis is 2N problems that never talk to each other. Nothing
about the biology or the mathematics stops them running at once; the only thing
that can is the framework. So this measures how much of that independence each
one actually lets you spend, across all three models rather than one.

The pyTFA arm is not a slow line on this figure -- it is a CEILING. Its
``parallel_variability_analysis`` raises ``NotImplementedError`` and its
sequential loop ignores ``proc_num`` entirely, so it is pinned at one worker by
construction. That is a capability difference, not a ratio, and it is recorded
here by actually calling the function and catching what comes back rather than
by reading the source and asserting it.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "scripts" / "strata" / "benchmark"))
SLUG = "publication_panel_v1"
OUT = ROOT / "results/strata/benchmark/publication_panel/raw_parallel"
LOG = ROOT / "results/strata/benchmark/publication_panel/parallel_run_log.jsonl"

CASES = ["PUB_EC", "PUB_SC", "PUB_HS"]
WORKERS = [1, 2, 4, 8, 16]
REPS = 2
MILP_TARGET_LIMIT = 100
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")

#: Two sides, kept apart because they answer different questions.
#:
#: The CONTINUOUS side asks what parallelism is worth where both frameworks can
#: actually do the work: STRATA and COBRApy on the same LP flux variability,
#: plus STRATA's directionality MILP with zero Gibbs rows, which isolates the
#: cost of integrality from the cost of thermodynamics.
#:
#: The THERMODYNAMIC side is STRATA against pyTFA, both carrying thermodynamics.
#: pyTFA appears at ONE worker only -- not as an oversight but because that is
#: the only worker count it has: parallel_variability_analysis raises
#: NotImplementedError and its sequential loop ignores proc_num.
#: Arms are (framework, level, preprocessing). The third element is the point
#: of the REDUCTION arm below.
CONTINUOUS_ARMS = [("strata", "lp", False), ("cobra", "lp", False),
                   ("strata", "milp_nothermo", False)]
THERMO_ARMS = [("strata", "milp", False), ("pytfa", "milp", False)]

#: STRATA's kernel-based FVA subset reduction, ON, against the same arm with it
#: OFF. This is the one place in the chapter where that comparison belongs on a
#: SCALING axis rather than a single-worker bar.
#:
#: The reduction folds ~55 % of the endpoints out analytically, which looks like
#: a straight win until you ask what it costs and where. Its cost is a dense SVD
#: of the stoichiometric matrix -- 4.0 s on iJO1366, 82 % of the serial section
#: -- and that cost is SERIAL. The saving it buys is parallel and shrinks as
#: 1/w. So the two curves must diverge: measured on iJO1366 LP, reduction-on
#: goes 10.7 s -> 6.2 s across 1..16 workers (1.7x) while reduction-off goes
#: 11.9 s -> 2.3 s (5.2x), and they cross between one worker and two.
#:
#: Only the STRATA LP arm gets a twin. COBRApy and pyTFA have no equivalent
#: reduction to turn on, and at the integer levels the reduction removes far
#: less (70 of 200 endpoints against 2,832 of 5,166), so the LP arm is where
#: the effect is both largest and cleanly attributable.
REDUCTION_ARMS = [("strata", "lp", True)]

#: a framework that cannot take a worker count is measured at one and no more
SINGLE_WORKER_ONLY = {"pytfa"}


def cell_tag(fw: str, lvl: str, prep: bool, case: str, w: int, rep: int) -> str:
    """One name per cell, carrying the preprocessing state.

    The suffix is what keeps the reduction-on and reduction-off populations
    apart on disk and in the renderer. Records measured before the flag existed
    live in raw_parallel_before_noprep/ and are not read by anything.
    """
    return (f"{fw}__{case}__{lvl}__w{w}__r{rep}"
            f"__{'prep' if prep else 'noprep'}")


def probe_pytfa_parallelism() -> dict:
    """Call it and record what happens. The claim is categorical, so it is
    established by the exception itself and not by reading the source."""
    rec = {"record_kind": "pytfa_parallel_capability",
           "checked_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    try:
        from pytfa.analysis import parallel_variability_analysis
        rec["symbol_exists"] = True
        try:
            parallel_variability_analysis(None, kind="reactions", proc_num=4)
            rec["outcome"] = "returned without raising (unexpected)"
        except NotImplementedError as exc:
            rec["outcome"] = "NotImplementedError"
            rec["message"] = str(exc)[:300]
        except Exception as exc:                               # noqa: BLE001
            rec["outcome"] = type(exc).__name__
            rec["message"] = str(exc)[:300]
    except Exception as exc:                                   # noqa: BLE001
        rec["symbol_exists"] = False
        rec["outcome"] = f"import failed: {type(exc).__name__}: {exc}"
    try:
        import inspect

        from pytfa.analysis import variability_analysis
        src = inspect.getsource(variability_analysis)
        rec["sequential_loop_ignores_proc_num"] = (
            "proc_num" in src and "Pool" not in src)
    except Exception:                                          # noqa: BLE001
        pass
    return rec


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--timeout", type=float, default=5400.0)
    # The full sweep is 126 cells and Recon3D's are minutes each, so it does
    # not fit one measurement window. Scoping it lets the sweep be completed
    # in stages: a cell already written is not re-measured, because each stage
    # only plans the cases and repetitions it was asked for.
    ap.add_argument("--cases", nargs="*", default=CASES, choices=CASES,
                    help="restrict the sweep to these models")
    ap.add_argument("--reps", type=int, default=REPS,
                    help="repetitions per cell")
    ap.add_argument("--skip-existing", action="store_true",
                    help="do not re-measure a cell whose record already exists")
    ap.add_argument("--no-reduction-arm", dest="reduction_arm",
                    action="store_false",
                    help="omit the STRATA LP arm measured WITH the kernel-based "
                         "subset reduction. It is on by default: the reduction's "
                         "cost is serial and its saving parallel, so the two "
                         "curves diverge with worker count, and that divergence "
                         "is the point of the panel.")
    a = ap.parse_args()

    # Figures 4-6 are measured under their OWN phase. The follow-up
    # ledger spent 1,024 of its 1,200 calls and its binding cannot be
    # re-capped -- strata_ledger.bind refuses, which is what it is for.
    # See strata_ledger_figures for why this work supersedes rather
    # than continues the 14 September populations.
    import strata_ledger_figures as PL
    PL.start()
    if not PL.may_launch_numerical():
        raise SystemExit("the follow-up window is closed; renew it before measuring")

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "pytfa_capability.json").write_text(
        json.dumps(probe_pytfa_parallelism(), indent=2) + "\n")

    arms = CONTINUOUS_ARMS + THERMO_ARMS + (REDUCTION_ARMS if a.reduction_arm
                                            else [])
    plan = [(fw, lvl, prep, case, w, rep)
            for rep in range(a.reps) for case in a.cases
            for w in WORKERS
            for fw, lvl, prep in arms
            if not (fw in SINGLE_WORKER_ONLY and w != 1)]
    if a.skip_existing:
        before = len(plan)
        plan = [c for c in plan if not (OUT / f"{cell_tag(*c)}.json").exists()]
        print(f"skipping {before - len(plan)} cell(s) already measured",
              flush=True)
    print(f"{len(plan)} parallel cells planned "
          f"({PL.totals()['remaining']} ledger calls remaining)", flush=True)

    with open(LOG, "a") as log:
        for i, (fw, lvl, prep, case, w, rep) in enumerate(plan, 1):
            if not PL.may_launch_numerical():
                log.write(json.dumps({"event": "stopped_launching",
                                      "remaining": len(plan) - i + 1}) + "\n")
                print("stop-launching time reached", flush=True)
                break
            # "noprep"/"prep" is not decoration. Every comparative arm runs
            # with STRATA's kernel-based subset reduction OFF, because COBRApy
            # and pyTFA have no equivalent and a scaling curve must measure how
            # much independence each layer lets you have -- not how much work
            # one of them removed beforehand. REDUCTION_ARMS turns it back on
            # for the one arm that has it, so the two curves can be compared
            # directly. The tag carries which, so the two never mix.
            tag = cell_tag(fw, lvl, prep, case, w, rep)
            cmd = [sys.executable,
                   str(ROOT / "scripts/strata/benchmark/strata_measure_variability.py"),
                   "--framework", fw, "--case", case, "--level", lvl,
                   "--variable", "flux", "--workers", str(w),
                   "--rep", str(rep), "--policy", "strict",
                   "--out", str(OUT / f"{tag}.json")]
            # startswith, not ==. `milp_nothermo` is an integer level too,
            # and it fell through this test: on yeast it therefore ran all
            # 3,969 reactions -- 7,938 MILPs -- instead of the 100-target
            # sample every other integer cell uses. It exceeded the 5,400 s
            # subprocess timeout and took the whole sweep down with it (rc=1,
            # 5 of 124 cells measured). An integer cell is expensive per
            # target; that is exactly why the sample exists.
            if lvl.startswith("milp"):
                cmd += ["--limit", str(MILP_TARGET_LIMIT)]
            if prep:
                cmd += ["--fva-preprocessing"]
            t = time.monotonic()
            # A cell that runs over its timeout is ONE failed cell, not the end
            # of the sweep. Unwrapped, `subprocess.run(timeout=...)` raises
            # TimeoutExpired straight out of main(): that is how a single yeast
            # milp_nothermo cell -- running the full 3,969 reactions because the
            # target-limit test used `==` rather than `startswith` -- took 119
            # unmeasured cells down with it at cell 5 of 124.
            #
            # The limit bug is fixed, but the fragility was never the bug: any
            # cell can be slow, and a five-hour sweep must not depend on none of
            # them being. Recorded and stepped over, on the same principle the
            # VVA stream loop already applies -- a task that never ran must not
            # be counted as one that did.
            try:
                p = subprocess.run(cmd, capture_output=True, text=True,
                                   env=ENV, timeout=a.timeout)
                rec = {"tag": tag, "rc": p.returncode,
                       "wall_s": time.monotonic() - t}
                if p.returncode != 0:
                    rec["stderr_tail"] = p.stderr[-400:]
            except subprocess.TimeoutExpired:
                rec = {"tag": tag, "rc": "timeout", "wall_s": time.monotonic() - t,
                       "stderr_tail": f"exceeded --timeout of {a.timeout:.0f}s; "
                                      f"cell abandoned, sweep continues"}
            except Exception as e:                             # noqa: BLE001
                rec = {"tag": tag, "rc": "error", "wall_s": time.monotonic() - t,
                       "stderr_tail": f"{type(e).__name__}: {e}"[:400]}
            log.write(json.dumps(rec) + "\n")
            log.flush()
            print(f"[{i:3d}/{len(plan)}] {tag:42s} rc={rec['rc']!s:7s} "
                  f"{rec['wall_s']:8.2f}s", flush=True)
    t = PL.totals()
    print(f"ledger: {t['reserved_total']} reserved, {t['completed']} completed, "
          f"{t['failed']} failed", flush=True)
    # A sweep that stepped over failures must say so in its exit code, or
    # "rc=0" would mean "it finished" rather than "it measured what it planned".
    missing = [cell_tag(*c) for c in plan
               if not (OUT / f"{cell_tag(*c)}.json").exists()]
    if missing:
        print(f"{len(missing)} planned cell(s) produced no record, e.g. "
              f"{missing[:3]}", flush=True)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
