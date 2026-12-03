#!/usr/bin/env python
"""Drive the Figure 2 grid: fresh process per (arm, case, block, operation)."""
from __future__ import annotations
import json, os, subprocess, sys, time
from pathlib import Path

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "scripts" / "strata" / "benchmark"))
SLUG = "publication_panel_v1"
OUT = ROOT / "results/strata/benchmark/publication_panel/raw_fig2"
LOG = ROOT / "results/strata/benchmark/publication_panel/fig2_run_log.jsonl"

PRIMARY = ["cobra", "strata_compact"]
CONTROL_ARM, CONTROL_CASE = "strata_explicit", "PUB_EC"
OPS = ["first_solve", "bound_persistent", "bound_rebuild",
       "objective_persistent", "objective_rebuild"]
BLOCKS = 5
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")


def main() -> int:
    import argparse  # --help prints the description and starts nothing
    argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    import strata_ledger_fig123 as PL
    PL.start()
    cases = [c["case_id"] for c in json.loads(
        (ROOT / "configs/strata/benchmark/publication_panel/publication_panel_registry.json").read_text())]
    OUT.mkdir(parents=True, exist_ok=True)

    plan = []
    for block in range(BLOCKS):
        arms = PRIMARY if block % 2 == 0 else list(reversed(PRIMARY))
        for case in cases:
            for op in OPS:
                for arm in arms:
                    plan.append((arm, case, block, op))
                if case == CONTROL_CASE:
                    plan.append((CONTROL_ARM, case, block, op))

    print(f"{len(plan)} operation runs planned")
    with open(LOG, "a") as log:
        for i, (arm, case, block, op) in enumerate(plan, 1):
            if not PL.may_launch_numerical():
                log.write(json.dumps({"event": "stopped_launching",
                                      "remaining": len(plan) - i + 1}) + "\n")
                print("stop-launching time reached"); break
            f = OUT / f"{arm}__{case}__{op}__b{block}.json"
            t = time.monotonic()
            p = subprocess.run(
                [sys.executable, str(ROOT / "scripts/strata/benchmark/strata_measure_next_answer.py"),
                 "--arm", arm, "--case", case, "--block", str(block),
                 "--op", op, "--out", str(f), "--ledger", "fig123"],
                capture_output=True, text=True, env=ENV, timeout=900)
            rec = {"arm": arm, "case": case, "block": block, "op": op,
                   "rc": p.returncode, "wall_s": time.monotonic() - t}
            if p.returncode != 0:
                rec["stderr_tail"] = p.stderr[-500:]
            log.write(json.dumps(rec) + "\n"); log.flush()
            if i % 10 == 0 or p.returncode != 0:
                print(f"[{i:3d}/{len(plan)}] {arm:16s} {case:7s} {op:21s} "
                      f"b{block} rc={rec['rc']} {rec['wall_s']:6.2f}s", flush=True)
    t = PL.totals()
    print(f"ledger: {t['reserved_total']}/{PL.MAX_NATIVE_CALLS} reserved, "
          f"{t['completed']} completed, {t['failed']} failed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
