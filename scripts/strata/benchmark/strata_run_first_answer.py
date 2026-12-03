#!/usr/bin/env python
"""Drive the Figure 1C grid: fresh process per run, arms counterbalanced.

Runs are strictly sequential. The order allows two physical-core slots but
requires competing arms to be benchmarked sequentially, and a timing taken while
another timing is running is not a timing. BLAS/OpenMP are pinned to one thread
in the child environment for the same reason.

Counterbalancing is by block parity: in even blocks COBRApy runs first, in odd
blocks STRATA does. A fixed order would confound the arm with whatever the
machine does to the first process of a pair.
"""

from __future__ import annotations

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
OUT = ROOT / "results/strata/benchmark/publication_panel/raw_fig1"
LOG = ROOT / "results/strata/benchmark/publication_panel/fig1_run_log.jsonl"

PRIMARY = ["cobra", "strata_compact"]
SUPPORTING = ["strata_explicit"]
BLOCKS = 5

ENV = dict(os.environ,
           OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
           NUMEXPR_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")


#: Figures 2 and 3 are being re-measured on the declared medium, which is new
#: work on a new footing, so it is booked against its own phase rather than a
#: closed one.
LEDGER = "fig123"


def one(arm: str, case: str, block: int) -> dict:
    out = OUT / f"{arm}__{case}__b{block}.json"
    cmd = [sys.executable, str(ROOT / "scripts/strata/benchmark/strata_measure_first_answer.py"),
           "--arm", arm, "--case", case, "--block", str(block), "--out", str(out),
           "--ledger", LEDGER]
    t = time.monotonic()
    p = subprocess.run(cmd, capture_output=True, text=True, env=ENV, timeout=900)
    rec = {"arm": arm, "case": case, "block": block, "rc": p.returncode,
           "wall_s": time.monotonic() - t, "out": str(out.relative_to(ROOT))}
    if p.returncode != 0:
        rec["stderr_tail"] = p.stderr[-600:]
    return rec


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
            for arm in arms + SUPPORTING:
                plan.append((arm, case, block))

    print(f"{len(plan)} runs planned "
          f"({len(cases)}x{len(PRIMARY)}x{BLOCKS} primary + "
          f"{len(cases)}x{len(SUPPORTING)}x{BLOCKS} supporting)")
    with open(LOG, "a") as log:
        for i, (arm, case, block) in enumerate(plan, 1):
            if not PL.may_launch_numerical():
                print("stop-launching time reached; remaining runs not started")
                log.write(json.dumps({"event": "stopped_launching",
                                      "remaining": len(plan) - i + 1}) + "\n")
                break
            rec = one(arm, case, block)
            log.write(json.dumps(rec) + "\n"); log.flush()
            print(f"[{i:3d}/{len(plan)}] {arm:16s} {case:8s} b{block} "
                  f"rc={rec['rc']} {rec['wall_s']:6.2f}s")
    t = PL.totals()
    print(f"ledger: {t['reserved_total']}/{PL.MAX_NATIVE_CALLS} reserved, "
          f"{t['completed']} completed, {t['failed']} failed, "
          f"{t['never_started']} never started")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
