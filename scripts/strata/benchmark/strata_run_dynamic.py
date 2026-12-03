#!/usr/bin/env python
"""The Figure 5 measurement plan: sequential solving.

Every arm walks the same trajectory under the same law with the same step, so
the only thing that varies is how each one reaches the next problem from the
last. Runs are sequential and each cell is its own process, as everywhere else
in this panel.

Recon3D is absent by declaration, not by omission: it supplies no finite active
carbon-bearing uptake bound, and inventing a medium to give it one is exactly
what the controlling order forbids.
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
OUT = ROOT / "results/strata/benchmark/publication_panel/raw_dynamic"
LOG = ROOT / "results/strata/benchmark/publication_panel/dynamic_run_log.jsonl"

#: All nine arms, grouped by the problem class they drive. A sequential loop
#: is where the CLASS matters most: an LP step warm-starts from the previous
#: basis in a few pivots, an integer step may rebuild a search tree every time.
#: Reporting one "dynamic" number over both would average two machines.
ARMS = [
    # lp
    "cobra", "strata_rebuild", "strata_persistent",
    # milp_nothermo -- integrality without thermodynamics
    "pytfa_nothermo", "strata_nothermo_rebuild", "strata_nothermo",
    # milp -- the full thermodynamic formulation
    "pytfa", "strata_thermo_rebuild", "strata_thermo",
]
REPS = 3
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")


def eligible_cases() -> tuple[list[str], list[str]]:
    import strata_measure_dynamic as D
    live, absent = [], []
    for cid in D.REG:
        (live if D.substrate_of(cid) else absent).append(cid)
    return live, absent


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--timeout", type=float, default=5400.0)
    ap.add_argument("--arms", nargs="*", default=ARMS,
                    help="restrict to these arms")
    ap.add_argument("--cases", nargs="*", default=None,
                    help="restrict to these models")
    ap.add_argument("--reps", type=int, default=REPS)
    ap.add_argument("--skip-existing", action="store_true",
                    help="do not re-measure a cell whose record already exists")
    a = ap.parse_args()

    # Figure 6 runs under the figures phase; see strata_ledger_figures.
    import strata_ledger_figures as PL
    PL.start()
    if not PL.may_launch_numerical():
        raise SystemExit("the follow-up window is closed; renew it before measuring")

    live, absent = eligible_cases()
    OUT.mkdir(parents=True, exist_ok=True)
    if a.cases:
        live = [c for c in live if c in a.cases]
    plan = [(arm, case, rep) for rep in range(a.reps)
            for case in live for arm in a.arms]
    if a.skip_existing:
        before = len(plan)
        plan = [c for c in plan
                if not (OUT / f"{c[0]}__{c[1]}__r{c[2]}.json").exists()]
        print(f"skipping {before - len(plan)} cell(s) already measured",
              flush=True)
    print(f"{len(plan)} dynamic cells planned over {live}; "
          f"declared absent: {absent} (no finite carbon uptake)", flush=True)

    with open(LOG, "a") as log:
        for i, (arm, case, rep) in enumerate(plan, 1):
            if not PL.may_launch_numerical():
                log.write(json.dumps({"event": "stopped_launching",
                                      "remaining": len(plan) - i + 1}) + "\n")
                print("stop-launching time reached", flush=True)
                break
            tag = f"{arm}__{case}__r{rep}"
            t = time.monotonic()
            p = subprocess.run(
                [sys.executable,
                 str(ROOT / "scripts/strata/benchmark/strata_measure_dynamic.py"),
                 "--arm", arm, "--case", case, "--rep", str(rep),
                 "--out", str(OUT / f"{tag}.json")],
                capture_output=True, text=True, env=ENV, timeout=a.timeout)
            rec = {"tag": tag, "rc": p.returncode, "wall_s": time.monotonic() - t}
            if p.returncode != 0:
                rec["stderr_tail"] = p.stderr[-400:]
            log.write(json.dumps(rec) + "\n")
            log.flush()
            print(f"[{i:3d}/{len(plan)}] {tag:40s} rc={rec['rc']} "
                  f"{rec['wall_s']:8.2f}s", flush=True)
    t = PL.totals()
    print(f"ledger: {t['reserved_total']} reserved, {t['completed']} completed, "
          f"{t['failed']} failed", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
