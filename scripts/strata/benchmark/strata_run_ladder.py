#!/usr/bin/env python
"""The formulation ladder: what does each layer of the formulation cost?

Five arms on one biology, one solver profile, one evidence contract:

    cobra            COBRApy. Splits every reaction into forward and reverse,
                     so it sits at the SAME level as strata_compact -- 2N
                     columns, 2|S| nonzeros, identical dimensions.
    strata_no_split  one signed column per reaction. N columns, |S| nonzeros.
    strata_compact   the split LP. Dimensionally identical to COBRApy.
    strata_milp      directionality binaries, ZERO Gibbs rows.
    strata_tfba      the full thermodynamic MILP, on the case's own package.

Consecutive pairs isolate one thing each: no_split -> compact is the cost of
splitting; compact -> cobra is the cost of the framework at matched dimensions;
compact -> milp is the cost of integrality with no thermodynamic content;
milp -> tfba is the cost of the thermodynamics itself. None of those four is
separable from the others in an FBA-versus-TFA comparison.

Runs are sequential and arms are counterbalanced by block parity, as in the
first-answer grid.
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
OUT = ROOT / "results/strata/benchmark/publication_panel/raw_ladder"
LOG = ROOT / "results/strata/benchmark/publication_panel/ladder_run_log.jsonl"

LADDER = ["cobra", "strata_no_split", "strata_compact", "strata_milp", "strata_tfba"]
#: the thermodynamic level exists only where the case has its own package.
#: Empty since 2026-09-11: the yETFL yeast package was acquired, so all three
#: cases now carry one. A case is never given another organism's package.
NO_THERMO_PACKAGE: set[str] = set()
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
        arms = LADDER if block % 2 == 0 else list(reversed(LADDER))
        for case in cases:
            for arm in arms:
                if arm == "strata_tfba" and case in NO_THERMO_PACKAGE:
                    continue        # recorded as absent, never substituted
                plan.append((arm, case, block))

    print(f"{len(plan)} ladder runs planned", flush=True)
    with open(LOG, "a") as log:
        for i, (arm, case, block) in enumerate(plan, 1):
            if not PL.may_launch_numerical():
                log.write(json.dumps({"event": "stopped_launching",
                                      "remaining": len(plan) - i + 1}) + "\n")
                print("stop-launching time reached", flush=True)
                break
            f = OUT / f"{arm}__{case}__b{block}.json"
            t = time.monotonic()
            p = subprocess.run(
                [sys.executable, str(ROOT / "scripts/strata/benchmark/strata_measure_first_answer.py"),
                 "--arm", arm, "--case", case, "--block", str(block),
                 "--ledger", "fig123", "--out", str(f)],
                capture_output=True, text=True, env=ENV, timeout=1200)
            rec = {"arm": arm, "case": case, "block": block,
                   "rc": p.returncode, "wall_s": time.monotonic() - t}
            if p.returncode != 0:
                rec["stderr_tail"] = p.stderr[-500:]
            log.write(json.dumps(rec) + "\n"); log.flush()
            if i % 7 == 0 or p.returncode != 0:
                print(f"[{i:3d}/{len(plan)}] {arm:16s} {case:7s} b{block} "
                      f"rc={rec['rc']} {rec['wall_s']:7.2f}s", flush=True)
    t = PL.totals()
    print(f"ledger: {t['reserved_total']}/{PL.MAX_NATIVE_CALLS} reserved, "
          f"{t['completed']} completed, {t['failed']} failed", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
