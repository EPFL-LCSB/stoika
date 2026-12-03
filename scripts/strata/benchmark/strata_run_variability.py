#!/usr/bin/env python
"""The Figure 3 measurement plan: variability analyses, and what workers buy.

Three blocks, each answering one question.

    compare_lp    At the continuous level, on flux intervals, how does STRATA's
                  variability analysis compare with COBRApy's? Every reaction of
                  every model, one worker, so the comparison is about the cost
                  per independent problem and not about how many were run.

    compare_milp  At the thermodynamic level, against pyTFA. Fluxes, and then
                  the two families of variable that only exist because the
                  formulation carries thermodynamics -- log concentrations and
                  reaction Gibbs energies. A deterministic target sample is used
                  here and its size is recorded: an integer program per target
                  is expensive enough that varying every reaction of Recon3D
                  would dominate the whole figure.

    scaling       The same analysis at 1, 2, 4, 8, 16 workers. The problems are
                  independent by construction, so this measures how much of that
                  independence each layer actually lets you have.

Runs are sequential and each cell is its own process, as in the other panels.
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
OUT = ROOT / "results/strata/benchmark/publication_panel/raw_variability"
LOG = ROOT / "results/strata/benchmark/publication_panel/variability_run_log.jsonl"

CASES = ["PUB_EC", "PUB_SC", "PUB_HS"]
REPS_LP = 3
#: the integer arm is far dearer per target, so it gets fewer repeats
REPS_MILP = 2
#: an integer program per target: varying every reaction of every model here
#: would cost more than the rest of the chapter put together
MILP_TARGET_LIMIT = 100
#: the scaling sweep runs on one model so the curve is about workers, not size
SCALING_CASE = "PUB_EC"
WORKER_COUNTS = [1, 2, 4, 8, 16]

ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")


def cell(fw: str, case: str, level: str, var: str, workers: int,
         limit: int | None, rep: int, policy: str = "strict",
         source: str = "strata", prep: bool = False) -> tuple[str, list[str]]:
    # The tag carries the preprocessing state, so the reduction-on records
    # measured before 2026-09-21 keep their filenames and their evidence
    # rather than being overwritten by the like-for-like re-run.
    tag = (f"{fw}__{case}__{level}__{var}__{policy}__src{source}"
           f"__w{workers}__r{rep}" + ("__prep" if prep else "__noprep"))
    cmd = [sys.executable, str(ROOT / "scripts/strata/benchmark/strata_measure_variability.py"),
           "--framework", fw, "--case", case, "--level", level,
           "--variable", var, "--workers", str(workers), "--rep", str(rep),
           "--policy", policy, "--problem-source", source,
           "--out", str(OUT / f"{tag}.json")]
    if limit is not None:
        cmd += ["--limit", str(limit)]
    if prep:
        cmd += ["--fva-preprocessing"]
    return tag, cmd


#: how many endpoints the isolation arms drive
ISOLATE_LP_TARGETS = 400
ISOLATE_MILP_TARGETS = 60


def plan(blocks: set[str]) -> list[tuple[str, list[str]]]:
    out = []
    if "isolate" in blocks:
        # ONE problem, two execution paths. This is the block that isolates the
        # three-layer architecture from everything STRATA adds on top of pyTFA:
        # the matrix, the solver and the settings are identical, and the only
        # difference is how each framework gets from "maximise this variable" to
        # a solved model. Both formulations are used as the reference problem at
        # the integer level, so the result cannot be an artefact of whose
        # problem was chosen.
        for rep in range(2):
            for case in CASES:
                for path in ("native", "optlang"):
                    out.append(cell(path, case, "lp", "flux", 1,
                                    ISOLATE_LP_TARGETS, rep, "strict", "strata"))
                    for src in ("strata", "pytfa"):
                        out.append(cell(path, case, "milp", "flux", 1,
                                        ISOLATE_MILP_TARGETS, rep, "strict", src))
    if "compare_lp" in blocks:
        for rep in range(REPS_LP):
            for case in CASES:
                for fw in ("cobra", "strata"):
                    out.append(cell(fw, case, "lp", "flux", 1, None, rep))
    if "compare_milp" in blocks:
        # "compare_milp" meant two different comparisons at once, and the
        # ambiguity cost a measurement block. It is now an error, and the
        # caller must say which question is being asked.
        raise SystemExit(
            "ambiguous block 'compare_milp': say which MILP comparison.\n"
            "  compare_milp_nothermo -- FRAMEWORK comparison. Directionality\n"
            "      binaries, zero Gibbs rows, no thermodynamic variables on\n"
            "      either side. This is the like-for-like integer panel.\n"
            "  compare_milp_thermo   -- TFA comparison. Both arms carry\n"
            "      thermodynamics; only STRATA varies the thermodynamic\n"
            "      variables, because pyTFA's entry point varies reactions.")

    if "compare_milp_nothermo" in blocks:
        # The FRAMEWORK comparison at the integer level: the directionality
        # binaries and nothing thermodynamic, so what is being compared is how
        # each framework builds and drives a MILP -- not whose thermodynamic
        # curation is cheaper. Both arms carry the same binaries and zero
        # Gibbs rows; see arch_nothermo for what "no thermo" is made to mean
        # and for the refusal if any stripped column is still referenced.
        for rep in range(REPS_MILP):
            for case in CASES:
                # The same named policy on BOTH arms, twice: what pyTFA runs if
                # left alone, and the rigour this project reports under. Two
                # policies is the point -- one bar per framework would hide
                # which of the two effects the difference is.
                for policy in ("loose", "strict"):
                    out.append(cell("pytfa", case, "milp_nothermo", "flux", 1,
                                    MILP_TARGET_LIMIT, rep, policy))
                    out.append(cell("strata", case, "milp_nothermo", "flux", 1,
                                    MILP_TARGET_LIMIT, rep, policy))

    if "thermo_variables" in blocks:
        # The variables that exist ONLY because the formulation carries
        # thermodynamics: a log concentration per metabolite and a Gibbs
        # energy per constrained reaction. STRATA only -- pyTFA's entry point
        # varies reactions, so there is no comparator to run here.
        #
        # Its own block because Figure 4 needs these and nothing else from the
        # thermodynamic level: the framework panel is milp_nothermo, so
        # requiring the whole compare_milp_thermo block would make Figure 4
        # wait on 24 flux cells it does not use.
        # FLUX is in this list on purpose. The panel's claim is that the
        # thermodynamic formulation adds variable families FBA does not have,
        # and that claim is only legible next to the flux bar it is being
        # contrasted with. Flux at this level came from the scaling block
        # before, which sweeps ONE model -- so yeast9 and Recon3D had log
        # concentrations and Gibbs energies with no flux to compare them to.
        for rep in range(REPS_MILP):
            for case in CASES:
                for var in ("flux", "log_concentration", "dg_actual"):
                    out.append(cell("strata", case, "milp", var, 1,
                                    MILP_TARGET_LIMIT, rep, "strict"))

    if "compare_milp_thermo" in blocks:
        for rep in range(REPS_MILP):
            for case in CASES:
                for policy in ("loose", "strict"):
                    out.append(cell("pytfa", case, "milp", "flux", 1,
                                    MILP_TARGET_LIMIT, rep, policy))
                    out.append(cell("strata", case, "milp", "flux", 1,
                                    MILP_TARGET_LIMIT, rep, policy))
                # the thermodynamic-only variables live in their own block
                # ("thermo_variables"), because Figure 4 needs them without
                # the 24 flux cells that surround them here
    if "scaling" in blocks:
        for rep in range(2):
            for w in WORKER_COUNTS:
                out.append(cell("strata", SCALING_CASE, "lp", "flux", w, None, rep))
                out.append(cell("cobra", SCALING_CASE, "lp", "flux", w, None, rep))
                out.append(cell("strata", SCALING_CASE, "milp", "flux", w,
                                MILP_TARGET_LIMIT, rep))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--blocks", nargs="*",
                    default=["isolate", "compare_lp", "compare_milp_nothermo",
                             "thermo_variables", "compare_milp_thermo",
                             "scaling"])
    ap.add_argument("--timeout", type=float, default=5400.0)
    # Blocks overlap -- a cell can be required by two figures -- and a
    # measurement already on disk is not improved by being taken again.
    ap.add_argument("--skip-existing", action="store_true",
                    help="do not re-measure a cell whose record already exists")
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
    todo = plan(set(a.blocks))
    if a.skip_existing:
        before = len(todo)
        todo = [(tag, cmd) for tag, cmd in todo
                if not (OUT / f"{tag}.json").exists()]
        print(f"skipping {before - len(todo)} cell(s) already measured",
              flush=True)
    print(f"{len(todo)} variability cells planned "
          f"({PL.totals()['remaining']} ledger calls remaining)", flush=True)

    with open(LOG, "a") as log:
        for i, (tag, cmd) in enumerate(todo, 1):
            if not PL.may_launch_numerical():
                log.write(json.dumps({"event": "stopped_launching",
                                      "remaining_cells": len(todo) - i + 1}) + "\n")
                print("stop-launching time reached", flush=True)
                break
            t = time.monotonic()
            p = subprocess.run(cmd, capture_output=True, text=True, env=ENV,
                               timeout=a.timeout)
            rec = {"tag": tag, "rc": p.returncode, "wall_s": time.monotonic() - t}
            if p.returncode != 0:
                rec["stderr_tail"] = p.stderr[-400:]
            log.write(json.dumps(rec) + "\n")
            log.flush()
            print(f"[{i:3d}/{len(todo)}] {tag:58s} rc={rec['rc']} "
                  f"{rec['wall_s']:8.2f}s", flush=True)
    t = PL.totals()
    print(f"ledger: {t['reserved_total']} reserved, {t['completed']} completed, "
          f"{t['failed']} failed", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
