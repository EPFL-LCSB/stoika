#!/usr/bin/env python
"""Freeze the main campaign (spec section 6): write <main>/CAMPAIGN.json from the preparation manifest and the pilot.

Refuses unless (a) the ceilings are {U, U+1, U+3} of the frozen preparation-stage U, (b) the arm orders
computed by the driver equal the manifest's ``arm_orders_main``, and (c) the pilot ran under the same
campaign fingerprint (benchmark code, frozen bundles, manifest) as the code being frozen, i.e. the main
campaign runs exactly the code the pilot exercised; a code difference is accepted only when declared
with --post-pilot-change, and is then recorded file by file in CAMPAIGN.json.

Usage: python scripts/census/benchmark/fba_tfa/freeze_campaign.py --pilot results/census/fba_tfa_benchmark/pilot/run_1
"""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bench_common as bc  # noqa: E402
from driver import arm_order, campaign_fingerprint  # noqa: E402

ARMS = ["A", "B", "C", "D", "E"]
SEEDS = [0, 1, 2]
BUDGET_S, MEMORY_GIB, GLOBAL_S = 1800, 8, 21600
LAUNCH = "bash scripts/census/benchmark/fba_tfa/launch_campaign.sh results/census/fba_tfa_benchmark/main/CAMPAIGN.json"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pilot", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=bc.EXPERIMENT / "main")
    ap.add_argument("--post-pilot-change", default=None,
                    help="required when the code differs from the pilot's: what changed after the pilot and why")
    a = ap.parse_args()
    pilot = (bc.REPO / a.pilot).resolve() if not a.pilot.is_absolute() else a.pilot
    out = (bc.REPO / a.out).resolve() if not a.out.is_absolute() else a.out
    if (out / "CAMPAIGN.json").exists():
        raise SystemExit("CAMPAIGN.json exists: a frozen campaign is never rewritten")
    manifest = bc.load(bc.EXPERIMENT / "manifest.json")
    U = manifest["U"]["value"]
    ceilings = [U, U + 1, U + 3]
    if ceilings != manifest["U"]["C_values_main"]:
        raise SystemExit("ceilings differ from the manifest's C_values_main")
    orders = {f"C{c}_s{s}": arm_order(ARMS, c, s, bc.EXPERIMENT_TAG) for s in SEEDS for c in ceilings}
    if orders != manifest["arm_orders_main"]:
        raise SystemExit("arm orders differ from the manifest's arm_orders_main")
    fp = campaign_fingerprint("core")
    pplan = bc.load(pilot / "plan.json")
    old = pplan["fingerprint"]
    changed = sorted(k for k in set(old["code_sha256"]) | set(fp["code_sha256"])
                     if old["code_sha256"].get(k) != fp["code_sha256"].get(k))
    inputs_same = all(old.get(k) == fp.get(k) for k in ("family", "bundles_sha256", "manifest_sha256"))
    if not inputs_same:
        raise SystemExit("frozen bundles or manifest differ from the pilot's: re-run the pilot")
    if changed and not a.post_pilot_change:
        raise SystemExit(f"code differs from the pilot's ({changed}); declare it with --post-pilot-change")
    post_pilot = {"changed_files": changed, "declaration": a.post_pilot_change,
                  "pilot_code_sha256": {k: old["code_sha256"].get(k) for k in changed},
                  "frozen_code_sha256": {k: fp["code_sha256"].get(k) for k in changed}} if changed else None
    pstatus = bc.load(pilot / "status.json")
    git = lambda *c: subprocess.run(["git", *c], cwd=bc.REPO, capture_output=True, text=True).stdout.strip()  # noqa: E731
    campaign = {
        "experiment": bc.EXPERIMENT_TAG, "frozen_utc": bc.utc(), "stage": "main campaign, frozen after the pilot",
        "frozen_at_git_head": git("rev-parse", "HEAD"), "git_branch": git("rev-parse", "--abbrev-ref", "HEAD"),
        "git_status_porcelain_at_freeze": git("status", "--porcelain"),
        "family": "core", "family_label": manifest["plan"]["main"]["family"],
        "U": manifest["U"], "ceilings": ceilings, "seeds": SEEDS, "arms": ARMS,
        "threads": 1, "execution": "sequential, one run at a time; each run is one process group",
        "budget_s_per_run": BUDGET_S, "memory_gib": MEMORY_GIB,
        "memory_policy": "RLIMIT_AS = 8 GiB on every process of the run group, plus a monitor of the summed group RSS "
                         "(exceeding it = memory_failure)",
        "deadline_scope": "the run's process group, including proof export, cvc5 and Ethos; the runner stops "
                          "starting work 3 s before the group deadline to write its summary",
        "global_limit_s": GLOBAL_S,
        "global_limit_semantics": "driver wall time summed over every invocation of this campaign folder "
                                  "(global_clock.json); a resume never restarts it. A run starts only if the "
                                  "remaining global budget is at least its full 1,800 s; otherwise not_started. "
                                  "Raising the global limit later is a declared extension that applies to every "
                                  "not-started run alike and is logged as global_limit_changed",
        "search_count_cap": None,
        "order_seed": bc.EXPERIMENT_TAG,
        "block_order": [f"C{c}_s{s}" for s in SEEDS for c in ceilings],
        "arm_order_rule": "within each (C, seed) block, arms sorted by sha256('<order_seed>|C|seed|arm')",
        "arm_orders": orders,
        "planned_runs": [f"C{c}_s{s}_{arm}" for s in SEEDS for c in ceilings for arm in orders[f"C{c}_s{s}"]],
        "B_dependency_on_A": "none: B runs its own standalone FBA enumeration inside its own 1,800 s run, then the "
                             "existential fixed-pattern TFA filter and its verification; nothing is reused from A, "
                             "so B's cost is the full enumeration + filtering + proof cost of one run",
        "warm_starts": "none (no cross-arm witnesses, unions or exclusion caches)",
        "disclosed_differences": [
            "A rejected witness (exact validation fails) ends arms A, C, D, E and B's enumeration stage with status "
            "rejected_witness; inside B's filter it marks only that support unresolved",
            "BLAS threading stays at its default during model construction (single-thread BLAS changes the "
            "canonical rebuild in the last bits; implementation_decisions.json); z3 and cvc5 run single-threaded",
        ],
        "campaign_fingerprint": fp,
        "pilot": {"folder": str(pilot.relative_to(bc.REPO)), "fingerprint_digest": pplan["fingerprint"]["digest"],
                  "status": pstatus["runs"]},
        "post_pilot_code_change": post_pilot,
        "checkpoints": "events.jsonl of every run is fsynced after every query; final.json after every run; "
                       "status.json and global_clock.json by the driver; attempt_ledger.jsonl is append-only",
        "terminal_markers": {"DONE.json": "driver finished: every run has a final record (finished) or the global "
                                          "limit stopped the rest (global_limit_reached); per-run status table",
                             "FAILED.json": "driver crashed or the supervisor was terminated"},
        "launch_command": LAUNCH, "resume_command": LAUNCH,
    }
    bc.save(out / "CAMPAIGN.json", campaign)
    print(out / "CAMPAIGN.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
