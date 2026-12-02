#!/usr/bin/env python
"""Freeze a declared sensitivity campaign: write <variant folder>/CAMPAIGN_<variant>.json.

Refuses unless
  (a) the declaration (manifest_<variant>.json) exists and its settings are the ones frozen here: arms,
      ceilings equal to the frozen PRIMARY ceilings (main/CAMPAIGN.json; not recomputed), seeds, limits,
      order seed, arm orders recomputed by the primary driver's rule, planned runs;
  (b) the primary benchmark code is byte-identical to the frozen primary campaign (its fingerprint digest
      is recomputed and compared), so the primary campaign stays resumable;
  (c) the smoke check ran under the campaign fingerprint being frozen (sensitivity code + primary code +
      bundles + both manifests); a difference is accepted only when declared with --post-smoke-change and
      is then recorded; no smoke run may end in runner_error or memory_failure;
  (d) the working tree is clean (the frozen code is the commit recorded as frozen_at_git_head).

Usage (from the repository root):
  python scripts/census/benchmark/fba_tfa_sensitivity/freeze_sensitivity.py --variant debris0 \
      --smoke results/census/fba_tfa_benchmark/sensitivity_debris0/smoke
"""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sens_family as sf  # noqa: E402
import bench_common as bc  # noqa: E402
from sens_driver import primary_fingerprint, variant_campaign_fingerprint  # noqa: E402
from driver import arm_order  # noqa: E402


def git(*cmd) -> str:
    return subprocess.run(["git", *cmd], cwd=bc.REPO, capture_output=True, text=True, check=True).stdout.strip()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variant", required=True, choices=sorted(sf.VARIANTS))
    ap.add_argument("--smoke", type=Path, required=True)
    ap.add_argument("--post-smoke-change", default=None,
                    help="required when the code differs from the smoke check's: what changed and why")
    a = ap.parse_args()
    folder = sf.variant_folder(a.variant)
    out = folder / f"CAMPAIGN_{a.variant}.json"
    if out.exists():
        raise SystemExit(f"{out.name} exists: a frozen campaign is never rewritten")
    smoke = (bc.REPO / a.smoke).resolve() if not a.smoke.is_absolute() else a.smoke
    man = bc.load(sf.manifest_path(a.variant))
    s = man["settings"]
    primary = bc.load(bc.EXPERIMENT / "main" / "CAMPAIGN.json")
    if s["ceilings"] != primary["ceilings"]:
        raise SystemExit("declared ceilings differ from the frozen primary ceilings")
    orders = {f"C{c}_s{k}": arm_order(s["arms"], c, k, s["order_seed"]) for k in s["seeds"] for c in s["ceilings"]}
    if orders != s["arm_orders"]:
        raise SystemExit("arm orders differ from the declaration")
    blocks = [f"C{c}_s{k}" for k in s["seeds"] for c in s["ceilings"]]
    planned = [f"{b}_{arm}" for b in blocks for arm in orders[b]]
    if planned != s["planned_runs"] or blocks != s["block_order"]:
        raise SystemExit("planned runs differ from the declaration")
    pfp = primary_fingerprint()
    if pfp["digest"] != primary["campaign_fingerprint"]["digest"]:
        raise SystemExit("primary benchmark code, bundles or manifest differ from the frozen primary campaign")
    family = sf.family_name(a.variant)
    fp = variant_campaign_fingerprint(family)
    splan = bc.load(smoke / "plan.json")
    sfp = splan["fingerprint"]
    changed = None
    if sfp["digest"] != fp["digest"]:
        if not a.post_smoke_change:
            raise SystemExit("the code or declaration differs from the smoke check's; declare it with --post-smoke-change")
        changed = {"declaration": a.post_smoke_change,
                   "changed_files": sorted(k for k in set(fp["variant_code_sha256"]) | set(sfp.get("variant_code_sha256", {}))
                                           if fp["variant_code_sha256"].get(k) != sfp.get("variant_code_sha256", {}).get(k)),
                   "smoke_fingerprint": sfp, "frozen_fingerprint_digest": fp["digest"]}
    status = []
    for run in splan["runs"]:
        fin = smoke / "runs" / run["run_id"] / "final.json"
        if not fin.exists():
            raise SystemExit(f"smoke run {run['run_id']} has no final record")
        f = bc.load(fin)
        status.append({"run_id": run["run_id"], "state": f["status"], "wall_sec": f["driver"]["wall_sec"],
                       "union_complete": f["summary"].get("union", {}).get("complete"),
                       "union_evidence": f["summary"].get("union", {}).get("evidence")})
    bad = [r for r in status if r["state"] in ("runner_error", "memory_failure")]
    if bad:
        raise SystemExit(f"smoke runs failed: {bad}")
    porcelain = git("status", "--porcelain")
    if porcelain:
        raise SystemExit("working tree not clean: commit the code before freezing\n" + porcelain)
    head = git("rev-parse", "HEAD")
    rel = str(out.relative_to(bc.REPO))
    launch = f"bash scripts/census/benchmark/fba_tfa_sensitivity/launch_sensitivity.sh {rel}"
    campaign = {
        "experiment": bc.EXPERIMENT_TAG, "stage": f"sensitivity campaign {a.variant}, frozen after the smoke check",
        "label": man["label"], "condition": man["condition"], "family": family, "family_variant": a.variant,
        "declaration": {"addendum": man["addendum"], "manifest": str(sf.manifest_path(a.variant).relative_to(bc.REPO)),
                        "manifest_sha256": bc.sha256_file(sf.manifest_path(a.variant)),
                        "declared_at_git_head": man["declared_at_git_head"]},
        "family_fingerprints": {k: man["family"][k] for k in ("fba_family_sha256", "primary_tfa_family_sha256",
                                                              "variant_tfa_family_sha256")},
        "change_set": man["family"]["change_set"],
        "fba_arms_not_rerun": man["fba_arms_not_rerun"],
        "arms": s["arms"], "ceilings": s["ceilings"], "ceilings_source": s["ceilings_source"], "seeds": s["seeds"],
        "threads": 1, "execution": s["execution"], "budget_s_per_run": s["budget_s_per_run"],
        "deadline_scope": primary["deadline_scope"], "memory_gib": s["memory_gib"], "memory_policy": primary["memory_policy"],
        "global_limit_s": s["global_limit_s"], "global_limit_semantics": primary["global_limit_semantics"],
        "order_seed": s["order_seed"], "arm_order_rule": s["arm_order_rule"], "arm_orders": orders,
        "block_order": blocks, "planned_runs": planned, "worst_case_note": s["worst_case_note"],
        "B_dependency_on_A": primary["B_dependency_on_A"], "warm_starts": s["warm_starts"],
        "evidence_and_proof_policy": s["evidence_and_proof_policy"], "search_count_cap": None,
        "disclosed_differences": primary["disclosed_differences"] + [
            "FBA arms A and E are not run in this family: the FBA family and its query fingerprints are the primary ones"],
        "campaign_fingerprint": fp,
        "primary_campaign_fingerprint_digest": {"recomputed": pfp["digest"], "frozen": primary["campaign_fingerprint"]["digest"],
                                                "identical": True},
        "smoke": {"folder": str(smoke.relative_to(bc.REPO)), "fingerprint_digest": sfp["digest"], "status": status,
                  "purpose": "plumbing, ledger and statuses only; not a result"},
        "post_smoke_code_change": changed,
        "frozen_at_git_head": head, "git_branch": git("rev-parse", "--abbrev-ref", "HEAD"),
        "git_status_porcelain_at_freeze": porcelain, "frozen_utc": bc.utc(),
        "checkpoints": primary["checkpoints"], "terminal_markers": primary["terminal_markers"],
        "launch_command": launch, "resume_command": launch,
        "launch_gate": "not launched at freeze: a separate pre-launch check runs first",
    }
    bc.save(out, campaign)
    print(out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
