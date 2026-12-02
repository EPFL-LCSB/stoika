#!/usr/bin/env python
"""Driver of the final targeted diagnostic batch (debris0): the supports of MANIFEST.json, sequentially.

Each support runs through the primary ``driver.execute`` (unchanged; its ``RUNNER`` is pointed at
``fd_runner.py``): own process group, RLIMIT_AS + summed group-RSS monitor, the whole group killed at the
support's budget. The support budget is min(1,800 s, batch budget left), so the 10,800 s batch limit is
enforced on the process groups as well. No retries, seeds, variants or extra queries.

Dynamic skip (declared in MANIFEST.json before execution): a support selected only for the participation
of named reactions is skipped at its turn when every one of those reactions already has a validated W
witness from an earlier support of this batch. Size-34 supports are never skipped this way.

Writes (all under the batch folder): ``ledger.jsonl`` (append-only), ``runs/<run_id>/`` (the primary
run files: request, events, calls, final, samples, result), ``runs/<run_id>/outcome.json``,
``RUNNING.json`` and, at the end, ``DONE.json`` (or ``FAILED.json``).

Usage (from the repository root): python <batch>/code/fd_driver.py --manifest <batch>/MANIFEST.json
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import sys
import time
import traceback

CODE = Path(__file__).resolve().parent
REPO = CODE.parents[4]
SENS = REPO / "scripts" / "census" / "benchmark" / "fba_tfa_sensitivity"
sys.path.insert(0, str(SENS))
import sens_family as sf  # noqa: E402,F401  (puts the primary benchmark folder on sys.path)
import bench_common as bc  # noqa: E402
import driver as primary_driver  # noqa: E402

RUNNER = CODE / "fd_runner.py"
MIN_START_SEC = 60.0  # a support is not started with less batch budget than this


def outcome_of(folder: Path, final: dict) -> dict:
    """Per-support outcome from the run's own events (W / Q-negative / U / unresolved)."""
    ev = bc.read_jsonl(folder / "events.jsonl")
    filt = next((e for e in ev if e["event"] == "filter"), None)
    fq = next((e for e in ev if e["event"] == "filter_qualification"), None)
    fquery = next((e for e in ev if e["event"] == "filter_query"), None)
    loaded = next((e for e in ev if e["event"] == "family_loaded"), None)
    err = next((e.get("error") for e in ev if e["event"] == "runner_error"), None)
    defects = [e for e in ev if e["event"] in {"defect", "rejected_witness", "truncated_line"}]
    outcome, evidence, witness, proof = "unresolved", None, None, None
    if filt and filt.get("result") == "feasible":
        outcome, evidence = "W", "W (exactly validated rational witness, pattern + FBA nesting)"
        witness = {"witnesses_jsonl": "witnesses.jsonl", "worker_point_file": filt.get("point_file")}
    elif filt and filt.get("result") == "z3_unsat_single_engine":
        label = (fq or {}).get("label")
        proof = {"proof_file": (fq or {}).get("proof_file"), "ethos": (fq or {}).get("ethos"),
                 "proof_bytes": (fq or {}).get("proof_bytes"), "cvc5_status": (fq or {}).get("cvc5_status"),
                 "qualification_label": label, "reason": (fq or {}).get("reason")}
        if label == "qualified_negative":
            outcome, evidence = "Q-negative", "Q (z3 UNSAT + cvc5 UNSAT + CPC proof checked by Ethos)"
        elif label in {"exact_point", "contradiction", "rejected_witness"}:
            outcome, evidence = "unresolved", "defect: " + str(label)
        else:
            outcome, evidence = "U", "U (z3 UNSAT, single engine; qualification did not finish: " + \
                str((fq or {}).get("reason") or "not reached") + ")"
    summary = final.get("summary") or {}
    return {"run_id": final["run_id"], "outcome": outcome, "evidence_level": evidence,
            "driver_status": final["status"], "returncode": final["returncode"], "runner_error": err,
            "elapsed_wall_sec_end_to_end": final["driver"]["wall_sec"],
            "budget_s": final["budget_s"], "witness": witness, "proof": proof,
            "existential_query": {k: (fquery or {}).get(k) for k in ("status", "native_sec", "process_wall_sec",
                                                                       "query_sha256", "reason_unknown",
                                                                       "killed_at_deadline")},
            "family_loaded": {k: (loaded or {}).get(k) for k in ("fba_family_sha256", "tfa_family_sha256", "wall_sec")},
            "cost_components": summary.get("cost"), "counts": summary.get("counts"),
            "cost_note": summary.get("cost_note"), "defects": defects}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", type=Path, required=True)
    a = ap.parse_args()
    t_batch = time.monotonic()
    manifest_path = a.manifest.resolve()
    out = manifest_path.parent
    ledger = out / "ledger.jsonl"
    try:
        m = bc.load(manifest_path)
        budgets = m["budgets"]
        per_support, batch = float(budgets["per_support_s"]), float(budgets["batch_s"])
        for rel, digest in m["code"]["diagnostic_code_sha256"].items():
            if bc.sha256_file(out / rel) != digest:
                raise ValueError("diagnostic code differs from MANIFEST.json: " + rel)
        primary_driver.RUNNER = RUNNER
        bc.save(out / "RUNNING.json", {"pid": os.getpid(), "pgid": os.getpgid(0), "sid": os.getsid(0),
                                       "start_utc": bc.utc(), "manifest_sha256": bc.sha256_file(manifest_path)})
        bc.append_jsonl(ledger, {"utc": bc.utc(), "event": "batch_started", "manifest_sha256": bc.sha256_file(manifest_path),
                                 "per_support_s": per_support, "batch_s": batch, "pid": os.getpid()})
        confirmed: set = set()
        rows = []
        for s in m["supports"]:
            used = time.monotonic() - t_batch
            row = {"run_id": s["run_id"], "position_seed0": s["position_seed0"], "size": s["size"],
                   "support_sha256": s["support_sha256"], "selected_for": s["selected_for"]}
            if s.get("skip_at_freeze"):
                row.update(outcome="skipped", reason=s["skip_at_freeze"])
            elif s["target_reactions"] and not s["size_34"] and set(s["target_reactions"]) <= confirmed:
                row.update(outcome="skipped", reason="dynamic skip: every target reaction " +
                           ",".join(s["target_reactions"]) + " already has a W witness from this batch")
            elif batch - used < MIN_START_SEC:
                row.update(outcome="not_started", reason=f"batch budget left {batch - used:.1f} s < {MIN_START_SEC} s")
            else:
                budget = min(per_support, batch - used)
                run = {"run_id": s["run_id"], "arm": "B", "ceiling": m["query"]["ceiling"], "seed": m["query"]["seed"],
                       "budget_s": budget, "memory_gib": budgets["memory_gib"], "family": m["family"]["name"],
                       "members": s["members"], "support_id": s["support_id"], "support_sha256": s["support_sha256"],
                       "position_seed0": s["position_seed0"], "query_sha256": s["query_sha256"],
                       "fba_family_sha256": m["family"]["fba_family_sha256"],
                       "tfa_family_sha256": m["family"]["tfa_family_sha256"]}
                final = primary_driver.execute(run, out, ledger, fingerprint_digest=m["manifest_digest"])
                res = outcome_of(out / "runs" / s["run_id"], final)
                bc.save(out / "runs" / s["run_id"] / "outcome.json", res)
                row.update(outcome=res["outcome"], evidence_level=res["evidence_level"],
                           elapsed_wall_sec=res["elapsed_wall_sec_end_to_end"], budget_s=budget,
                           driver_status=res["driver_status"])
                if res["outcome"] == "W":
                    confirmed |= set(s["members"])
            bc.append_jsonl(ledger, {"utc": bc.utc(), "event": "support_done", **row})
            rows.append(row)
        bc.save(out / "DONE.json", {"utc": bc.utc(), "batch_wall_sec": time.monotonic() - t_batch,
                                    "batch_budget_s": batch, "rows": rows,
                                    "manifest_sha256": bc.sha256_file(manifest_path)})
        bc.append_jsonl(ledger, {"utc": bc.utc(), "event": "batch_finished", "wall_sec": time.monotonic() - t_batch})
        return 0
    except Exception as exc:  # recorded, never hidden
        bc.save(out / "FAILED.json", {"utc": bc.utc(), "error": repr(exc), "traceback": traceback.format_exc(),
                                      "batch_wall_sec": time.monotonic() - t_batch})
        bc.append_jsonl(ledger, {"utc": bc.utc(), "event": "batch_failed", "error": repr(exc)})
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
