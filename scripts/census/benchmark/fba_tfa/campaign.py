#!/usr/bin/env python
"""Supervisor of one frozen benchmark campaign: runs driver.py as CAMPAIGN.json states, writes terminal markers.

Started detached by ``launch_campaign.sh`` (``setsid -f``: own session, so pid = pgid).
In the campaign folder (the folder of CAMPAIGN.json, which is also the driver's --out) it writes
  RUNNING.json  pid, process-group id and start time of this supervisor, the driver command and log,
                the CAMPAIGN.json sha256;
  DONE.json     the driver returned 0: reason ``finished`` (every planned run has a final record) or
                ``global_limit_reached`` (some runs not started), with the per-run status table;
  FAILED.json   the driver exited non-zero or the supervisor raised or was terminated (SIGTERM/SIGINT;
                the current run's process group, read from the ledger, is terminated too).
Markers of an earlier launch are renamed to <NAME>.prev_<k>.json (kept). A launch is refused while a
recorded supervisor of the same campaign is still alive. Resume = the same launch command; the driver
skips runs with a final record, keeps interrupted attempts, and counts the global limit cumulatively.

Usage: python scripts/census/benchmark/fba_tfa/campaign.py --campaign <dir>/CAMPAIGN.json
"""
from __future__ import annotations

import argparse
from collections import Counter
import os
from pathlib import Path
import signal
import subprocess
import sys
import traceback

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bench_common as bc  # noqa: E402

DRIVER = Path(__file__).resolve().parent / "driver.py"
MARKERS = ("RUNNING", "DONE", "FAILED")


def driver_command(c: dict, folder: Path) -> list[str]:
    return [sys.executable, str(DRIVER), "--arms", ",".join(c["arms"]),
            "--ceilings", ",".join(str(x) for x in c["ceilings"]), "--seeds", ",".join(str(x) for x in c["seeds"]),
            "--budget-s", str(c["budget_s_per_run"]), "--memory-gib", str(c["memory_gib"]),
            "--global-limit-s", str(c["global_limit_s"]), "--order-seed", c["order_seed"],
            "--family", c["family"], "--out", str(folder)]


def _alive_supervisor(folder: Path) -> dict | None:
    import psutil
    f = folder / "RUNNING.json"
    if not f.exists() or (folder / "DONE.json").exists() or (folder / "FAILED.json").exists():
        return None
    rec = bc.load(f)
    try:
        p = psutil.Process(rec["pid"])
        return rec if abs(p.create_time() - rec["create_time"]) < 1.0 else None
    except (psutil.Error, KeyError):
        return None


def _rotate(folder: Path) -> list[str]:
    moved = []
    for name in MARKERS:
        f = folder / f"{name}.json"
        if f.exists():
            k = len(list(folder.glob(f"{name}.prev_*.json")))
            f.rename(folder / f"{name}.prev_{k}.json")
            moved.append(f"{name}.prev_{k}.json")
    return moved


def _open_run_group(ledger: Path, start: int) -> dict | None:
    """The last run_started without a later run_finished (the run in flight), from the ledger lines
    written after ``start`` (this launch only: a process-group id of an earlier launch may be reused)."""
    if not ledger.exists():
        return None
    open_runs: dict = {}
    for e in bc.read_jsonl(ledger)[start:]:
        if e["event"] == "run_started":
            open_runs[e["run_id"]] = e
        elif e["event"] == "run_finished":
            open_runs.pop(e["run_id"], None)
    return list(open_runs.values())[-1] if open_runs else None


def _table(folder: Path) -> dict:
    st = bc.load(folder / "status.json") if (folder / "status.json").exists() else {"runs": []}
    return {"status_table": st["runs"], "state_counts": dict(Counter(r["state"] for r in st["runs"])),
            "global_used_s": st.get("global_used_s"), "global_limit_s": st.get("global_limit_s")}


def main() -> int:
    import psutil
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--campaign", type=Path, required=True)
    a = ap.parse_args()
    campaign_file = a.campaign.resolve()
    folder = campaign_file.parent
    c = bc.load(campaign_file)
    live = _alive_supervisor(folder)
    if live:
        raise SystemExit(f"campaign already running: supervisor pid {live['pid']} (RUNNING.json)")
    rotated = _rotate(folder)
    (folder / "logs").mkdir(exist_ok=True)
    stamp = bc.utc().replace(":", "").replace("-", "")
    log = folder / "logs" / f"driver_{stamp}.log"
    cmd = driver_command(c, folder)
    resume = c.get("resume_command")
    me = psutil.Process(os.getpid())
    bc.save(folder / "RUNNING.json", {
        "utc": bc.utc(), "pid": os.getpid(), "pgid": os.getpgid(0), "sid": os.getsid(0),
        "create_time": me.create_time(), "campaign": str(campaign_file.relative_to(bc.REPO)),
        "campaign_sha256": bc.sha256_file(campaign_file), "driver_command": cmd, "driver_log": str(log.relative_to(bc.REPO)),
        "rotated_markers": rotated, "resume_command": resume,
        "stop": "kill -TERM -<pgid> (this supervisor's group); the supervisor then terminates the run group in flight"})
    proc = None
    stopping = {"signal": None}

    def stop(signum, _frame):
        stopping["signal"] = signal.Signals(signum).name
        if proc is not None and proc.poll() is None:
            proc.terminate()

    signal.signal(signal.SIGTERM, stop)
    signal.signal(signal.SIGINT, stop)
    rc, error = None, None
    ledger = folder / "attempt_ledger.jsonl"
    ledger_start = len(bc.read_jsonl(ledger)) if ledger.exists() else 0
    try:
        with log.open("w") as stream:
            proc = subprocess.Popen(cmd, cwd=bc.REPO, stdout=stream, stderr=subprocess.STDOUT)
            rc = proc.wait()
    except Exception as exc:  # recorded in FAILED.json, never hidden
        error = {"error": repr(exc), "traceback": traceback.format_exc()}
    in_flight = None
    if stopping["signal"] or rc != 0:
        in_flight = _open_run_group(ledger, ledger_start)
        if in_flight:
            from stoika.utils.run_ownership import terminate_process_group
            try:
                os.killpg(in_flight["pgid"], 0)
                in_flight = {**in_flight, "terminated": terminate_process_group(in_flight["pgid"], grace_sec=2.0)}
            except ProcessLookupError:
                in_flight = {**in_flight, "terminated": "group already gone"}
    base = {"utc": bc.utc(), "campaign_sha256": bc.sha256_file(campaign_file), "driver_returncode": rc,
            "driver_log": str(log.relative_to(bc.REPO)), "resume_command": resume, **_table(folder)}
    if rc == 0 and not stopping["signal"] and error is None:
        reason = "global_limit_reached" if base["state_counts"].get("not_started") else "finished"
        bc.save(folder / "DONE.json", {**base, "reason": reason})
        return 0
    tail = log.read_text(errors="replace").splitlines()[-40:] if log.exists() else []
    bc.save(folder / "FAILED.json", {**base, "reason": ("terminated_by_" + stopping["signal"]) if stopping["signal"]
                                     else ("supervisor_error" if error else "driver_nonzero_exit"),
                                     "error": error, "driver_log_tail": tail, "run_in_flight": in_flight})
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
