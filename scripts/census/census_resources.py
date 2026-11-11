#!/usr/bin/env python
"""
Decide what a run's resource use actually was, from its own records.

The 2026-09-11 phase reported "2 processes observed" for several arms and
flagged them as possible hidden parallelism.  A parent process plus one solver
child is NOT two productive workers, and a process count cannot tell the two
apart.  The decisive evidence is whether two native solves from *different
process ids* were ever in flight at the same time.

Inputs are the records the run already writes:

* the per-solve trace (``STOIKA_MILP_TRACE_DIR``), one JSONL line per
  ``GurobiInterface.optimize`` call, carrying ``t_start_unix``, ``wall_sec`` and
  a pid-tagged filename;
* the arm's captured log, in which the engine itself prints
  ``Threads per worker = N (from solver_config)`` and the worker ids it spawned.

Nothing here re-solves anything.
"""

from __future__ import annotations

import json
from pathlib import Path
import re
from typing import Any


def event_id(trace_file: Path, line_no: int, rec: dict[str, Any]) -> str:
    """One unique id per native call, stable across re-reads of the trace."""
    pid = trace_file.stem.replace("milp_trace_", "")
    t = rec.get("t_start_unix")
    return f"{pid}:{line_no}:{t!r}"


def read_trace(trace_dir: Path) -> dict[str, Any]:
    """Every native call in one arm, with unique ids and interval geometry."""
    recs: list[dict[str, Any]] = []
    ids: list[str] = []
    per_pid: dict[str, int] = {}
    for f in sorted(Path(trace_dir).glob("milp_trace_*.jsonl")):
        pid = f.stem.replace("milp_trace_", "")
        for i, line in enumerate(f.read_text().splitlines()):
            if not line.strip():
                continue
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            r["pid"] = pid
            recs.append(r)
            ids.append(event_id(f, i, r))
            per_pid[pid] = per_pid.get(pid, 0) + 1
    out = concurrency(recs)
    out.update(
        {
            "n_solves": len(recs),
            "event_ids": ids,
            "solves_per_pid": per_pid,
            "n_pids": len(per_pid),
            "n_mip_solves": sum(1 for r in recs if r.get("is_mip")),
            "solver_seconds": round(
                sum(float(r.get("wall_sec") or 0.0) for r in recs), 4
            ),
            "status_counts": _counts(r.get("status") for r in recs),
            "records": recs,
        }
    )
    return out


def concurrency(recs: list[dict[str, Any]]) -> dict[str, Any]:
    """
    Sweep the solve intervals; report real simultaneity, not process count.

    ``productive_workers`` is the maximum number of native solves in flight at
    once.  A parent that only orchestrates contributes no interval, so it
    cannot inflate this number.
    """
    iv = []
    for r in recs:
        t0 = r.get("t_start_unix")
        if t0 is None:
            continue
        t0 = float(t0)
        iv.append((t0, t0 + float(r.get("wall_sec") or 0.0), r["pid"]))
    if not iv:
        return {
            "productive_workers": 0,
            "cross_pid_overlap_sec": 0.0,
            "max_concurrent_solves": 0,
            "overlapping_pid_pairs": [],
            "concurrency_basis": "no timed solves recorded",
        }
    events: list[tuple[float, int, str]] = []
    for a, b, pid in iv:
        events.append((a, +1, pid))
        events.append((b, -1, pid))
    events.sort(key=lambda e: (e[0], -e[1]))
    live: dict[str, int] = {}
    cur = 0
    peak = 0
    overlap = 0.0
    pairs: set[tuple[str, str]] = set()
    last_t = events[0][0]
    for t, d, pid in events:
        if cur >= 2:
            overlap += t - last_t
        last_t = t
        if d > 0:
            for other in live:
                if other != pid:
                    pairs.add(tuple(sorted((other, pid))))
            live[pid] = live.get(pid, 0) + 1
        else:
            live[pid] = live.get(pid, 0) - 1
            if live[pid] <= 0:
                live.pop(pid, None)
        cur += d
        peak = max(peak, cur)
    return {
        "productive_workers": peak,
        "max_concurrent_solves": peak,
        "cross_pid_overlap_sec": round(overlap, 4),
        "overlapping_pid_pairs": sorted("|".join(p) for p in pairs),
        "concurrency_basis": (
            "maximum number of native solves in flight simultaneously, swept "
            "over the per-solve [start, start+wall] intervals; a process that "
            "only orchestrates contributes no interval"
        ),
    }


_THREADS = re.compile(r"Threads per worker\s*=\s*(\d+)")
_WORKERS = re.compile(r"Using\s+(\d+)\s+worker process")
_WORKERID = re.compile(r"WORKER-(\d+)")


def parse_arm_log(path: Path) -> dict[str, Any]:
    """What the engine itself said about its threads and workers."""
    p = Path(path)
    if not p.exists():
        return {"arm_log": None}
    txt = p.read_text(errors="replace")
    return {
        "arm_log": str(p),
        "threads_per_worker_logged": sorted({int(m) for m in _THREADS.findall(txt)}),
        "worker_pool_size_logged": sorted({int(m) for m in _WORKERS.findall(txt)}),
        "worker_ids_logged": sorted({m for m in _WORKERID.findall(txt)}),
    }


def classify(
    trace: dict[str, Any],
    log: dict[str, Any],
    declared_stratum: str,
    requested_threads: int | None = None,
) -> dict[str, Any]:
    """
    serial_one_worker | one_worker_multi_thread | multi_worker | unknown.

    Absence of thread evidence is reported as *unknown*, not silently as one
    thread: several entry points set ``Threads`` on the Gurobi environment and
    never log a per-worker figure, so an empty log proves nothing.
    ``requested_threads`` is what this phase asked for and is used only when the
    run left no observation of its own.
    """
    pw = int(trace.get("productive_workers", 0))
    thr = log.get("threads_per_worker_logged") or []
    max_thr = max(thr) if thr else None
    threads_source = "arm log"
    if max_thr is None and requested_threads is not None:
        max_thr, threads_source = int(requested_threads), "requested config"
    elif max_thr is None:
        threads_source = "not observed"
    if pw > 1:
        actual = "multi_worker"
    elif max_thr is None:
        actual = "one_worker_threads_unknown"
    elif max_thr == 1:
        actual = "serial_one_worker"
    else:
        actual = "one_worker_multi_thread"
    # A declared stratum is matched only when the observation supports it.  The
    # 2026-09-14 version returned True for `four_core` unconditionally, so that
    # stratum was never actually checked -- an arm declared four-core and
    # observed at one thread would have passed.
    if declared_stratum == "serial_one_thread":
        matched = actual == "serial_one_worker"
    elif declared_stratum == "four_core":
        matched = (max_thr is not None and max_thr > 1) or pw > 1
    else:
        matched = False
    n_pids = trace.get("n_pids")
    notes = []
    if (n_pids or 0) > 1 and pw == 1:
        notes.append(
            "n_pids > 1 with productive_workers == 1 is a parent plus "
            "one solver child: one productive worker, not two."
        )
    if declared_stratum == "four_core" and (max_thr or 0) > 1:
        notes.append(
            "declared four-core and observed multi-threaded: its "
            "correctness counts, its timing does not belong in the "
            "one-thread comparison."
        )
    if not matched:
        notes.append(
            f"declared {declared_stratum!r} but observed {actual!r} "
            f"at {max_thr} thread(s) ({threads_source})."
        )
    return {
        "declared_stratum": declared_stratum,
        "actual_stratum": actual,
        "productive_workers": pw,
        "n_pids_seen": n_pids,
        "threads_per_worker_logged": thr,
        "threads_effective": max_thr,
        "threads_evidence": threads_source,
        "cross_pid_overlap_sec": trace.get("cross_pid_overlap_sec"),
        "matched": matched,
        "note": " ".join(notes) or "declared and observed agree.",
    }


def _counts(it) -> dict[str, int]:
    out: dict[str, int] = {}
    for x in it:
        out[str(x)] = out.get(str(x), 0) + 1
    return out
