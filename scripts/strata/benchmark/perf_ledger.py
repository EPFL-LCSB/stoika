"""One durable, transactional ledger for the overnight campaign.

Every native optimisation call in this phase -- endpoint, conditioning,
qualification, smoke, retry, solver-backed test -- reserves an attempt here
BEFORE it runs. The reservation is the budget; a call that is never reserved is
a call that escaped accounting, which is what happened in the pilot when three
invocations each counted from zero.

SQLite in WAL mode is the mechanism because the requirement is transactional
across independent processes: `BEGIN IMMEDIATE` takes the write lock, so two
workers cannot both see the last free slot. A plain JSON counter cannot do this.

The ledger is never reset. A restart continues the same totals, and abandoned
or interrupted attempts stay on the record.
"""

from __future__ import annotations

import json
import os
import sqlite3
import subprocess
import time
from pathlib import Path

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
OUT = ROOT / "results/strata/performance_overnight"
DB = OUT / "campaign_ledger.sqlite"
CLOCK = OUT / "campaign_clock.json"

#: Cumulative caps for THIS phase. The pilot's 762 attempts are a separate,
#: archived total and are not carried into these.
MAX_NATIVE_CALLS = 20000
MAX_NON_ENDPOINT_CALLS = 512
MAX_LONG_QUALIFICATION_CALLS = 32

LIMIT_LP_S = 30.0
LIMIT_MILP_S = 60.0
LIMIT_LONG_QUALIFICATION_S = 120.0


class BudgetExhausted(RuntimeError):
    """A cap was reached. Recorded as a partial outcome, never worked around."""


class DeadlinePassed(RuntimeError):
    pass


def _connect() -> sqlite3.Connection:
    OUT.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(DB, timeout=60.0, isolation_level=None)
    con.execute("PRAGMA journal_mode=WAL")
    con.execute("PRAGMA busy_timeout=60000")
    con.execute("""CREATE TABLE IF NOT EXISTS attempts (
        id INTEGER PRIMARY KEY AUTOINCREMENT,
        reserved_at REAL NOT NULL,
        kind TEXT NOT NULL,          -- endpoint | conditioning | qualification
                                     -- | smoke | test | retry
        problem_class TEXT NOT NULL, -- lp | milp | na
        long_qualification INTEGER NOT NULL DEFAULT 0,
        arm TEXT, case_id TEXT, task TEXT, sense TEXT,
        repetition INTEGER, worker_count INTEGER, profile TEXT,
        pid INTEGER, run_id TEXT,
        state TEXT NOT NULL,         -- started | completed | failed
                                     -- | interrupted | abandoned
        started_at REAL, finished_at REAL,
        status TEXT, note TEXT)""")
    con.execute("CREATE INDEX IF NOT EXISTS ix_state ON attempts(state)")
    con.execute("CREATE INDEX IF NOT EXISTS ix_kind ON attempts(kind)")
    return con


def deadline() -> dict:
    return json.loads(CLOCK.read_text())


def seconds_left() -> float:
    return deadline()["hard_deadline_epoch"] - time.time()


def may_launch_numerical() -> bool:
    return time.time() < deadline()["stop_launching_numerical_epoch"]


def totals() -> dict:
    con = _connect()
    try:
        row = con.execute(
            "SELECT COUNT(*),"
            " SUM(kind != 'endpoint'),"
            " SUM(long_qualification),"
            " SUM(state = 'completed'), SUM(state = 'failed'),"
            " SUM(state = 'interrupted'), SUM(state = 'started')"
            " FROM attempts").fetchone()
        return {"total": row[0] or 0, "non_endpoint": row[1] or 0,
                "long_qualification": row[2] or 0, "completed": row[3] or 0,
                "failed": row[4] or 0, "interrupted": row[5] or 0,
                "still_started": row[6] or 0,
                "remaining": MAX_NATIVE_CALLS - (row[0] or 0)}
    finally:
        con.close()


def reserve(kind: str, problem_class: str, *, arm: str = "", case_id: str = "",
            task: str = "", sense: str = "", repetition: int | None = None,
            worker_count: int | None = None, profile: str = "",
            run_id: str = "", long_qualification: bool = False) -> int:
    """Atomically claim one native optimisation call. Returns its id.

    Raises before any solver work if a cap or the hard deadline is reached, so
    an over-budget call is never issued and then discarded.
    """
    if seconds_left() <= 0:
        raise DeadlinePassed("hard deadline reached")
    con = _connect()
    try:
        con.execute("BEGIN IMMEDIATE")
        n, n_non, n_long = con.execute(
            "SELECT COUNT(*), SUM(kind != 'endpoint'), SUM(long_qualification)"
            " FROM attempts").fetchone()
        n, n_non, n_long = n or 0, n_non or 0, n_long or 0
        if n + 1 > MAX_NATIVE_CALLS:
            con.execute("ROLLBACK")
            raise BudgetExhausted(f"native call cap {MAX_NATIVE_CALLS} reached")
        if kind != "endpoint" and n_non + 1 > MAX_NON_ENDPOINT_CALLS:
            con.execute("ROLLBACK")
            raise BudgetExhausted(
                f"non-endpoint cap {MAX_NON_ENDPOINT_CALLS} reached")
        if long_qualification and n_long + 1 > MAX_LONG_QUALIFICATION_CALLS:
            con.execute("ROLLBACK")
            raise BudgetExhausted(
                f"long-qualification cap {MAX_LONG_QUALIFICATION_CALLS} reached")
        cur = con.execute(
            "INSERT INTO attempts (reserved_at, kind, problem_class,"
            " long_qualification, arm, case_id, task, sense, repetition,"
            " worker_count, profile, pid, run_id, state, started_at)"
            " VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,'started',?)",
            (time.time(), kind, problem_class, int(long_qualification), arm,
             case_id, task, sense, repetition, worker_count, profile,
             os.getpid(), run_id, time.time()))
        con.execute("COMMIT")
        return int(cur.lastrowid)
    finally:
        con.close()


def finish(attempt_id: int, state: str, status: str = "",
           note: str = "") -> None:
    assert state in ("completed", "failed", "interrupted", "abandoned")
    con = _connect()
    try:
        con.execute("BEGIN IMMEDIATE")
        con.execute("UPDATE attempts SET state=?, finished_at=?, status=?,"
                    " note=? WHERE id=?",
                    (state, time.time(), status, note[:500], attempt_id))
        con.execute("COMMIT")
    finally:
        con.close()


def time_limit_for(problem_class: str, *, long_qualification: bool = False,
                   ) -> float:
    """The frozen per-call limit, capped by whatever wall time is left."""
    base = (LIMIT_LONG_QUALIFICATION_S if long_qualification
            else LIMIT_MILP_S if problem_class == "milp" else LIMIT_LP_S)
    return max(1.0, min(base, seconds_left() - 5.0))


def sweep_stale(max_age_s: float = 900.0) -> int:
    """Mark attempts left 'started' by a killed process as interrupted."""
    con = _connect()
    try:
        con.execute("BEGIN IMMEDIATE")
        cur = con.execute(
            "UPDATE attempts SET state='interrupted', finished_at=?,"
            " note='no completion recorded; owning process gone'"
            " WHERE state='started' AND started_at < ?",
            (time.time(), time.time() - max_age_s))
        con.execute("COMMIT")
        return cur.rowcount
    finally:
        con.close()


if __name__ == "__main__":
    import argparse
    argparse.ArgumentParser(description="Print the campaign ledger's totals and time left. "
                            "Reads an existing ledger; creates none.").parse_args()
    if not DB.exists():
        print(f"  no ledger at {DB}")
        raise SystemExit(0)
    t = totals()
    d = deadline()
    print(f"  attempts {t['total']}/{MAX_NATIVE_CALLS}  "
          f"non-endpoint {t['non_endpoint']}/{MAX_NON_ENDPOINT_CALLS}  "
          f"long-qual {t['long_qualification']}/{MAX_LONG_QUALIFICATION_CALLS}")
    print(f"  completed {t['completed']} failed {t['failed']} "
          f"interrupted {t['interrupted']} still-started {t['still_started']}")
    print(f"  wall left {seconds_left()/3600:.2f} h  "
          f"may launch numerical: {may_launch_numerical()}")
