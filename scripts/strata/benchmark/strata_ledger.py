"""The durable call ledger for the publication-panel phase.

Every native optimisation call in this phase reserves an attempt here BEFORE
the solver is touched. The reservation is the budget: a call that is never
reserved is a call that escaped accounting.

Two defects in the previous phase are repaired here by construction.

1.  The previous phase's runs were booked into the *preceding* phase's ledger,
    so the cap actually enforced was 8,000 rather than the 2,500 the order
    specified.  `bind()` now refuses to proceed unless the caller names this
    exact phase id and this order's sha256, and every reservation re-checks the
    binding.  A runner pointing at an older policy raises before model
    construction, not after the solve.

2.  The previous schema conflated "I claimed a slot" with "the solver actually
    started".  Reservations that never reached the solver were indistinguishable
    from completed work.  The state machine is now

        reserved -> native_started -> completed | failed | interrupted

    with `reserved` rows that never advanced reported separately as
    *never_started*.  The order requires those five counts to be distinct.

The ledger is never reset.  A restart continues the same totals; interrupted and
never-started attempts stay on the record as evidence.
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

PHASE_ID = "publication_panel_v1"
#: SHA-256 of the written protocol (2026-09-09) that fixed this phase's budget
#: and limits; a runner must declare it. STRATA_ORDER_FILE may name a local copy
#: of that protocol, which bind() then also checks.
ORDER_FILE = os.environ.get("STRATA_ORDER_FILE", "")
ORDER_SHA256 = "9cbf6c51bf06c867c68dc64fa531bcd4045a36b1b37c6efdebb2dbdcbd4b6645"

OUT = ROOT / "results/strata/benchmark/publication_panel"
DB = OUT / "phase_ledger.sqlite"
CLOCK = OUT / "phase_clock.json"

# --- Caps from section 3 of the controlling order -------------------------
MAX_NATIVE_CALLS = 2500          # every framework, child process, trial,
                                 # failed attempt, conditioning solve, warm-up
                                 # and solver-backed test
MAX_DIAGNOSTIC_CALLS = 300       # diagnostic | qualification | reference
MAX_LONG_QUALIFICATION_CALLS = 12  # prospectively identified, 600 s each

LIMIT_LP_S = 60.0
LIMIT_TFA_S = 300.0
LIMIT_LONG_QUALIFICATION_S = 600.0

#: kinds that count against MAX_DIAGNOSTIC_CALLS
DIAGNOSTIC_KINDS = frozenset({"diagnostic", "qualification", "reference"})
#: every kind the ledger accepts
KINDS = DIAGNOSTIC_KINDS | frozenset({"measured", "conditioning", "test"})
PROBLEM_CLASSES = frozenset({"lp", "milp", "na"})


class BudgetExhausted(RuntimeError):
    """A cap was reached. Recorded as a partial outcome, never worked around."""


class DeadlinePassed(RuntimeError):
    """The hard deadline arrived. Interrupted work stays on the record."""


class WrongPhase(RuntimeError):
    """A runner named a different phase, order or ledger. Refused before any
    model construction or optimise call."""


def _connect(attempts: int = 8) -> sqlite3.Connection:
    """Open the ledger, tolerating a transient lock.

    `PRAGMA journal_mode=WAL` itself takes a brief exclusive lock, so on a busy
    machine two processes opening at the same instant can collide before
    busy_timeout is even in force. Observed once when four reserving processes
    started while the machine was saturated. Retrying the open is the fix; the
    reservation semantics are untouched.
    """
    OUT.mkdir(parents=True, exist_ok=True)
    last = None
    for i in range(attempts):
        con = sqlite3.connect(DB, timeout=120.0, isolation_level=None)
        try:
            con.execute("PRAGMA busy_timeout=120000")
            con.execute("PRAGMA journal_mode=WAL")
            break
        except sqlite3.OperationalError as exc:      # transient lock on open
            last = exc
            con.close()
            time.sleep(0.25 * (i + 1))
    else:
        raise last
    con.execute("""CREATE TABLE IF NOT EXISTS binding (
        k TEXT PRIMARY KEY, v TEXT NOT NULL)""")
    con.execute("""CREATE TABLE IF NOT EXISTS attempts (
        id INTEGER PRIMARY KEY AUTOINCREMENT,
        phase_id TEXT NOT NULL,
        order_sha256 TEXT NOT NULL,
        reserved_at REAL NOT NULL,
        kind TEXT NOT NULL,            -- measured | conditioning | diagnostic
                                       -- | qualification | reference | test
        problem_class TEXT NOT NULL,   -- lp | milp | na
        long_qualification INTEGER NOT NULL DEFAULT 0,
        time_limit_s REAL,
        framework TEXT, case_id TEXT, task TEXT, operation TEXT,
        block INTEGER, repetition INTEGER, profile TEXT,
        pid INTEGER, run_id TEXT,
        state TEXT NOT NULL,           -- reserved | native_started | completed
                                       -- | failed | interrupted | abandoned
        native_started_at REAL, finished_at REAL,
        status TEXT, objective REAL, note TEXT)""")
    con.execute("CREATE INDEX IF NOT EXISTS ix_state ON attempts(state)")
    con.execute("CREATE INDEX IF NOT EXISTS ix_kind ON attempts(kind)")
    con.execute("CREATE INDEX IF NOT EXISTS ix_run ON attempts(run_id)")
    return con


# --- binding --------------------------------------------------------------

def _order_sha_on_disk() -> str | None:
    import hashlib
    if not ORDER_FILE:
        return None
    return hashlib.sha256((ROOT / ORDER_FILE).read_bytes()).hexdigest()


def bind(phase_id: str, order_sha256: str) -> None:
    """Refuse a runner that points at a different phase, order or ledger.

    Called before model construction, not before optimise: the point is that a
    misdirected runner dies before it has consumed anything.
    """
    if phase_id != PHASE_ID:
        raise WrongPhase(
            f"runner declares phase {phase_id!r}; this ledger is {PHASE_ID!r}")
    if order_sha256 != ORDER_SHA256:
        raise WrongPhase(
            f"runner declares order sha {order_sha256[:12]}...; "
            f"this ledger is bound to {ORDER_SHA256[:12]}...")
    on_disk = _order_sha_on_disk()
    if on_disk is not None and on_disk != ORDER_SHA256:
        raise WrongPhase(
            f"{ORDER_FILE} now hashes {on_disk[:12]}..., not the bound "
            f"{ORDER_SHA256[:12]}...; the controlling order changed under the "
            "ledger")
    con = _connect()
    try:
        con.execute("BEGIN IMMEDIATE")
        rows = dict(con.execute("SELECT k, v FROM binding").fetchall())
        want = {"phase_id": PHASE_ID, "order_sha256": ORDER_SHA256,
                "max_native_calls": str(MAX_NATIVE_CALLS),
                "max_diagnostic_calls": str(MAX_DIAGNOSTIC_CALLS),
                "max_long_qualification_calls": str(MAX_LONG_QUALIFICATION_CALLS)}
        if not rows:
            for k, v in want.items():
                con.execute("INSERT INTO binding (k, v) VALUES (?, ?)", (k, v))
        else:
            for k, v in want.items():
                if rows.get(k) != v:
                    con.execute("ROLLBACK")
                    raise WrongPhase(
                        f"ledger binding {k}={rows.get(k)!r} does not match "
                        f"the declared {v!r}; this ledger belongs to another "
                        "phase and is not reset")
        con.execute("COMMIT")
    finally:
        con.close()


# --- clock ----------------------------------------------------------------

def clock() -> dict:
    return json.loads(CLOCK.read_text())


def seconds_left() -> float:
    return clock()["hard_deadline_epoch"] - time.time()


def may_launch_numerical() -> bool:
    return time.time() < clock()["stop_launching_numerical_epoch"]


def time_limit_for(problem_class: str, *, long_qualification: bool = False) -> float:
    """The per-call limit, clipped by whatever remains of the phase."""
    if long_qualification:
        base = LIMIT_LONG_QUALIFICATION_S
    elif problem_class == "lp":
        base = LIMIT_LP_S
    else:
        base = LIMIT_TFA_S
    return max(1.0, min(base, seconds_left() - 30.0))


# --- accounting -----------------------------------------------------------

def totals() -> dict:
    con = _connect()
    try:
        r = con.execute(
            "SELECT COUNT(*),"
            f" SUM(kind IN ({','.join('?' * len(DIAGNOSTIC_KINDS))})),"
            " SUM(long_qualification),"
            " SUM(state = 'reserved'), SUM(state = 'native_started'),"
            " SUM(state = 'completed'), SUM(state = 'failed'),"
            " SUM(state = 'interrupted'), SUM(state = 'abandoned')"
            " FROM attempts", tuple(sorted(DIAGNOSTIC_KINDS))).fetchone()
        total = r[0] or 0
        return {
            "reserved_total": total,
            "diagnostic": r[1] or 0,
            "long_qualification": r[2] or 0,
            # the five states the order requires kept apart
            "never_started": r[3] or 0,   # reserved, solver never entered
            "native_started": r[4] or 0,  # in the solver right now
            "completed": r[5] or 0,
            "failed": r[6] or 0,
            "interrupted": r[7] or 0,
            "abandoned": r[8] or 0,
            "remaining": MAX_NATIVE_CALLS - total,
            "diagnostic_remaining": MAX_DIAGNOSTIC_CALLS - (r[1] or 0),
            "long_qualification_remaining":
                MAX_LONG_QUALIFICATION_CALLS - (r[2] or 0),
        }
    finally:
        con.close()


def reserve(kind: str, problem_class: str, *, framework: str = "",
            case_id: str = "", task: str = "", operation: str = "",
            block: int | None = None, repetition: int | None = None,
            profile: str = "", run_id: str = "",
            long_qualification: bool = False,
            phase_id: str = PHASE_ID,
            order_sha256: str = ORDER_SHA256) -> int:
    """Atomically claim one native optimisation call. Returns its attempt id.

    Raises before any solver work if a cap, the binding or the hard deadline
    forbids it, so an over-budget call is never issued and then discarded.
    """
    if phase_id != PHASE_ID or order_sha256 != ORDER_SHA256:
        raise WrongPhase("reserve() called with a foreign phase/order binding")
    if kind not in KINDS:
        raise ValueError(f"unknown kind {kind!r}; expected one of {sorted(KINDS)}")
    if problem_class not in PROBLEM_CLASSES:
        raise ValueError(f"unknown problem_class {problem_class!r}")
    if seconds_left() <= 0:
        raise DeadlinePassed("hard deadline reached")

    limit = time_limit_for(problem_class, long_qualification=long_qualification)
    con = _connect()
    try:
        con.execute("BEGIN IMMEDIATE")   # the write lock IS the reservation
        t = con.execute(
            "SELECT COUNT(*),"
            f" SUM(kind IN ({','.join('?' * len(DIAGNOSTIC_KINDS))})),"
            " SUM(long_qualification) FROM attempts",
            tuple(sorted(DIAGNOSTIC_KINDS))).fetchone()
        used, diag, longq = t[0] or 0, t[1] or 0, t[2] or 0
        if used >= MAX_NATIVE_CALLS:
            con.execute("ROLLBACK")
            raise BudgetExhausted(
                f"native call cap reached: {used}/{MAX_NATIVE_CALLS}")
        if kind in DIAGNOSTIC_KINDS and diag >= MAX_DIAGNOSTIC_CALLS:
            con.execute("ROLLBACK")
            raise BudgetExhausted(
                f"diagnostic cap reached: {diag}/{MAX_DIAGNOSTIC_CALLS}")
        if long_qualification and longq >= MAX_LONG_QUALIFICATION_CALLS:
            con.execute("ROLLBACK")
            raise BudgetExhausted(
                f"long-qualification cap reached: "
                f"{longq}/{MAX_LONG_QUALIFICATION_CALLS}")
        cur = con.execute(
            "INSERT INTO attempts (phase_id, order_sha256, reserved_at, kind,"
            " problem_class, long_qualification, time_limit_s, framework,"
            " case_id, task, operation, block, repetition, profile, pid,"
            " run_id, state)"
            " VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,'reserved')",
            (PHASE_ID, ORDER_SHA256, time.time(), kind, problem_class,
             int(long_qualification), limit, framework, case_id, task,
             operation, block, repetition, profile, os.getpid(), run_id))
        con.execute("COMMIT")
        return int(cur.lastrowid)
    finally:
        con.close()


def native_started(attempt_id: int) -> None:
    """The solver is about to be entered. Separates a claimed slot from a
    call that actually reached the backend."""
    con = _connect()
    try:
        con.execute(
            "UPDATE attempts SET state='native_started', native_started_at=?"
            " WHERE id=? AND state='reserved'", (time.time(), attempt_id))
    finally:
        con.close()


def finish(attempt_id: int, state: str, *, status: str = "",
           objective: float | None = None, note: str = "") -> None:
    if state not in {"completed", "failed", "interrupted", "abandoned"}:
        raise ValueError(f"bad terminal state {state!r}")
    con = _connect()
    try:
        con.execute(
            "UPDATE attempts SET state=?, finished_at=?, status=?,"
            " objective=?, note=? WHERE id=?",
            (state, time.time(), status, objective, note, attempt_id))
    finally:
        con.close()


def sweep_stale(max_age_s: float = 1800.0) -> int:
    """Mark rows whose process is gone. A reservation that never reached the
    solver becomes 'abandoned'; one that did becomes 'interrupted'. The two are
    different facts and are not merged."""
    con = _connect()
    try:
        now = time.time()
        n = 0
        for aid, st, pid, ts in con.execute(
                "SELECT id, state, pid, COALESCE(native_started_at, reserved_at)"
                " FROM attempts WHERE state IN ('reserved','native_started')"
        ).fetchall():
            if now - ts < max_age_s:
                continue
            alive = Path(f"/proc/{pid}").exists() if pid else False
            if alive:
                continue
            con.execute(
                "UPDATE attempts SET state=?, finished_at=?, note=?"
                " WHERE id=?",
                ("abandoned" if st == "reserved" else "interrupted", now,
                 f"swept: pid {pid} absent, {now - ts:.0f}s stale", aid))
            n += 1
        return n
    finally:
        con.close()


if __name__ == "__main__":
    import argparse
    argparse.ArgumentParser(description="Print this phase's ledger totals and clock. "
                            "Reads an existing ledger; creates none.").parse_args()
    if not DB.exists():
        print(json.dumps({"phase": PHASE_ID, "db": str(DB), "exists": False}, indent=2))
        raise SystemExit(0)
    print(json.dumps({"phase": PHASE_ID, "order": ORDER_FILE,
                      "order_sha256": ORDER_SHA256,
                      "db": str(DB), "totals": totals(),
                      "clock": clock() if CLOCK.exists() else None}, indent=2))
