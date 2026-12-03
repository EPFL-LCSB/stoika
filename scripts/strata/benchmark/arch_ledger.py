#!/usr/bin/env python
"""Durable call ledger for the architecture-isolation phase.

One SQLite ledger across every process and runner invocation. Every native
optimise call is reserved BEFORE it is issued, so an over-budget call is never
made and then discarded. Extraction-only repetitions are logged separately and
do not consume the solve budget, because they do not call the solver.
"""

from __future__ import annotations

import json
import os
import sqlite3
import time
from pathlib import Path

PHASE_ID = os.environ.get("ARCH_PHASE_ID", "arch_iso_v6")
#: v6 = figure building and verification runs. v1-v5 rows keep their own
#: phase_id; nothing is deleted and nothing is reused.
#:
#: v5 (superseded note) = everything re-run on DECLARED MEDIA with all bounds clamped to +/-100.
#: v1-v4 rows stay in the same database under their own phase_id.
#:
#: Sized for the WHOLE re-run rather than one campaign, which is what went
#: wrong last time: v4 was sized for the framework arm alone, and when a full
#: re-run was launched against it the launch window had ALSO expired overnight.
#: may_launch() returned False, every measurement loop broke immediately, and
#: each cell wrote an empty results file and exited 0 -- a run that did nothing
#: and reported success, overwriting good benches on the way. Both scripts now
#: refuse to start, and refuse to write a file with no measurements, rather
#: than producing silence. The budget here is sized so the refusal should not
#: be needed:
#:
#:   architecture  6 cells x 300                     = 1,800
#:   framework     3 LP cells x 396 + 3 MILP x 396   = 2,376
#:   objective 3c and headroom                       ~   800
WINDOW_HOURS = 12.0
STOP_LAUNCHING_HOURS = 11.0
MAX_NATIVE_CALLS = 6000
MAX_SETUP_CALLS = 600
LIMIT_LP_S = 30.0
LIMIT_MILP_S = 120.0

ROOT = Path(__file__).resolve().parents[3]
#: one directory across phases: v1's artefacts stay addressable
#: ARCH_OUT redirects a whole campaign (registries read, artefacts written) to
#: another directory; unset, every path is the published v1 one.
OUT = ROOT / os.environ.get("ARCH_OUT", "results/strata/benchmark/run")
DB = OUT / "arch_ledger.sqlite"
KINDS = {"measured", "setup"}
CLASSES = {"lp", "milp"}


def _con() -> sqlite3.Connection:
    OUT.mkdir(parents=True, exist_ok=True)
    for i in range(8):
        con = sqlite3.connect(DB, timeout=120.0, isolation_level=None)
        try:
            con.execute("PRAGMA busy_timeout=120000")
            con.execute("PRAGMA journal_mode=WAL")
            return con
        except sqlite3.OperationalError:
            con.close()
            time.sleep(0.25 * (i + 1))
    raise RuntimeError("could not open the ledger")


def start() -> dict:
    con = _con()
    con.execute("""CREATE TABLE IF NOT EXISTS phase(
        phase_id TEXT PRIMARY KEY, started REAL)""")
    con.execute("""CREATE TABLE IF NOT EXISTS calls(
        id INTEGER PRIMARY KEY AUTOINCREMENT, phase_id TEXT, kind TEXT,
        problem_class TEXT, route TEXT, case_id TEXT, contract TEXT,
        operation TEXT, block INTEGER, endpoint TEXT, reserved REAL,
        started REAL, finished REAL, state TEXT, status TEXT, run_id TEXT)""")
    con.execute("""CREATE TABLE IF NOT EXISTS extractions(
        id INTEGER PRIMARY KEY AUTOINCREMENT, phase_id TEXT, route TEXT,
        case_id TEXT, schema TEXT, seconds REAL, note TEXT, at REAL)""")
    row = con.execute("SELECT started FROM phase WHERE phase_id=?",
                      (PHASE_ID,)).fetchone()
    if row is None:
        con.execute("INSERT INTO phase VALUES(?,?)", (PHASE_ID, time.time()))
        row = (time.time(),)
    con.close()
    return {"phase_id": PHASE_ID, "started": row[0]}


def _started() -> float:
    con = _con()
    row = con.execute("SELECT started FROM phase WHERE phase_id=?",
                      (PHASE_ID,)).fetchone()
    con.close()
    return row[0] if row else time.time()


def seconds_left() -> float:
    return WINDOW_HOURS * 3600.0 - (time.time() - _started())


def may_launch() -> bool:
    return (time.time() - _started()) < STOP_LAUNCHING_HOURS * 3600.0


def time_limit_for(problem_class: str) -> float:
    base = LIMIT_LP_S if problem_class == "lp" else LIMIT_MILP_S
    return max(1.0, min(base, seconds_left()))


def totals() -> dict:
    con = _con()
    q = lambda w, p=(): con.execute(  # noqa: E731
        f"SELECT COUNT(*) FROM calls WHERE phase_id=? {w}",
        (PHASE_ID, *p)).fetchone()[0]
    out = {"reserved": q(""), "measured": q("AND kind='measured'"),
           "setup": q("AND kind='setup'"),
           "completed": q("AND state='completed'"),
           "failed": q("AND state='failed'"),
           "interrupted": q("AND state='native_started'"),
           "never_started": q("AND state='reserved'"),
           "extractions": con.execute(
               "SELECT COUNT(*) FROM extractions WHERE phase_id=?",
               (PHASE_ID,)).fetchone()[0]}
    con.close()
    out["remaining"] = MAX_NATIVE_CALLS - out["reserved"]
    out["setup_remaining"] = MAX_SETUP_CALLS - out["setup"]
    return out


def reserve(kind: str, problem_class: str, *, route: str = "", case_id: str = "",
            contract: str = "", operation: str = "", block: int | None = None,
            endpoint: str = "", run_id: str = "") -> int:
    if kind not in KINDS:
        raise ValueError(f"unknown kind {kind!r}")
    if problem_class not in CLASSES:
        raise ValueError(f"unknown problem_class {problem_class!r}")
    if seconds_left() <= 0:
        raise RuntimeError("phase deadline reached")
    con = _con()
    try:
        con.execute("BEGIN IMMEDIATE")
        n = con.execute("SELECT COUNT(*) FROM calls WHERE phase_id=?",
                        (PHASE_ID,)).fetchone()[0]
        if n >= MAX_NATIVE_CALLS:
            raise RuntimeError(f"native-call cap {MAX_NATIVE_CALLS} reached")
        if kind == "setup":
            s = con.execute(
                "SELECT COUNT(*) FROM calls WHERE phase_id=? AND kind='setup'",
                (PHASE_ID,)).fetchone()[0]
            if s >= MAX_SETUP_CALLS:
                raise RuntimeError(f"setup cap {MAX_SETUP_CALLS} reached")
        cur = con.execute(
            "INSERT INTO calls(phase_id,kind,problem_class,route,case_id,"
            "contract,operation,block,endpoint,reserved,state,run_id) "
            "VALUES(?,?,?,?,?,?,?,?,?,?,'reserved',?)",
            (PHASE_ID, kind, problem_class, route, case_id, contract,
             operation, block, endpoint, time.time(), run_id))
        con.execute("COMMIT")
        return int(cur.lastrowid)
    finally:
        con.close()


def native_started(aid: int) -> None:
    con = _con()
    con.execute("UPDATE calls SET state='native_started', started=? WHERE id=?",
                (time.time(), aid))
    con.close()


def finish(aid: int, state: str, status: str = "") -> None:
    con = _con()
    con.execute("UPDATE calls SET state=?, status=?, finished=? WHERE id=?",
                (state, status, time.time(), aid))
    con.close()


def log_extraction(route: str, case_id: str, schema: str, seconds: float,
                   note: str = "") -> None:
    con = _con()
    con.execute("INSERT INTO extractions(phase_id,route,case_id,schema,"
                "seconds,note,at) VALUES(?,?,?,?,?,?,?)",
                (PHASE_ID, route, case_id, schema, seconds, note, time.time()))
    con.close()


if __name__ == "__main__":
    import argparse
    argparse.ArgumentParser(description="Start or resume the benchmark ledger and print its "
                            "totals, the time left and whether a call may launch.").parse_args()
    print(json.dumps({**start(), **totals(),
                      "seconds_left": round(seconds_left()),
                      "may_launch": may_launch()}, indent=2))
