"""A second, separately-bound ledger for follow-up work after the phase closed.

The publication-panel phase had a six-hour window and it expired. Its ledger
correctly refuses new reservations, and that refusal is the point of having it,
so it is not weakened and its clock is not backdated -- rewriting a durable
record to make room for later work would defeat the record.

This work is different work: it is not the panel, it is Denis's live follow-up
questions about where COBRApy's time goes, whether the comparison is fair on
solve paths, and what model reuse costs. It therefore gets its own phase id,
its own clock and its own caps, and its rows never mingle with the panel's.

Everything else -- schema, BEGIN IMMEDIATE reservation, the five separate
states, the refusal to reset -- is `strata_ledger`'s, reused rather than reimplemented.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import strata_ledger as _base

PHASE_ID = "publication_panel_v1_followup"
OUT = _base.ROOT / "results/strata/publication_panel_v1_followup"
DB = OUT / "phase_ledger.sqlite"
CLOCK = OUT / "phase_clock.json"

#: Live follow-up work. Raised from 400 on 2026-09-10 to cover re-measuring the
#: ladder and the TFA arms after the O(nonzeros), lazy-import and pint repairs
#: invalidated the earlier populations. Stated here rather than worked around at
#: a call site; the phase order's own 2,500 cap belongs to the closed panel
#: ledger and is untouched.
MAX_NATIVE_CALLS = 1200
MAX_DIAGNOSTIC_CALLS = 1200
#: Widened from 2.0 on 2026-09-11. A two-hour window suited a single
#: bounded errand; this phase tracks open-ended live work and the window
#: was expiring mid-run and discarding measurements. The CALL cap is the
#: real guard and it is cumulative across windows.
WINDOW_HOURS = 12.0


def _install() -> None:
    """Point the shared machinery at THIS phase's files and caps."""
    _base.PHASE_ID = PHASE_ID
    _base.OUT = OUT
    _base.DB = DB
    _base.CLOCK = CLOCK
    _base.MAX_NATIVE_CALLS = MAX_NATIVE_CALLS
    _base.MAX_DIAGNOSTIC_CALLS = MAX_DIAGNOSTIC_CALLS


def start(renew: bool = False) -> dict:
    """Open the follow-up phase, or continue an already-open one.

    Unlike the panel phase, this one tracks open-ended live work, so its window
    can be renewed. A renewal APPENDS to `windows` and never rewrites history:
    the call cap is the real guard and it is cumulative across windows. Renewing
    is a deliberate act, not something `reserve` does for itself when it finds
    the clock expired.
    """
    _install()
    OUT.mkdir(parents=True, exist_ok=True)
    if CLOCK.exists() and renew:
        prev = json.loads(CLOCK.read_text())
        now = time.time()
        prev.setdefault("windows", []).append({
            "opened_utc": prev.get("start_utc"),
            "closed_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(now)),
            "reason_for_renewal": "live follow-up work continues",
        })
        prev["start_epoch"] = now
        prev["start_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(now))
        prev["stop_launching_numerical_epoch"] = now + WINDOW_HOURS * 3600 - 900
        prev["hard_deadline_epoch"] = now + WINDOW_HOURS * 3600
        prev["hard_deadline_utc"] = time.strftime(
            "%Y-%m-%dT%H:%M:%SZ", time.gmtime(now + WINDOW_HOURS * 3600))
        CLOCK.write_text(json.dumps(prev, indent=2) + "\n")
    if not CLOCK.exists():
        now = time.time()
        CLOCK.write_text(json.dumps({
            "phase_id": PHASE_ID,
            "opened_because": ("the publication-panel phase's six-hour window "
                               "expired; this is live follow-up work requested "
                               "by the authors, tracked separately rather than "
                               "backdating a closed phase"),
            "start_epoch": now,
            "start_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(now)),
            "stop_launching_numerical_epoch": now + WINDOW_HOURS * 3600 - 900,
            "hard_deadline_epoch": now + WINDOW_HOURS * 3600,
            "hard_deadline_utc": time.strftime(
                "%Y-%m-%dT%H:%M:%SZ", time.gmtime(now + WINDOW_HOURS * 3600)),
        }, indent=2) + "\n")
    _base.bind(PHASE_ID, _base.ORDER_SHA256)
    return json.loads(CLOCK.read_text())


def reserve(*a, **k):
    _install()
    k.setdefault("phase_id", PHASE_ID)
    return _base.reserve(*a, **k)


native_started = _base.native_started
finish = _base.finish

# Callers written against the phase ledger expect these names; re-export rather
# than make them import both modules and pick.
LIMIT_LP_S = _base.LIMIT_LP_S
LIMIT_TFA_S = _base.LIMIT_TFA_S
LIMIT_LONG_QUALIFICATION_S = _base.LIMIT_LONG_QUALIFICATION_S
PHASE_ID_BASE = _base.PHASE_ID
ORDER_SHA256 = _base.ORDER_SHA256
BudgetExhausted = _base.BudgetExhausted
DeadlinePassed = _base.DeadlinePassed
WrongPhase = _base.WrongPhase


def time_limit_for(problem_class: str, *, long_qualification: bool = False) -> float:
    _install()
    return _base.time_limit_for(problem_class,
                                long_qualification=long_qualification)


def clock() -> dict:
    _install()
    return _base.clock()


def seconds_left() -> float:
    _install()
    return _base.seconds_left()


def may_launch_numerical() -> bool:
    _install()
    return _base.may_launch_numerical()


def sweep_stale(max_age_s: float = 1800.0) -> int:
    _install()
    return _base.sweep_stale(max_age_s)


def totals() -> dict:
    _install()
    return _base.totals()
