"""A third phase, for re-measuring Figures 1-3 on the DECLARED medium.

Figures 4-8 are measured on the declared medium with every bound clamped to
+/-100. Figures 2 and 3 were not: their records date from 2026-09-09 and
2026-09-10 and carry no `declared_medium`, no `exchange_fingerprint` and no
clamp, so they sat on the +/-1000 placeholder bounds the published files ship
with. That is a different problem from the one the rest of the chapter
measures, and the clamp moves STRATA's big-M while leaving pyTFA's untouched,
so the difference is not cosmetic and the two sets are not comparable.

Re-measuring them is therefore new work on a new footing, and it gets its own
phase id, its own clock and its own caps rather than reopening a closed one.
The panel phase and the follow-up phase are both at capacity and both correctly
refuse new reservations; neither is weakened, backdated or resized here.

Sized for the whole campaign rather than one figure, which is the mistake the
architecture ledger records having made once already:

    first answer (Fig 2)   3 cases x 3 arms x 5 blocks            =  45
    next answer  (Fig 3)   ~275 reservations across 175 runs      = 275
    retries, smoke runs and headroom                              ~ 480

Everything else -- schema, BEGIN IMMEDIATE reservation, the five separate
states, the refusal to reset -- is `strata_ledger`'s, reused rather than
reimplemented.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import strata_ledger as _base

PHASE_ID = "strata_figures_123"
OUT = _base.ROOT / "results/strata/figures_123"
DB = OUT / "phase_ledger.sqlite"
CLOCK = OUT / "phase_clock.json"

MAX_NATIVE_CALLS = 800
MAX_DIAGNOSTIC_CALLS = 400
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
    """Open this phase, or continue an already-open one.

    A renewal APPENDS to `windows` and never rewrites history: the call cap is
    the real guard and it is cumulative across windows. Renewing is a
    deliberate act, not something `reserve` does for itself when it finds the
    clock expired.
    """
    _install()
    OUT.mkdir(parents=True, exist_ok=True)
    if CLOCK.exists() and renew:
        prev = json.loads(CLOCK.read_text())
        now = time.time()
        prev.setdefault("windows", []).append({
            "opened_utc": prev.get("start_utc"),
            "closed_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(now)),
            "reason_for_renewal": "Figure 1-3 re-measurement continues",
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
            "opened_because": ("Figures 2 and 3 were measured on the +/-1000 "
                               "placeholder bounds with no declared medium, so "
                               "they are not comparable with Figures 4-8; this "
                               "phase re-measures them on the declared medium"),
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
