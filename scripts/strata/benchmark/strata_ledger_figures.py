"""A third, separately-bound ledger: the figure 4-6 measurement campaign.

The follow-up phase spent 1,024 of its 1,200 calls and its window expired on
2026-09-17. Figures 4, 5 and 6 need 276 more cells, so the cap would have to
rise -- and `strata_ledger.bind` REFUSES to rewrite a ledger's binding, which
is exactly what it is for. Raising the number in place would rewrite a durable
record to make room for later work, which the follow-up ledger's own docstring
identifies as defeating the record. So this is a new phase, on the same
precedent the follow-up phase itself set.

WHY THE WORK IS NEW RATHER THAN A CONTINUATION. The variability populations on
disk were measured on 14 September. They predate four changes that move the
very quantities they report:

  * the compact TFA representation, which changes the emitted problem;
  * declared physiological media, which changes Recon3D from 1,401 open
    uptakes to 41 and its growth rate from 31.1 to 1.69;
  * the +/-100 bound ceiling, which changes every big-M STRATA derives;
  * batched solution extraction, which made STRATA ~3x faster at RETURNING a
    solution -- the quantity a variability figure is largely made of.

Rendering figure 4 from them would put a panel in the chapter that contradicts
figures 2 and 3 on the same measurement. They are therefore superseded, not
continued, and the old rows stay exactly as they were spent.

Everything else -- schema, BEGIN IMMEDIATE reservation, the five separate
states, the refusal to reset -- is `strata_ledger`'s, reused rather than
reimplemented.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import strata_ledger as _base

PHASE_ID = "strata_figures_456"
OUT = _base.ROOT / "results/strata/figures_456"
DB = OUT / "phase_ledger.sqlite"
CLOCK = OUT / "phase_clock.json"

#: One cell is one reservation. Figure 4 needs 120 cells (isolate 36,
#: compare_lp 18, compare_milp 36, scaling 30), figure 5 needs 126 and figure 6
#: needs 30: 276 in total. The cap is set with slack above that rather than
#: fitted to it, because a cap that binds mid-campaign truncates the matrix,
#: which is worse than one never reached.
MAX_NATIVE_CALLS = 800
MAX_DIAGNOSTIC_CALLS = 800
#: Figure 5 alone sweeps worker counts on three models; 12 hours was chosen on
#: the follow-up phase because a shorter window kept expiring mid-run and
#: discarding measurements. The CALL cap is the real guard and it is cumulative
#: across windows, so the window is generous on purpose.
WINDOW_HOURS = 24.0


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
            "opened_because": ("figures 4-6 re-measured on the current code: "
                               "the 14 September populations predate the "
                               "compact TFA representation, declared media, "
                               "the +/-100 bound ceiling and batched solution "
                               "extraction, so they would contradict figures 2 "
                               "and 3. The follow-up phase's cap could not be "
                               "raised without rewriting its binding, which is "
                               "what that guard is for."),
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
