"""Reporting for constraint emission and removal that would otherwise be silent.

WHY THIS MODULE EXISTS. ``persistent_scan_worker._add_per_probe_activity_witness``
never emitted a constraint between ``55443c88`` (2026-05-07) and 2026-08-09:
``GurobiInterface.add_constraint`` requires ``ub``, both of its calls omitted it,
every call raised ``TypeError`` before reaching ``names.append``, and a bare
``except Exception: pass`` around each one swallowed it. Fifteen months of MiN
probe classifications were therefore made with no activity witness at any ε, and
nothing anywhere said so. The missing argument is one defect; the swallow that
hid it is the other, and it is the one that generalises.

So: a call that emits or removes a row is a call that changes the feasible set.
When it fails, the problem the solver answers is not the problem the caller
described, and every number downstream is about a different model. That is never
something to pass over quietly, however plausible the failure looks locally.

    from stoika.utils.emission_guard import remove_constraint_or_report

    remove_constraint_or_report(solver, name, context="maxflip phi cut")

``tests/unit/optim/test_no_silent_emission_swallow.py`` walks the AST of
``src/stoika`` and fails on any ``try`` whose body calls an emission
function and whose handler neither logs nor re-raises, so the pattern cannot
come back by copy-paste.

DEDUPLICATION, NOT SUPPRESSION. These calls sit inside per-reaction loops, so a
signature mismatch produces one failure per reaction per probe — hundreds of
thousands of identical lines, which is its own way of being ignored. The first
failure of each (operation, exception type) pair is logged in full at ERROR; the
rest increment a counter that :func:`emission_failure_summary` returns and that
:func:`log_emission_failure_summary` prints at the end of a run. Nothing is ever
discarded, and the first line always names the defect.
"""

from __future__ import annotations

import logging
from typing import Any

logger = logging.getLogger(__name__)

#: (operation, exception type) -> count. Process-local, like the failures.
_FAILURES: dict[tuple[str, str], int] = {}


def emission_failure_summary() -> dict[str, int]:
    """``"operation/ExceptionType" -> count`` for this process.

    Empty when every emission and removal succeeded. A harness that wants to
    assert on it should assert emptiness, not on a threshold.
    """
    return {f"{op}/{exc}": n for (op, exc), n in sorted(_FAILURES.items())}


def reset_emission_failures() -> None:
    """Clear the counters. For tests; production has no reason to call it."""
    _FAILURES.clear()


def report_emission_failure(
    operation: str,
    target: str,
    exc: BaseException,
    *,
    context: str = "",
    log: logging.Logger | None = None,
) -> None:
    """Record that a row could not be emitted or removed, at ERROR.

    Parameters
    ----------
    operation
        What was attempted, e.g. ``"add_constraint"`` or ``"remove_constraint"``.
    target
        The row name, or the reaction the row belongs to.
    exc
        The exception. Its type and message both go in the log — a bare
        "failed to add constraint" is nearly as useless as silence, because the
        defect that started this was a ``TypeError`` on a signature and only the
        message says so.
    context
        Optional caller-side note, e.g. which scan phase this was.
    """
    key = (operation, type(exc).__name__)
    seen = _FAILURES.get(key, 0)
    _FAILURES[key] = seen + 1
    if seen:
        return
    (log or logger).error(
        "[emission] %s('%s') FAILED%s: %s: %s. The solver's feasible set is not "
        "the one this caller described, so every result computed from it is "
        "about a different problem. Further failures of this kind are counted "
        "rather than repeated; see emission_failure_summary().",
        operation,
        target,
        f" ({context})" if context else "",
        type(exc).__name__,
        exc,
    )


def log_emission_failure_summary(log: logging.Logger | None = None) -> bool:
    """Log the tally if anything failed. Returns True when something did."""
    summary = emission_failure_summary()
    if not summary:
        return False
    (log or logger).error(
        "[emission] %d distinct emission/removal failure kind(s) this process: "
        "%s. Results computed after the first are not about the intended "
        "problem.",
        len(summary),
        ", ".join(f"{k} x{v}" for k, v in summary.items()),
    )
    return True


def remove_constraint_or_report(
    solver: Any,
    name: str,
    *,
    context: str = "",
    log: logging.Logger | None = None,
) -> bool:
    """``solver.remove_constraint(name)``, reporting failure instead of hiding it.

    Removal failure is not a cosmetic problem on a persistent solver: the row
    stays in the model and applies to the NEXT probe, which then answers a
    question nobody asked. ``GurobiInterface.remove_constraint`` already returns
    quietly for a name it does not know, so anything that reaches this handler
    is a real solver error.

    Returns True when the row was removed.
    """
    try:
        solver.remove_constraint(name)
    except Exception as exc:  # noqa: BLE001 - reported, not swallowed
        report_emission_failure(
            "remove_constraint", name, exc, context=context, log=log
        )
        return False
    return True
