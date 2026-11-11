# src/stoika/utils/spawn_pool.py
"""
Every solver-bearing worker pool, started with an EXPLICIT spawn context.

WHY THIS MODULE EXISTS
----------------------
Parallelism here must be spawn, never fork, because
Gurobi is not fork-safe: forking clones the parent's LIVE Gurobi environment
into each child, which then deadlocks or segfaults. A common belief is that
`ProcessPoolExecutor` "defaults to spawn". That is true on macOS. **It is false
on Linux**, and measured on this machine:

    python 3.11.15, linux
    multiprocessing.get_start_method()          -> fork
    ProcessPoolExecutor()._mp_context           -> ForkContext -> fork

So every pool that relied on the default was forking. The rule was right, the
platform assumption underneath it was not, and nothing in the code said which
start method was actually in force.

`spawn_executor` therefore does two things: it passes an explicit spawn context,
and it makes the start method VISIBLE -- in the return value and in the log --
so the next reader does not have to know a platform detail to know what ran.
"""

from __future__ import annotations

import logging
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
from typing import Any

logger = logging.getLogger(__name__)

__all__ = ["REQUIRED_START_METHOD", "spawn_context", "spawn_executor",
           "spawn_pool", "start_method_report"]

#: Not a preference. A forked Gurobi environment is a crash, not a slowdown.
REQUIRED_START_METHOD = "spawn"


def spawn_context() -> Any:
    """The spawn context, obtained explicitly rather than inherited."""
    return multiprocessing.get_context(REQUIRED_START_METHOD)


def spawn_executor(max_workers: int | None = None, *, purpose: str = "",
                   **kwargs: Any) -> ProcessPoolExecutor:
    """A `ProcessPoolExecutor` that is spawn-backed on every platform.

    Callers keep their own initializer and picklable arguments: a spawn worker
    builds its own solver from scratch, which is the property that makes it
    safe, and is also why the pool cannot simply inherit a prepared model.
    """
    ctx = spawn_context()
    logger.info("worker pool%s: start method=%s, max_workers=%s",
                f" [{purpose}]" if purpose else "",
                ctx.get_start_method(), max_workers)
    return ProcessPoolExecutor(max_workers=max_workers, mp_context=ctx,
                               **kwargs)


def spawn_pool(processes: int | None = None, *, purpose: str = "") -> Any:
    """A `multiprocessing.Pool` that is spawn-backed on every platform.

    `spawn_executor` covers the `ProcessPoolExecutor` callers. The FVA paths in
    the solver interfaces use `Pool.starmap` instead, and a bare
    `multiprocessing.Pool()` inherits the platform default -- fork on Linux --
    exactly like a bare `ProcessPoolExecutor()` does. Same rule, same reason:
    those pools are started from a process holding a LIVE solver environment,
    and a forked one is a crash, not a slowdown.

    Returned as a context manager, so callers keep `with ... as pool:`.
    """
    ctx = spawn_context()
    logger.info("worker pool%s: start method=%s, processes=%s",
                f" [{purpose}]" if purpose else "",
                ctx.get_start_method(), processes)
    return ctx.Pool(processes=processes)


def start_method_report() -> dict[str, Any]:
    """What the platform would do by default, and what this project forces."""
    default_ctx = ProcessPoolExecutor(max_workers=1)
    try:
        inherited = getattr(default_ctx, "_mp_context", None)
        inherited_method = (inherited.get_start_method()
                            if inherited is not None else "unknown")
    finally:
        default_ctx.shutdown(wait=False)
    return {
        "platform_default_start_method": multiprocessing.get_start_method(),
        "process_pool_executor_default": inherited_method,
        "required_start_method": REQUIRED_START_METHOD,
        "explicit_context_start_method": spawn_context().get_start_method(),
        "platform_default_is_safe": inherited_method == REQUIRED_START_METHOD,
        "note": (
            "ProcessPoolExecutor defaults to spawn on macOS and to FORK on "
            "Linux. Relying on the default therefore forks on exactly the "
            "platform this project's long runs execute on."),
    }
