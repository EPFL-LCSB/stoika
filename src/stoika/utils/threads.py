# File: src/stoika/utils/threads.py
"""
Portable max-thread detection.

Use :func:`detect_available_threads` everywhere instead of
``os.cpu_count()``. The helper is cgroup-aware (respects Docker / k8s /
HPC ``taskset`` limits on Linux), falls back gracefully on macOS /
Windows, and can be overridden by the ``STOIKA_MAX_THREADS`` env var.

Usage
-----

>>> from stoika.utils.threads import detect_available_threads
>>> n = detect_available_threads()

The number returned is **logical** CPU count by default. On systems
where hyperthreading hurts MILP performance, set
``STOIKA_MAX_THREADS`` to the physical-core count instead.
"""

from __future__ import annotations

import logging
import os

logger = logging.getLogger(__name__)


def detect_available_threads(default: int = 1) -> int:
    """Return the maximum number of threads available to this process.

    Order of preference:

    1. ``STOIKA_MAX_THREADS`` environment variable — explicit override.
       Useful for HPC submission scripts, container resource limits, or
       when the user wants to cap thread usage below the auto-detected
       value (e.g. to leave headroom for an interactive session).

    2. ``os.sched_getaffinity(0)`` on Linux — respects cgroups (Docker,
       k8s, systemd-run), ``taskset``, and ``numactl``. On a 64-core host
       running a Docker container with ``--cpus=8``, this returns 8 (not
       64). On macOS / Windows this attribute does not exist; we fall
       through.

    3. ``os.cpu_count()`` — logical CPU count. Fine on bare-metal and
       on macOS / Windows.

    4. ``default`` (= 1) — final fallback.

    Returns
    -------
    int
        Number of threads to use. Always ≥ 1.
    """
    # 1) Explicit override.
    env = os.environ.get("STOIKA_MAX_THREADS")
    if env:
        try:
            n = int(env)
            if n > 0:
                logger.info(
                    "[threads] STOIKA_MAX_THREADS=%d (env override)", n
                )
                return n
            logger.warning(
                "[threads] STOIKA_MAX_THREADS=%r is not positive; ignoring.",
                env,
            )
        except ValueError:
            logger.warning(
                "[threads] STOIKA_MAX_THREADS=%r is not an integer; ignoring.",
                env,
            )

    # 2) Linux cgroup / taskset / numactl-aware count.
    sched_getaffinity = getattr(os, "sched_getaffinity", None)
    if sched_getaffinity is not None:
        try:
            n = len(sched_getaffinity(0))
            if n > 0:
                logger.debug(
                    "[threads] os.sched_getaffinity → %d (cgroup-aware).", n
                )
                return n
        except OSError as exc:
            logger.debug("[threads] sched_getaffinity raised %s; continuing.", exc)

    # 3) Fallback to logical CPUs.
    n = os.cpu_count()
    if n and n > 0:
        logger.debug("[threads] os.cpu_count() → %d.", n)
        return int(n)

    # 4) Last resort.
    logger.warning("[threads] No thread-count source available; using default=%d.", default)
    return max(1, default)


def split_threads(total: int, n_workers: int) -> int:
    """Threads per worker when running ``n_workers`` parallel solver
    instances on ``total`` threads.

    Always returns ``≥ 1``. Useful when the parallelism layer is "P
    workers each running one Gurobi instance" — each Gurobi gets
    ``total // n_workers`` threads (no oversubscription).

    >>> split_threads(32, 8)
    4
    >>> split_threads(8, 16)
    1
    >>> split_threads(8, 1)
    8
    """
    if n_workers <= 0:
        return total
    return max(1, total // n_workers)
