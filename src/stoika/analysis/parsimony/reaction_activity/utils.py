# File: src/stoika/analysis/reaction_activity/utils.py
"""
Shared Utility Functions
========================

Common utilities for reaction activity analysis including:
- Caching and file operations
- Data chunking for parallel processing
- Result compilation and validation
- Memory optimization
- Solver configuration

These utilities are used across multiple analysis modules to ensure
consistent behavior and performance optimization.
"""

from __future__ import annotations

from collections.abc import Iterator
import gc
from itertools import islice
import json
import logging
import os
from pathlib import Path
from typing import Any

logger = logging.getLogger(__name__)

# NOTE (2026-05-28): the scan MILP config has a single source of truth at
# ``stoika.solvers.config.BINARY_MILP_CONFIG``. A divergent copy used to
# live here (NumericFocus=2, 600s) but was vestigial — no live solve used
# it — and collided by name with the canonical one. It was deleted; the
# package re-exports the canonical config from its ``__init__``.


# ============================================================================
# File Operations and Caching
# ============================================================================


def save_json_atomic(path: Path, payload: dict) -> None:
    """
    Save JSON data to file atomically using a temporary file.

    This prevents corruption if the process is interrupted during writing.
    The temporary file is written first, then atomically renamed to the target.

    Parameters
    ----------
    path : Path
        Target file path for the JSON data
    payload : dict
        Dictionary to serialize as JSON

    Notes
    -----
    - Creates parent directories if they don't exist
    - Uses .tmp suffix for temporary file
    - Atomic rename is guaranteed on POSIX systems

    Examples
    --------
    >>> from pathlib import Path
    >>> save_json_atomic(Path("results.json"), {"status": "complete"})

    """
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w") as f:
        json.dump(payload, f, indent=2, default=str)
    os.replace(tmp, path)  # Atomic on POSIX


# Alias for backward compatibility
_save_json_atomic = save_json_atomic


# ============================================================================
# Data Processing Utilities
# ============================================================================


def chunked(iterable, size: int) -> Iterator[tuple]:
    """
    Split an iterable into chunks of specified size.

    Useful for dividing work across parallel processes. The last chunk
    may be smaller than the specified size.

    Parameters
    ----------
    iterable : iterable
        Any iterable to be chunked
    size : int
        Maximum size of each chunk

    Yields
    ------
    tuple
        Chunks of the iterable, each containing up to 'size' elements

    Examples
    --------
    >>> list(chunked(range(10), 3))
    [(0, 1, 2), (3, 4, 5), (6, 7, 8), (9,)]

    >>> reaction_chunks = list(chunked(reaction_ids, chunk_size=16))
    >>> print(f"Split {len(reaction_ids)} reactions into {len(reaction_chunks)} chunks")

    """
    it = iter(iterable)
    while True:
        chunk = tuple(islice(it, size))
        if not chunk:
            return
        yield chunk


# ============================================================================
# Result Compilation
# ============================================================================


def compile_results_batch(
    reaction_ids: set[str],
    fu_results: dict[str, dict[str, float | None]],
    bu_results: dict[str, dict[str, float | None]],
    status: str,
) -> dict[str, dict[str, Any]]:
    """
    Compile directionality scan results in batch for better performance.

    Combines FU (forward use) and BU (backward use) scan results into a
    unified format indicating which directions are possible for each reaction.

    Parameters
    ----------
    reaction_ids : set[str]
        Set of reaction IDs to compile results for
    fu_results : dict[str, dict[str, float | None]]
        Forward use scan results with keys like 'max_fu', 'min_fu'
    bu_results : dict[str, dict[str, float | None]]
        Backward use scan results with keys like 'max_bu', 'min_bu'
    status : str
        Status to assign to all reactions (e.g., 'always_present', 'optional')

    Returns
    -------
    dict[str, dict[str, Any]]
        Compiled results with structure:
        {
            reaction_id: {
                'status': str,
                'fwd_possible': bool,  # True if max_fu > 0.5
                'bwd_possible': bool,  # True if max_bu > 0.5
            }
        }

    Notes
    -----
    A direction is considered "possible" if the maximum value of the
    corresponding use variable exceeds 0.5 (binary threshold).

    Examples
    --------
    >>> results = compile_results_batch(
    ...     reaction_ids={"R1", "R2"},
    ...     fu_results={"R1": {"max_fu": 1.0}, "R2": {"max_fu": 0.0}},
    ...     bu_results={"R1": {"max_bu": 0.0}, "R2": {"max_bu": 1.0}},
    ...     status="optional",
    ... )
    >>> print(results["R1"])
    {'status': 'optional', 'fwd_possible': True, 'bwd_possible': False}

    """
    results = {}
    for r_id in reaction_ids:
        fu_data = fu_results.get(r_id, {})
        bu_data = bu_results.get(r_id, {})
        max_fu = fu_data.get("max_fu", 0)
        max_bu = bu_data.get("max_bu", 0)
        # If a Phase-2 probe timed out it stores `None`. Treat unknown
        # directionality as POSSIBLE (pessimistic) so the downstream MOPHU
        # model doesn't drop a direction the reaction may actually need.
        fwd_possible = True if max_fu is None else (max_fu > 0.5)
        bwd_possible = True if max_bu is None else (max_bu > 0.5)
        results[r_id] = {
            "status": status,
            "fwd_possible": fwd_possible,
            "bwd_possible": bwd_possible,
        }
    return results


# Alias for backward compatibility
_compile_results_batch = compile_results_batch


# ============================================================================
# Validation Utilities
# ============================================================================


def validate_scan_results(
    scan_results: dict[str, Any],
    expected_reactions: set[str],
    variable_type: str,
) -> bool:
    """
    Validate that scan results contain expected reactions.

    Checks for missing reactions in scan results and logs warnings
    if any are found.

    Parameters
    ----------
    scan_results : dict[str, Any]
        Scan results dictionary with reaction IDs as keys
    expected_reactions : set[str]
        Set of reaction IDs that should be present in results
    variable_type : str
        Type of variable scanned (e.g., 'FU', 'BU', 'NU') for logging

    Returns
    -------
    bool
        True if all expected reactions are present, False otherwise

    Examples
    --------
    >>> scan_results = {"R1": {...}, "R2": {...}}
    >>> expected = {"R1", "R2", "R3"}
    >>> is_valid = validate_scan_results(scan_results, expected, "FU")
    >>> # Logs: "FU scan missing results for 1 reactions"

    """
    missing_reactions = expected_reactions - set(scan_results.keys())
    if missing_reactions:
        logger.warning(
            f"{variable_type} scan missing results for {len(missing_reactions)} reactions"
        )
        return False
    return True


# Alias for backward compatibility
_validate_scan_results = validate_scan_results


# ============================================================================
# Memory Optimization
# ============================================================================


def optimize_memory_usage() -> None:
    """
    Optimize memory usage by forcing garbage collection.

    Useful after large data processing operations to reclaim memory
    before starting new expensive computations. Can help prevent
    memory errors in long-running analyses.

    Examples
    --------
    >>> # After processing large scan results
    >>> optimize_memory_usage()
    >>> # Memory is reclaimed before next analysis phase

    """
    gc.collect()


# ============================================================================
# NU-solution decoding (shared, strict-by-default)
# ============================================================================
#
# Canonical home (consolidation refactor Stage 1, 2026-05-28) for the
# strict NU decoder previously duplicated in
# a separate workflow and reinvented as an
# inline guard in ``maxflip_enumeration.py``. Resolves audit finding F1:
# strict-by-default (any missing primal raises) with an explicit lenient
# opt-in for the legacy ``master_solve`` path that historically tolerated
# missing primals.


class IncompletePrimalsError(RuntimeError):
    """A solver returned a solution missing one or more required NU primals.

    Raised by :func:`decode_nu_solution` when ``require_complete=True``
    and at least one reaction in ``nu_var_name`` has no primal value in
    ``sol.primals``. In a certified scan a witness with incomplete
    primals MUST NOT be trusted — a missing NU value silently decoding to
    ``0`` (active) would falsely enlarge the active superset.
    """


def decode_nu_solution(
    sol: Any,
    nu_var_name: dict[str, str],
    *,
    require_complete: bool = True,
) -> dict[str, int]:
    """Strictly decode a solver solution into ``{reaction_id: NU∈{0,1}}``.

    ``NU = 1`` ⇒ reaction inactive/absent, ``NU = 0`` ⇒ active/present.

    When ``require_complete`` (the certified-mode default) and any
    reaction in ``nu_var_name`` has no primal in ``sol.primals``, raise
    :class:`IncompletePrimalsError`. This is the safety guard the
    certification path relies on: an incumbent is only admitted to the
    active superset if every NU value is present (so the active set is
    exactly the set of ``NU < 0.5`` entries, not a default-to-0
    artefact).

    Pass ``require_complete=False`` for the legacy ``master_solve`` path
    that tolerates missing primals — in that mode missing entries are
    DROPPED from the returned dict (never defaulted to active).
    """
    nu: dict[str, int] = {}
    missing: list[str] = []
    primals = getattr(sol, "primals", None) if sol is not None else None
    for rid, nname in nu_var_name.items():
        v = primals.get(nname) if primals else None
        if v is None:
            missing.append(rid)
        else:
            nu[rid] = 1 if float(v) > 0.5 else 0
    if require_complete and missing:
        raise IncompletePrimalsError(
            f"{len(missing)}/{len(nu_var_name)} NU primals missing "
            f"(sample: {missing[:5]})",
        )
    return nu
