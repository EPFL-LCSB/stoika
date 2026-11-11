"""Conservative stopping predicates for integer reaction-coverage objectives.

An incumbent is an existence witness, never an exclusion certificate.  These
predicates consume a solver's global bound; certification remains conditional
on the solver's numerical policy and on the unchanged target formulation.
"""
from __future__ import annotations

import math


BOUND_STATUSES = frozenset({"optimal", "time_limit", "time_limit_feasible",
                            "node_limit", "iteration_limit", "solution_limit"})


def zero_unseen_coverage_proven(*, status: str, best_bound: float | None,
                                n_unseen: int, sense: str,
                                tolerance: float = 1e-6) -> bool:
    """Prove an integer maximum coverage is zero, with a numerical margin.

    ``sense='max_active'`` consumes an upper bound on sum(active[unseen]).
    ``sense='min_inactive'`` consumes a lower bound on sum(inactive[unseen]).
    Missing/nonfinite bounds and numerically suspect terminal states fail open.
    A bound claiming negative possible coverage is inconsistent with the known
    feasible family and is also rejected.
    """
    if sense not in {"max_active", "min_inactive"}:
        raise ValueError(f"unsupported coverage objective: {sense}")
    if n_unseen <= 0 or status not in BOUND_STATUSES or best_bound is None:
        return False
    if not math.isfinite(best_bound):
        return False
    upper = best_bound if sense == "max_active" else n_unseen - best_bound
    return -tolerance <= upper < 1.0 - tolerance
