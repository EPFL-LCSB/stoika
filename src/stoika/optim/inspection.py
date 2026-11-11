"""Solver-free structural inspection of an abstract problem.

One report function. It answers "what shape is this mathematical programme?"
without importing or building a backend, which is the property that makes it
usable as layer-identity evidence: a description that required a solver to
produce would be a description of the solver's model, not of ours.

Named ``inspection`` rather than ``inspect`` so it cannot shadow the standard
library module inside this package.
"""

from __future__ import annotations

from collections import Counter
from typing import TYPE_CHECKING, Any

from stoika.core.state_digest import biological_state_digest
from stoika.optim.canonical import problem_digest

if TYPE_CHECKING:  # layer boundary: see tests/unit/architecture/
    from stoika.optim.problem import AbstractOptimizationProblem

__all__ = ["describe_problem"]


def describe_problem(problem: "AbstractOptimizationProblem", *,
                     model: Any = None,
                     formulation: str | None = None) -> dict[str, Any]:
    """A structural report plus both layer identities.

    Parameters
    ----------
    problem
        The abstract problem. Never translated; no backend is imported.
    model
        The biological model the problem was compiled from. Optional — when
        given, ``B_digest_v1`` is included so the report carries both halves of
        the layer identity in one object.
    formulation
        The formulation policy (e.g. ``"bigm"`` / ``"indicator"``), recorded
        into ``P_digest_v1`` because it is part of the mathematics.
    """
    by_domain = Counter(getattr(v, "type", "continuous") for v in problem.variables)

    finite_rows = 0
    equality_rows = 0
    free_rows = 0
    nnz = 0
    for c in problem.constraints:
        expr = c.expression or {}
        nnz += len(expr)
        lb, ub = float(c.lb), float(c.ub)
        if lb == ub:
            equality_rows += 1
        if lb == float("-inf") and ub == float("inf"):
            free_rows += 1
        else:
            finite_rows += 1

    sos_by_type = Counter(int(s.sos_type)
                          for s in (getattr(problem, "sos_constraints", None) or []))
    obj = problem.objective
    n_linear = len(getattr(obj, "expression", None) or {}) if obj else 0
    n_quad = len(getattr(obj, "quadratic_expression", None) or {}) if obj else 0

    report: dict[str, Any] = {
        "name": getattr(problem, "name", None),
        "formulation": formulation,
        "variables": {
            "total": len(problem.variables),
            "by_domain": dict(sorted(by_domain.items())),
        },
        "constraints": {
            "linear_rows": len(problem.constraints),
            "equality_rows": equality_rows,
            "free_rows": free_rows,
            "bounded_rows": finite_rows,
            "nonzeros": nnz,
        },
        "indicator_constraints": len(
            getattr(problem, "indicator_constraints", None) or []),
        "sos_constraints": {
            "total": sum(sos_by_type.values()),
            "by_type": {f"SOS{k}": v for k, v in sorted(sos_by_type.items())},
        },
        "objective": {
            "direction": getattr(obj, "direction", None) if obj else None,
            "linear_terms": n_linear,
            "quadratic_terms": n_quad,
        },
        "P_digest": problem_digest(problem, formulation=formulation),
    }
    if model is not None:
        report["B_digest"] = biological_state_digest(model)
    return report
