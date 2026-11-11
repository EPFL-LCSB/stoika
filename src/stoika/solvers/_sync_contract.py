"""
Private declaration snapshots for the deliberately limited sync APIs.

These fingerprints compare supported abstract fields, not native solver state.
Only built-in scalar/tuple data are retained: mutating a caller's original
declaration cannot silently change the recorded baseline.
"""

from __future__ import annotations

import hashlib
import json
import math
from typing import Any

from stoika.utils.exceptions import SolverError
from stoika.utils.numerics import EPSILON


def _digest(value: Any) -> str:
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def row_kind(lb: float, ub: float) -> str:
    """Match the existing native builder's equality/range classification."""
    if abs(lb - ub) < EPSILON:
        return "equality"
    if math.isfinite(lb) and math.isfinite(ub):
        return "range"
    if math.isfinite(ub):
        return "upper"
    if math.isfinite(lb):
        return "lower"
    return "free"


def declaration_snapshot(problem: Any) -> dict[str, Any]:
    """Capture immutable field fingerprints; never retain caller-owned objects."""
    variables = sorted((v.name, v.type) for v in problem.variables)
    rows = sorted((c.name, sorted(c.expression.items())) for c in problem.constraints)
    indicators = sorted(
        (
            c.name,
            c.binary_variable,
            c.active_value,
            sorted(c.expression.items()),
            c.sense,
            c.rhs,
        )
        for c in problem.indicator_constraints
    )
    sos = [
        (s.name, s.sos_type, list(s.variables), list(s.weights or []))
        for s in problem.sos_constraints
    ]
    objective = problem.objective
    quadratic = sorted(
        (list(pair), value) for pair, value in objective.quadratic_expression.items()
    )
    return {
        "variables": _digest(variables),
        "rows": _digest(rows),
        "indicators": _digest(indicators),
        "sos": _digest(sos),
        "quadratic_objective": _digest(quadratic),
        "objective": _digest(
            (sorted(objective.expression.items()), objective.direction)
        ),
        "row_bounds": _digest(
            sorted((c.name, c.lb, c.ub) for c in problem.constraints)
        ),
        "row_kinds": {c.name: row_kind(c.lb, c.ub) for c in problem.constraints},
    }


def validate_sync(
    problem: Any,
    baseline: dict[str, Any] | None,
    *,
    backend: str,
) -> dict[str, Any]:
    """Reject unsupported/invalid edits before a native setter can be called."""

    def reject(detail: str) -> None:
        message = (
            f"Unsupported {backend} synchronization: {detail}. "
            "Rebuild with build_problem_from_abstract before continuing."
        )
        raise SolverError(message, solver_name=backend)

    if baseline is None:
        reject(
            "no current abstract-build snapshot "
            "(native edits or file loading invalidate it)"
        )

    names = [v.name for v in problem.variables]
    if len(set(names)) != len(names):
        reject("duplicate variable names")
    known = set(names)
    for variable in problem.variables:
        if (
            math.isnan(variable.lb)
            or math.isnan(variable.ub)
            or variable.lb == math.inf
            or variable.ub == -math.inf
            or variable.lb > variable.ub
        ):
            reject(f"invalid variable bounds for {variable.name!r}")

    row_names = [c.name for c in problem.constraints]
    if len(set(row_names)) != len(row_names):
        reject("duplicate row names")
    for row in problem.constraints:
        if (
            math.isnan(row.lb)
            or math.isnan(row.ub)
            or row.lb == math.inf
            or row.ub == -math.inf
            or row.lb > row.ub
        ):
            reject(f"invalid row bounds for {row.name!r}")
        if any(
            name not in known or not math.isfinite(value)
            for name, value in row.expression.items()
        ):
            reject(f"invalid coefficients or references in row {row.name!r}")

    objective = problem.objective
    if objective.direction not in {"min", "max"} or any(
        name not in known or not math.isfinite(value)
        for name, value in objective.expression.items()
    ):
        reject("invalid linear objective")

    current = declaration_snapshot(problem)
    assert baseline is not None  # reject above always raises
    for key in ("variables", "rows", "indicators", "sos", "quadratic_objective"):
        if current[key] != baseline[key]:
            reject(f"changed {key} declaration")

    if backend == "cplex":
        for key in ("row_bounds", "objective"):
            if current[key] != baseline[key]:
                reject(f"changed {key}; this adapter synchronizes variable bounds only")
    else:
        for name, kind in current["row_kinds"].items():
            previous = baseline["row_kinds"][name]
            if kind != previous and {kind, previous} & {"range", "free"}:
                reject(f"changed range/free row class for {name!r}")
    return current
