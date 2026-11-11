"""`P_digest_v1` — a content identity for the ABSTRACT mathematical problem.

Layer 2 of ``Omega = (theta, phi, s, rho)``. Where
:mod:`stoika.core.state_digest` identifies the science, this identifies the
mathematical programme the science was compiled into — and nothing below it.

The pair is what makes the STRATA formulation experiment falsifiable. Compiling
one biological instance under two directionality encodings must leave the B
digest **identical** and the P digest **different**; if both move, the arms did
not share a biological problem and no parity claim is available.

WHAT IS INCLUDED
    variables with domains and bounds; linear constraints; quadratic terms;
    indicator and other general constraints; SOS objects; the objective
    expression and direction; and the formulation policy needed to explain the
    mathematics.

WHAT IS EXCLUDED
    backend-specific object identifiers; solver runtime state; and requested or
    effective solver parameters. A problem is the same problem whether it is
    about to be handed to Gurobi at Presolve=0 or to CPLEX at Presolve=2.

THE FORMULATION LABEL IS *NOT* HASHED
    ``formulation`` ("bigm" / "indicator") is reported alongside the digest as
    provenance, but it does not enter it. This is a deliberate contract choice
    and it is only sound because the label is REDUNDANT: the emitted
    mathematical objects already determine the distinction on their own.
    Measured on e_coli_core with the label withheld, the two encodings still
    digest differently (bc84d600f456c78d vs 20b5699dcb267ef7), and the
    difference localises to exactly ``constraints`` and
    ``indicator_constraints``.

    Hashing the label would make the identity depend on how a build was
    *described* rather than on what it *emitted*, so two builds that produced
    identical mathematics under different labels would falsely read as
    different problems -- and, worse, a build whose label said "indicator"
    while emitting big-M rows would falsely read as correct. The redundancy is
    guarded by
    ``tests/unit/strata/test_layer_identity_mutation_matrix.py``.

Emission order is deliberately not part of the identity: rows are sorted before
hashing, so a build that appends the same constraints in a different sequence
digests identically. Order is an artifact of construction, not mathematics.
"""

from __future__ import annotations

import hashlib
import json
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:  # layer boundary: see tests/unit/architecture/
    from stoika.optim.problem import AbstractOptimizationProblem

__all__ = [
    "P_DIGEST_VERSION",
    "canonical_problem_dict",
    "problem_digest",
    "problem_components",
]

P_DIGEST_VERSION = "P_digest_v1"


def _h(payload: Any) -> str:
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":"),
                   default=repr).encode()
    ).hexdigest()[:16]


def _num(x: Any) -> Any:
    if isinstance(x, bool) or x is None:
        return x
    if isinstance(x, float):
        return repr(x)
    return x


def _variables(problem: "AbstractOptimizationProblem") -> list:
    return sorted(
        [v.name, getattr(v, "type", "continuous"),
         _num(float(v.lb)), _num(float(v.ub))]
        for v in problem.variables
    )


def _constraints(problem: "AbstractOptimizationProblem") -> list:
    rows = []
    for c in problem.constraints:
        expr = sorted((k, _num(float(v))) for k, v in (c.expression or {}).items())
        rows.append([c.name, expr, _num(float(c.lb)), _num(float(c.ub))])
    return sorted(rows, key=lambda r: (r[0], json.dumps(r[1], default=repr)))


def _indicators(problem: "AbstractOptimizationProblem") -> list:
    rows = []
    for ic in getattr(problem, "indicator_constraints", None) or []:
        expr = sorted((k, _num(float(v)))
                      for k, v in (getattr(ic, "expression", None) or {}).items())
        rows.append([
            getattr(ic, "name", None),
            getattr(ic, "binary_variable", None),
            _num(getattr(ic, "active_value", None)),
            expr,
            getattr(ic, "sense", None),
            _num(getattr(ic, "rhs", None)),
        ])
    return sorted(rows, key=lambda r: (str(r[0]), str(r[1])))


def _sos(problem: "AbstractOptimizationProblem") -> list:
    rows = []
    for s in getattr(problem, "sos_constraints", None) or []:
        rows.append([
            getattr(s, "name", None),
            int(s.sos_type),
            list(s.variables),                       # ORDER IS SEMANTIC here
            [_num(float(w)) for w in (s.weights or [])],
        ])
    return sorted(rows, key=lambda r: (str(r[0]), r[1]))


def _objective(problem: "AbstractOptimizationProblem") -> dict:
    obj = problem.objective
    if obj is None:
        return {"linear": [], "quadratic": [], "direction": None}
    linear = sorted((k, _num(float(v)))
                    for k, v in (getattr(obj, "expression", None) or {}).items())
    quad = []
    for key, coeff in (getattr(obj, "quadratic_expression", None) or {}).items():
        pair = tuple(key) if isinstance(key, (tuple, list)) else (key, key)
        # a quadratic term is symmetric in its two variables
        quad.append([sorted(str(p) for p in pair), _num(float(coeff))])
    return {
        "linear": linear,
        "quadratic": sorted(quad, key=lambda q: json.dumps(q[0])),
        "direction": getattr(obj, "direction", None),
    }


def canonical_problem_dict(problem: "AbstractOptimizationProblem", *,
                           formulation: str | None = None) -> dict[str, Any]:
    """The problem's content, canonicalised and order-independent."""
    return {
        "version": P_DIGEST_VERSION,
        "formulation": formulation,
        "variables": _variables(problem),
        "constraints": _constraints(problem),
        "indicator_constraints": _indicators(problem),
        "sos_constraints": _sos(problem),
        "objective": _objective(problem),
    }


#: Keys of `canonical_problem_dict` that are provenance, not identity, and are
#: therefore excluded from the hashed content. See the module docstring.
NON_HASHED_KEYS = ("version", "formulation")


def problem_components(problem: "AbstractOptimizationProblem", *,
                       formulation: str | None = None) -> dict[str, str]:
    """Per-component sub-digests of the EMITTED mathematics, so a difference
    can be localised. ``formulation`` is accepted for symmetry with
    :func:`canonical_problem_dict` but is not part of the returned components.
    """
    canon = canonical_problem_dict(problem, formulation=formulation)
    return {k: _h(v) for k, v in canon.items() if k not in NON_HASHED_KEYS}


def problem_digest(problem: "AbstractOptimizationProblem", *,
                   formulation: str | None = None) -> dict[str, Any]:
    """`P_digest_v1` for an abstract problem.

    The digest covers the emitted mathematical objects ONLY. ``formulation`` is
    returned beside it as provenance and does not enter the hash — see the
    module docstring for why, and for the measurement showing the label is
    redundant.

    Deterministic across repeated construction of the same problem, and
    invariant to the order in which variables and constraints were emitted.
    Computable with no solver in the process.
    """
    components = problem_components(problem)
    return {
        "version": P_DIGEST_VERSION,
        "digest": _h({"version": P_DIGEST_VERSION, "components": components}),
        "components": components,
        "formulation_label": formulation,   # provenance, deliberately un-hashed
    }
