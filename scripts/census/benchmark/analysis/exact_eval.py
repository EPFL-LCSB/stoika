"""Exact evaluation of an existing witness point against a saved CENSUS query spec (no solver).

A spec (``bench_family.build_spec``) has real variables (``real_names``), Boolean variables
(``active_names``: one activity bit per counted reaction that is not fixed at zero, plus the
prefix-counter helpers ``__census_counter_i_k``), constants for fixed variables (``fixed``) and
a list of assertion terms. Given a witness point (values of the frozen family's variables):

* every real variable takes the point's value (exact rationals; a missing coordinate is a failure);
* a fixed variable must equal its fixed constant in the point (otherwise the point is not a point
  of this query);
* every activity bit is forced by its own assertion ``a_j <=> (v_j >= eps or v_j <= -eps)`` together
  with ``a_j or v_j = 0``; it is set to ``v_j != 0`` and then checked by those assertions;
* every counter helper is forced by its definition ``h <=> f(earlier bits)``; it is computed in
  definition order.

So the assignment is the only possible extension of the point's real coordinates, and evaluating
every assertion with tolerance 0 decides exactly whether the point answers the saved query. Types
are kept strict (a Boolean is never compared with a number).
"""
from __future__ import annotations

import json
from fractions import Fraction

COUNTER_PREFIX = "__census_counter_"


class EvalError(ValueError):
    pass


def _num(v):
    if not isinstance(v, Fraction):
        raise EvalError("numeric operand expected")
    return v


def _bool(v):
    if not isinstance(v, bool):
        raise EvalError("Boolean operand expected")
    return v


def ev(term, x, a):
    op = term[0]
    if op == "num":
        return Fraction(term[1], term[2])
    if op == "var":
        return x[term[1]]
    if op == "boolvar":
        return a[term[1]]
    if op == "truth":
        return bool(term[1])
    if op == "add":
        return sum((_num(ev(t, x, a)) for t in term[1:]), Fraction(0))
    if op == "mul":
        return _num(ev(term[1], x, a)) * _num(ev(term[2], x, a))
    if op == "le":
        return _num(ev(term[1], x, a)) <= _num(ev(term[2], x, a))
    if op == "ge":
        return _num(ev(term[1], x, a)) >= _num(ev(term[2], x, a))
    if op == "eq":
        p, q = ev(term[1], x, a), ev(term[2], x, a)
        if isinstance(p, bool) != isinstance(q, bool):
            raise EvalError("eq between a Boolean and a number")
        return p == q
    if op == "iff":
        return _bool(ev(term[1], x, a)) == _bool(ev(term[2], x, a))
    if op == "or":
        return any(_bool(ev(t, x, a)) for t in term[1:])
    if op == "not":
        return not _bool(ev(term[1], x, a))
    if op == "ite":
        return ev(term[2], x, a) if _bool(ev(term[1], x, a)) else ev(term[3], x, a)
    raise EvalError("unknown operator " + str(op))


def assignment(spec: dict, point: dict):
    """The forced full assignment of the spec's variables from a point, or (None, None, problems)."""
    problems = []
    x = {}
    for n in spec["real_names"]:
        if n not in point:
            problems.append("missing coordinate " + n)
            continue
        x[n] = Fraction(point[n])
    for n, val in spec["fixed"].items():
        if n in point and Fraction(point[n]) != Fraction(val):
            problems.append("fixed variable differs: " + n)
    if problems:
        return None, None, problems
    fixed = {n: Fraction(v) for n, v in spec["fixed"].items()}
    bits = spec["cardinality_encoding"]["counted_activity_bits"]
    a = {}
    for j in bits:
        v = x[j] if j in x else fixed[j]
        a[j] = v != 0
    for t in spec["assertions"]:
        if t[0] == "iff" and t[1][0] == "boolvar" and t[1][1].startswith(COUNTER_PREFIX):
            a[t[1][1]] = _bool(ev(t[2], x, a))
    missing = [n for n in spec["active_names"] if n not in a]
    if missing:
        return None, None, ["unassigned Boolean " + missing[0]]
    return x, a, []


def evaluate(spec: dict, point: dict, *, cache: dict | None = None, keys: list | None = None) -> dict:
    """Exact verdict of one point on one spec. ``cache``/``keys`` share results of identical assertion
    terms between specs for the same point (keys[i] is the JSON text of assertion i)."""
    x, a, problems = assignment(spec, point)
    if problems:
        return {"satisfies": False, "n_failed": None, "failures": problems[:5], "n_assertions": len(spec["assertions"])}
    failed = []
    for i, t in enumerate(spec["assertions"]):
        if cache is not None:
            k = keys[i]
            if k not in cache:
                cache[k] = ev(t, x, a)
            ok = cache[k]
        else:
            ok = ev(t, x, a)
        if not _bool(ok):
            failed.append(i)
    return {"satisfies": not failed, "n_failed": len(failed),
            "failures": [json.dumps(spec["assertions"][i])[:160] for i in failed[:3]],
            "n_assertions": len(spec["assertions"])}


def assertion_keys(spec: dict) -> list:
    return [json.dumps(t, separators=(",", ":")) for t in spec["assertions"]]
