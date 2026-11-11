"""Exact checking of linear infeasibility rays; this module starts no solver.

The checked coefficients are the exact binary rational values returned by the
native model API. This proves a property of that serialized linear model, not
of rounded biological data or an entire mixed-integer search tree.
"""
from __future__ import annotations

from fractions import Fraction
import math


def rational(value: float) -> Fraction:
    value = float(value)
    if not math.isfinite(value):
        raise ValueError("nonfinite certificate data")
    return Fraction.from_float(value)


def verify_farkas(rows: list[dict], variables: list[dict], multipliers: list[float]) -> dict:
    """Check lambda A x <= lambda b against all variable bounds exactly.

    Equality row multipliers can have either sign; <= requires nonnegative
    multipliers and >= requires nonpositive ones. A strictly positive minimum
    violation is required. No tolerance is used to accept the certificate.
    """
    if len(rows) != len(multipliers):
        raise ValueError("incomplete row multipliers")
    names = [v["name"] for v in variables]
    if len(set(names)) != len(names):
        raise ValueError("duplicate variables")
    coefficients = dict.fromkeys(names, Fraction(0))
    rhs = Fraction(0)
    failures = []
    for row, value in zip(rows, multipliers):
        weight = rational(value)
        sense = row["sense"]
        if sense not in {"<", ">", "="}:
            raise ValueError("unknown row sense")
        if (sense == "<" and weight < 0) or (sense == ">" and weight > 0):
            failures.append("invalid multiplier sign: " + row["name"])
        rhs += weight * rational(row["rhs"])
        for name, coefficient in row["expression"].items():
            if name not in coefficients:
                raise ValueError("unknown variable " + name)
            coefficients[name] += weight * rational(coefficient)
    lower = Fraction(0)
    for variable in variables:
        coefficient = coefficients[variable["name"]]
        if not coefficient:
            continue
        bound = variable["lb"] if coefficient > 0 else variable["ub"]
        if bound is None:
            failures.append("unbounded minimizing direction: " + variable["name"])
        else:
            lower += coefficient * rational(bound)
    margin = lower - rhs
    if margin <= 0:
        failures.append("nonpositive exact infeasibility margin")
    return {"valid": not failures, "failures": failures,
            "exact_margin": str(margin), "margin_float": float(margin),
            "scope": "Exact binary-rational native linear rows and bounds; no integrality proof"}


def audit_linear_point(rows: list[dict], variables: list[dict], point: dict,
                       *, tolerance: float = 1e-8, integer: bool = False) -> dict:
    if set(point) != {v["name"] for v in variables}:
        return {"valid": False, "failures": ["incomplete native point"]}
    if not all(math.isfinite(value) for value in point.values()):
        return {"valid": False, "failures": ["nonfinite native point"]}
    errors = []
    for row in rows:
        lhs = math.fsum(coefficient * point[name] for name, coefficient in row["expression"].items())
        error = (max(0., lhs - row["rhs"]) if row["sense"] == "<" else
                 max(0., row["rhs"] - lhs) if row["sense"] == ">" else abs(lhs - row["rhs"]))
        errors.append((error, row["name"]))
    for variable in variables:
        value = point[variable["name"]]
        error = max(0., (variable["lb"] - value) if variable["lb"] is not None else 0.,
                    (value - variable["ub"]) if variable["ub"] is not None else 0.,
                    abs(value - round(value)) if integer and variable["type"] != "C" else 0.)
        errors.append((error, variable["name"]))
    return {"valid": all(error <= tolerance for error, _ in errors),
            "max_violation": max((error for error, _ in errors), default=0.),
            "failures": [name for error, name in errors if error > tolerance],
            "tolerance": tolerance, "checks_integrality": integer}


def native_linear_data(model) -> tuple[list[dict], list[dict]]:
    """Extract a plain linear model without invoking any optimizer."""
    if model.NumGenConstrs or model.NumQConstrs:
        raise ValueError("a purely linear native model is required")
    variables = [{"name": v.VarName, "type": v.VType,
                  "lb": None if v.LB <= -1e100 else v.LB,
                  "ub": None if v.UB >= 1e100 else v.UB} for v in model.getVars()]
    rows = []
    for constraint in model.getConstrs():
        row = model.getRow(constraint)
        rows.append({"name": constraint.ConstrName, "sense": constraint.Sense,
                     "rhs": constraint.RHS,
                     "expression": {row.getVar(i).VarName: row.getCoeff(i) for i in range(row.size())}})
    return rows, variables
