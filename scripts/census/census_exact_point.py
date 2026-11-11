"""Verify a supplied rational point against native linear rows, without a solver."""
from fractions import Fraction

from census_linear_certificate import rational


def verify_exact_point(rows, variables, point):
    if set(point) != {v["name"] for v in variables}:
        return {"valid": False, "failures": ["incomplete exact point"]}
    values = {name: Fraction(value) for name, value in point.items()}
    failures = []
    for variable in variables:
        value = values[variable["name"]]
        if variable["lb"] is not None and value < rational(variable["lb"]):
            failures.append("lower bound: " + variable["name"])
        if variable["ub"] is not None and value > rational(variable["ub"]):
            failures.append("upper bound: " + variable["name"])
        if variable["type"] != "C" and value.denominator != 1:
            failures.append("integrality: " + variable["name"])
    for row in rows:
        lhs = sum((rational(c) * values[j] for j, c in row["expression"].items()), Fraction(0))
        rhs = rational(row["rhs"])
        valid = lhs == rhs if row["sense"] == "=" else lhs <= rhs if row["sense"] == "<" else lhs >= rhs
        if not valid:
            failures.append("row: " + row["name"])
    return {"valid": not failures, "failures": failures, "rows_checked": len(rows),
            "variables_checked": len(variables), "tolerance": 0,
            "scope": "Exact binary-rational native coefficients, bounds and supplied rational primals"}
