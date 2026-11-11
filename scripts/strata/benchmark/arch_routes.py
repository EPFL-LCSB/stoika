#!/usr/bin/env python
"""Three construction/execution routes over ONE frozen registry.

    O  optlang variables/constraints/objective, built through its supported
       batch API, then driven by supported optlang operations.
       LABEL: "optlang interface on pyTFA-derived problem".
       It is NOT permitted to skip optlang, and it is NOT called pyTFA -- the
       registry replay measures no part of pyTFA's biological preparation.

    S  STRATA's own AbstractOptimizationProblem and its production native
       translator (GurobiInterface.build_problem_from_abstract).
       LABEL: "STRATA on reference formulation".
       Deliberately NOT an MPS load returning a native handle: that would
       measure the file reader, not the abstract layer.

    G  direct gurobipy construction from the same registry.
       LABEL: "direct-native control". Not pyTFA.

    M  direct gurobipy MATRIX API: one addMVar for every column, one scipy
       CSR matrix and one addMConstr for every row.
       LABEL: "direct-native matrix API". The fastest supported native path,
       so the direct-native control is not itself an object-per-row idiom.

Every route is built in the registry's emitted order so the native inputs are
comparable field by field, and every route uses efficient supported batch
construction -- an intentionally slow optlang baseline would be a rigged
control.
"""

from __future__ import annotations

import subprocess
import sys
import time
from pathlib import Path

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "src"))

unfx = float.fromhex
ROUTE_LABELS = {
    "O": "optlang, Constraint(expression) idiom",
    "P": "optlang, set_linear_coefficients idiom",
    "S": "STRATA on reference formulation",
    "G": "direct-native control",
    "M": "direct-native matrix API",
}


def _bounds(sense: str, rhs: float) -> tuple[float, float]:
    """A Gurobi row carries one sense and one RHS; STRATA/optlang want lb/ub."""
    inf = float("inf")
    if sense == "<":
        return -inf, rhs
    if sense == ">":
        return rhs, inf
    if sense == "=":
        return rhs, rhs
    raise ValueError(f"unhandled row sense {sense!r}")


# ------------------------------------------------------------------ route G
def build_G(reg: dict) -> tuple[object, dict]:
    import gurobipy as gp
    from gurobipy import GRB

    t = {}
    t0 = time.monotonic()
    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)
    env.start()
    m = gp.Model("arch_G", env=env)
    vt = {"C": GRB.CONTINUOUS, "B": GRB.BINARY, "I": GRB.INTEGER,
          "S": GRB.SEMICONT, "N": GRB.SEMIINT}
    xs = m.addVars(
        len(reg["variables"]),
        lb=[unfx(v["lb"]) for v in reg["variables"]],
        ub=[unfx(v["ub"]) for v in reg["variables"]],
        obj=[unfx(v["obj"]) for v in reg["variables"]],
        vtype=[vt[v["vtype"]] for v in reg["variables"]],
        name=[v["name"] for v in reg["variables"]])
    xl = [xs[i] for i in range(len(reg["variables"]))]
    t["interface_objects_s"] = time.monotonic() - t0

    t0 = time.monotonic()
    for r in reg["rows"]:
        expr = gp.LinExpr([unfx(c) for _, c in r["terms"]],
                          [xl[i] for i, _ in r["terms"]])
        rhs = unfx(r["rhs"])
        if r["sense"] == "<":
            m.addLConstr(expr, GRB.LESS_EQUAL, rhs, name=r["name"])
        elif r["sense"] == ">":
            m.addLConstr(expr, GRB.GREATER_EQUAL, rhs, name=r["name"])
        else:
            m.addLConstr(expr, GRB.EQUAL, rhs, name=r["name"])
    m.ModelSense = reg["model_sense"]
    m.ObjCon = unfx(reg["objective_constant"])
    t["rows_s"] = time.monotonic() - t0

    t0 = time.monotonic()
    m.update()
    t["native_flush_s"] = time.monotonic() - t0
    t["total_s"] = sum(t.values())
    return m, t


# ------------------------------------------------------------------ route M
def build_M(reg: dict) -> tuple[object, dict]:
    """Route G's problem, built through gurobipy's matrix API.

    Everything a reader of the registry has to do -- decoding the hex floats,
    assembling the sparse matrix, the name lists -- is inside the timed
    region, exactly as it is for every other route; so are the names, because
    every other route names every variable and every row.

    The CSR is assembled from the registry's own (index, coefficient) pairs in
    emitted order, without canonicalising: duplicates and explicit zeros reach
    Gurobi exactly as they reach ``addLConstr`` in route G, and the equality
    gate decides whether the two native models agree.
    """
    import gurobipy as gp
    import numpy as np
    import scipy.sparse as sp
    from gurobipy import GRB

    if reg.get("general_constraints") or reg.get("sos"):
        # route G emits linear rows only; refuse rather than diverge silently
        raise NotImplementedError("route M handles linear rows only; this "
                                  "registry carries general/SOS constructs")
    t = {}
    t0 = time.monotonic()
    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)
    env.start()
    m = gp.Model("arch_M", env=env)
    vt = {"C": GRB.CONTINUOUS, "B": GRB.BINARY, "I": GRB.INTEGER,
          "S": GRB.SEMICONT, "N": GRB.SEMIINT}
    V = reg["variables"]
    n = len(V)
    x = m.addMVar(
        n,
        lb=np.fromiter((unfx(v["lb"]) for v in V), dtype=float, count=n),
        ub=np.fromiter((unfx(v["ub"]) for v in V), dtype=float, count=n),
        obj=np.fromiter((unfx(v["obj"]) for v in V), dtype=float, count=n),
        vtype=np.array([vt[v["vtype"]] for v in V]),
        name=[v["name"] for v in V])
    t["interface_objects_s"] = time.monotonic() - t0

    t0 = time.monotonic()
    R = reg["rows"]
    if R:
        indptr = np.empty(len(R) + 1, dtype=np.int64)
        indptr[0] = 0
        indices: list[int] = []
        data: list[float] = []
        for j, r in enumerate(R):
            for i, c in r["terms"]:
                indices.append(i)
                data.append(unfx(c))
            indptr[j + 1] = len(indices)
        A = sp.csr_matrix((np.asarray(data, dtype=float),
                           np.asarray(indices, dtype=np.int64), indptr),
                          shape=(len(R), n))
        sense = np.array([{"<": GRB.LESS_EQUAL, ">": GRB.GREATER_EQUAL,
                           "=": GRB.EQUAL}[r["sense"]] for r in R])
        rhs = np.fromiter((unfx(r["rhs"]) for r in R), dtype=float,
                          count=len(R))
        m.addMConstr(A, x, sense, rhs, name=[r["name"] for r in R])
    m.ModelSense = reg["model_sense"]
    m.ObjCon = unfx(reg["objective_constant"])
    t["rows_s"] = time.monotonic() - t0

    t0 = time.monotonic()
    m.update()
    t["native_flush_s"] = time.monotonic() - t0
    t["total_s"] = sum(t.values())
    return m, t


# ------------------------------------------------------------------ route S
def build_S(reg: dict) -> tuple[object, dict]:
    from stoika.optim.problem import AbstractOptimizationProblem
    from stoika.optim.variables import OptimizationVariable
    from stoika.optim.constraints import OptimizationConstraint
    from stoika.optim.objective import OptimizationObjective
    from stoika.solvers import GurobiInterface
    from stoika.solvers.config import DEFAULT_MILP_CONFIG

    t = {}
    t0 = time.monotonic()
    kind = {"C": "continuous", "B": "binary", "I": "integer"}
    variables = [OptimizationVariable(name=v["name"], lb=unfx(v["lb"]),
                                      ub=unfx(v["ub"]), type=kind[v["vtype"]])
                 for v in reg["variables"]]
    names = [v["name"] for v in reg["variables"]]
    constraints = []
    for r in reg["rows"]:
        lb, ub = _bounds(r["sense"], unfx(r["rhs"]))
        constraints.append(OptimizationConstraint(
            name=r["name"],
            expression={names[i]: unfx(c) for i, c in r["terms"]},
            lb=lb, ub=ub))
    obj_expr = {v["name"]: unfx(v["obj"]) for v in reg["variables"]
                if unfx(v["obj"]) != 0.0}
    objective = OptimizationObjective(
        expression=obj_expr,
        direction="min" if reg["model_sense"] == 1 else "max")
    ap = AbstractOptimizationProblem(
        name="arch_S", variables_init=variables,
        constraints_init=constraints, objective=objective)
    t["interface_objects_s"] = time.monotonic() - t0

    t0 = time.monotonic()
    si = GurobiInterface(model_name="arch_S")
    si.build_problem_from_abstract(ap, config=DEFAULT_MILP_CONFIG)
    gm = si._solver_problem
    gm.setParam("OutputFlag", 0)
    t["native_emit_s"] = time.monotonic() - t0

    t0 = time.monotonic()
    gm.update()
    t["native_flush_s"] = time.monotonic() - t0
    t["total_s"] = sum(t.values())
    return (si, gm), t


# ------------------------------------------------------------------ route O
def build_O(reg: dict) -> tuple[object, dict]:
    from optlang import gurobi_interface as OG

    t = {}
    t0 = time.monotonic()
    kind = {"C": "continuous", "B": "binary", "I": "integer"}
    ovars = [OG.Variable(v["name"], lb=unfx(v["lb"]), ub=unfx(v["ub"]),
                         type=kind[v["vtype"]]) for v in reg["variables"]]
    by_i = ovars
    model = OG.Model(name="arch_O")
    model.add(ovars)
    model.update()
    t["interface_objects_s"] = time.monotonic() - t0

    t0 = time.monotonic()
    cons = []
    for r in reg["rows"]:
        lb, ub = _bounds(r["sense"], unfx(r["rhs"]))
        expr = sum((unfx(c) * by_i[i] for i, c in r["terms"]), 0)
        cons.append(OG.Constraint(expr, lb=None if lb == -float("inf") else lb,
                                  ub=None if ub == float("inf") else ub,
                                  name=r["name"]))
    model.add(cons)
    model.update()
    t["rows_s"] = time.monotonic() - t0

    t0 = time.monotonic()
    obj_terms = [(unfx(v["obj"]), by_i[i])
                 for i, v in enumerate(reg["variables"]) if unfx(v["obj"]) != 0.0]
    model.objective = OG.Objective(
        sum((c * x for c, x in obj_terms), 0),
        direction="min" if reg["model_sense"] == 1 else "max")
    model.update()
    t["native_flush_s"] = time.monotonic() - t0
    t["total_s"] = sum(t.values())
    return model, t


def build_P(reg: dict) -> tuple[object, dict]:
    """optlang again -- but the idiom cobrapy and pyTFA actually use.

    ``build_O`` hands ``Constraint`` a finished expression built with
    ``sum(c * v)``. That is a supported optlang API, and on sparse rows it is
    fine. On a DENSE row it is catastrophic: the cytosolic proton balance of
    iJO1366 carries 1,952 terms and costs 122.98 s to express that way, because
    the cost of canonicalising the symbolic sum is steeply superlinear in the
    number of terms.

    Neither cobrapy nor pyTFA builds rows like that. They create the constraint
    empty and accumulate coefficients through ``set_linear_coefficients``, which
    writes straight to the solver. The same proton row costs 0.006 s that way --
    a factor of 20,746 on one row.

    Reporting only ``build_O`` as "optlang" would therefore be a rigged control,
    so both idioms are measured and both are reported. The gap between them is
    itself the finding: one interface, two supported ways to say the same thing,
    four orders of magnitude apart.
    """
    from optlang import gurobi_interface as OG
    from optlang.symbolics import Zero

    t = {}
    t0 = time.monotonic()
    kind = {"C": "continuous", "B": "binary", "I": "integer"}
    ovars = [OG.Variable(v["name"], lb=unfx(v["lb"]), ub=unfx(v["ub"]),
                         type=kind[v["vtype"]]) for v in reg["variables"]]
    model = OG.Model(name="arch_P")
    model.add(ovars)
    model.update()
    t["interface_objects_s"] = time.monotonic() - t0

    t0 = time.monotonic()
    cons = []
    for r in reg["rows"]:
        lb, ub = _bounds(r["sense"], unfx(r["rhs"]))
        cons.append(OG.Constraint(Zero, lb=None if lb == -float("inf") else lb,
                                  ub=None if ub == float("inf") else ub,
                                  name=r["name"]))
    model.add(cons)
    model.update()
    for c, r in zip(cons, reg["rows"]):
        c.set_linear_coefficients({ovars[i]: unfx(v) for i, v in r["terms"]})
    t["rows_s"] = time.monotonic() - t0

    t0 = time.monotonic()
    model.objective = OG.Objective(Zero, direction="min" if reg["model_sense"] == 1
                                   else "max")
    model.objective.set_linear_coefficients(
        {ovars[i]: unfx(v["obj"]) for i, v in enumerate(reg["variables"])
         if unfx(v["obj"]) != 0.0})
    model.update()
    t["native_flush_s"] = time.monotonic() - t0
    t["total_s"] = sum(t.values())
    return model, t


BUILDERS = {"O": build_O, "P": build_P, "S": build_S, "G": build_G,
            "M": build_M}


def native_model(route: str, handle) -> object:
    """The Gurobi model underneath each route, for field-level comparison."""
    if route in ("G", "M"):
        return handle
    if route == "S":
        return handle[1]
    return handle.problem          # optlang Model -> gurobipy Model
