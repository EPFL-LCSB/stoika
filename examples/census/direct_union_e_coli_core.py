"""Direct union of e_coli_core for ATP maintenance, with its coverage bracket.

Finds the minimum size k* of the ATP-maintenance task on e_coli_core (every
internal reaction counted, activity floor 1e-3), then asks one direct question
per counted reaction at C = k*: "is there a support of size <= C that uses
it?". Prints the bracket A- <= A(C) <= A+ and checks that coverage is exact,
that every witness satisfies steady state, and that the union is never empty.

    python examples/census/direct_union_e_coli_core.py [--size-limit C]

Needs Gurobi and a Gurobi licence (the size-limited licence bundled with
``gurobipy`` 12.0.3 expired on 23 November 2026); each MILP has about 400
variables and 600 constraints.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import gurobipy as gp
from gurobipy import GRB

MODEL = Path(__file__).resolve().parents[2] / "models/e_coli/e_coli_core/model.json"
EPS, TASK, ATP_DEMAND = 1e-3, "ATPM", 8.39


def load():
    data = json.loads(MODEL.read_text())
    rxns = {r["id"]: (r["metabolites"], float(r["lower_bound"]), float(r["upper_bound"]))
            for r in data["reactions"]}
    counted = [r for r in rxns if not r.startswith("EX_") and "BIOMASS" not in r and r != TASK]
    return rxns, counted


def build(rxns, counted, size_limit=None):
    m = gp.Model()
    m.Params.OutputFlag = 0
    m.Params.Threads = 1
    v, z = {}, {}
    for r, (_, lb, ub) in rxns.items():
        v[r] = m.addVar(lb=lb, ub=ub)
    v[TASK].LB = ATP_DEMAND
    for r in counted:  # |v_r| >= EPS when active, v_r = 0 otherwise
        _, lb, ub = rxns[r]
        z[r] = m.addVar(vtype=GRB.BINARY)
        fwd, rev = m.addVar(ub=max(ub, 0.0)), m.addVar(ub=max(-lb, 0.0))
        d = m.addVar(vtype=GRB.BINARY)
        m.addConstr(v[r] == fwd - rev)
        m.addConstr(fwd <= max(ub, 0.0) * d)
        m.addConstr(rev <= max(-lb, 0.0) * (1 - d))
        m.addConstr(fwd + rev <= max(ub, -lb, 0.0) * z[r])
        m.addConstr(fwd + rev >= EPS * z[r])
    mets = sorted({met for st, _, _ in rxns.values() for met in st})
    for met in mets:
        m.addConstr(gp.quicksum(st[met] * v[r] for r, (st, _, _) in rxns.items() if met in st) == 0)
    if size_limit is not None:
        m.addConstr(gp.quicksum(z.values()) <= size_limit)
    return m, v, z


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--size-limit", type=int, default=None, help="C (default: k*)")
    args = ap.parse_args()
    rxns, counted = load()

    m, v, z = build(rxns, counted)
    m.setObjective(gp.quicksum(z.values()), GRB.MINIMIZE)
    m.optimize()
    assert m.Status == GRB.OPTIMAL, "the task is infeasible on this model"
    k_star = round(m.ObjVal)
    size_limit = k_star if args.size_limit is None else args.size_limit
    print(f"k* = {k_star} of {len(counted)} counted reactions; size limit C = {size_limit}")

    inner, outer = set(), set(counted)
    for j in counted:
        m, v, z = build(rxns, counted, size_limit)
        z[j].LB = 1.0
        m.optimize()
        if m.Status == GRB.OPTIMAL:
            inner.add(j)
            active = [r for r in counted if z[r].X > 0.5]
            assert len(active) <= size_limit and j in active
            for met in {mm for st, _, _ in rxns.values() for mm in st}:
                bal = sum(st[met] * v[r].X for r, (st, _, _) in rxns.items() if met in st)
                assert abs(bal) < 1e-6, f"witness for {j} violates steady state at {met}"
        elif m.Status == GRB.INFEASIBLE:
            outer.discard(j)
    unresolved = outer - inner
    coverage = "exact" if not unresolved else "bounded"
    print(f"|A-| = {len(inner)}, |A+| = {len(outer)}, coverage {coverage}")
    print("A(C) =", " ".join(sorted(inner)))
    assert inner <= outer and coverage == "exact" and (size_limit < k_star or inner)


if __name__ == "__main__":
    main()
