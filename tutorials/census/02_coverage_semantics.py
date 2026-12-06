# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Tutorial 2: coverage semantics, exact, bounded and unresolved
#
# A direct union query can end three ways, and CENSUS reports each one for
# what it is:
#
# | state | evidence | effect on the bracket |
# |---|---|---|
# | **confirmed** | a witness flux vector that uses the reaction | joins the inner bound A⁻ |
# | **excluded** | a proof that no support of size ≤ C uses it | leaves the outer bound A⁺ |
# | **unresolved** | anything else: a time or query limit, an unknown | stays in A⁺ \ A⁻ |
#
# The union is therefore always **bracketed**, A⁻ ⊆ A(C) ⊆ A⁺, and the
# bracket is valid at every moment of a run. Coverage is **exact** when the
# two bounds meet (A⁻ = A⁺, no reaction unresolved) and **bounded** otherwise;
# a bounded answer still says something true about every reaction.
#
# The toy is the one of tutorial 1 with one more product, so k* = 5 and the
# union has 10 members. It needs Gurobi and a Gurobi licence (see README).

# %%
import gurobipy as gp
from gurobipy import GRB

EPS, UB, DEMAND = 1e-3, 10.0, 1.0
PRODUCTS = (1, 2, 3, 4, 5)
REACTIONS = {f"{p}{i}": {f"P{i}": 1.0} for i in PRODUCTS for p in "ab"}
REACTIONS["x"] = {"Q": 1.0}                       # blocked decoy
REACTIONS["demand"] = {f"P{i}": -1.0 for i in PRODUCTS}
COUNTED = [r for r in REACTIONS if r != "demand"]
METABOLITES = sorted({m for st in REACTIONS.values() for m in st})


def query(j, size_limit):
    """Is there a support of size <= size_limit that uses j? Returns the solver status."""
    m = gp.Model()
    m.Params.OutputFlag = 0
    m.Params.Threads = 1
    v = {r: m.addVar(lb=0.0, ub=UB) for r in REACTIONS}
    v["demand"].LB = DEMAND
    z = {r: m.addVar(vtype=GRB.BINARY) for r in COUNTED}
    for met in METABOLITES:
        m.addConstr(gp.quicksum(st[met] * v[r] for r, st in REACTIONS.items() if met in st) == 0)
    for r in COUNTED:
        m.addConstr(v[r] <= UB * z[r])
        m.addConstr(v[r] >= EPS * z[r])
    m.addConstr(gp.quicksum(z.values()) <= size_limit)
    z[j].LB = 1.0
    m.optimize()
    return m.Status


class Bracket:
    """A⁻ ⊆ A(C) ⊆ A⁺, updated one query at a time."""

    def __init__(self, candidates):
        self.inner, self.outer = set(), set(candidates)

    def record(self, j, status):
        if status == GRB.OPTIMAL:           # a witness: confirmed
            self.inner.add(j)
        elif status == GRB.INFEASIBLE:      # a proof: excluded
            self.outer.discard(j)
        # any other status leaves j unresolved

    @property
    def unresolved(self):
        return self.outer - self.inner

    @property
    def coverage(self):
        return "exact" if not self.unresolved else "bounded"

    def check(self):
        assert self.inner <= self.outer, "a valid bracket never inverts"


# %% [markdown]
# ## A run that stops early is bounded, and still correct
#
# Allow only four queries (a stand-in for a time budget). Four reactions are
# settled; the other seven stay unresolved, and the bracket says exactly that.

# %%
C = 5
early = Bracket(COUNTED)
for j in ["a1", "b1", "x", "a2"]:
    early.record(j, query(j, C))
    early.check()
print("coverage:", early.coverage, "| |A-| =", len(early.inner), "| |A+| =", len(early.outer),
      "| unresolved:", sorted(early.unresolved))
assert early.coverage == "bounded"
assert early.inner == {"a1", "b1", "a2"} and "x" not in early.outer and len(early.unresolved) == 7

# %% [markdown]
# ## Completing the queries makes coverage exact
#
# Resuming from the saved bracket, the remaining queries close it: A⁻ = A⁺.

# %%
for j in sorted(early.unresolved):
    early.record(j, query(j, C))
    early.check()
print("coverage:", early.coverage, "| A(5) =", sorted(early.inner))
assert early.coverage == "exact" and len(early.inner) == 10 and "x" not in early.inner

# %% [markdown]
# ## A limit that is too small for the task is not "excluded"
#
# Below k* no support exists at all, so every query is infeasible and the
# union is empty: that is an exact, if uninformative, answer. The point is that
# an *unresolved* reaction and an *excluded* one are never conflated: only a
# proof moves a reaction out of A⁺.

# %%
below = Bracket(COUNTED)
for j in COUNTED:
    below.record(j, query(j, 4))
assert below.coverage == "exact" and below.inner == set() and below.outer == set()
print("C = 4 < k* = 5: A(4) is empty, exactly")
