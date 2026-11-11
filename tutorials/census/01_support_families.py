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
# # Tutorial 1: support families, the minimum size k* and the union A(C)
#
# CENSUS asks which reactions of a metabolic model *can* take part in a task
# when the active part of the network is kept small. Three objects carry the
# question:
#
# * a **support** is the set of counted reactions that carry flux in one
#   steady-state flux vector meeting the task, each active one carrying at
#   least the activity floor ε;
# * the **support family** F(C) collects every support of size at most C
#   (the size limit, or budget); its smallest size is the **minimum size k\***;
# * the **union** A(C) is every reaction that appears in at least one support
#   of F(C).
#
# Enumerating F(C) answers the question but can be astronomically large. CENSUS
# instead asks one *direct* question per reaction j: "is there a support of
# size at most C that uses j?". This tutorial builds the smallest CENSUS
# fixture and shows both routes. It needs Gurobi; the model has 9 binary and
# 9 continuous variables, far inside the restricted licence.

# %%
import gurobipy as gp
from gurobipy import GRB

EPS = 1e-3      # activity floor: an active counted reaction carries >= EPS
UB = 10.0       # flux upper bound of every producing reaction
DEMAND = 1.0    # the task: the demand reaction carries at least this flux

# Four products P1..P4, each made by either of two reactions (a_i or b_i) and
# drained together by one demand; the decoy x makes Q, which nothing consumes.
REACTIONS = {f"{p}{i}": {f"P{i}": 1.0} for i in (1, 2, 3, 4) for p in "ab"}
REACTIONS["x"] = {"Q": 1.0}
REACTIONS["demand"] = {f"P{i}": -1.0 for i in (1, 2, 3, 4)}
COUNTED = [r for r in REACTIONS if r != "demand"]
METABOLITES = sorted({m for st in REACTIONS.values() for m in st})


def task_model(size_limit=None):
    """The task family as a MILP: steady state, task, floor and size limit."""
    m = gp.Model("census_toy")
    m.Params.OutputFlag = 0
    m.Params.Threads = 1
    v = {r: m.addVar(lb=0.0, ub=UB, name=f"v_{r}") for r in REACTIONS}
    v["demand"].LB = DEMAND
    z = {r: m.addVar(vtype=GRB.BINARY, name=f"z_{r}") for r in COUNTED}
    for met in METABOLITES:
        m.addConstr(gp.quicksum(st[met] * v[r] for r, st in REACTIONS.items() if met in st) == 0)
    for r in COUNTED:  # z_r = 1 <=> reaction r is active (carries >= EPS)
        m.addConstr(v[r] <= UB * z[r])
        m.addConstr(v[r] >= EPS * z[r])
    if size_limit is not None:
        m.addConstr(gp.quicksum(z.values()) <= size_limit)
    return m, v, z


# %% [markdown]
# ## The minimum size k*
#
# Minimising the number of active counted reactions gives k*.

# %%
m, v, z = task_model()
m.setObjective(gp.quicksum(z.values()), GRB.MINIMIZE)
m.optimize()
k_star = round(m.ObjVal)
print("k* =", k_star)
assert m.Status == GRB.OPTIMAL and k_star == 4

# %% [markdown]
# ## Route 1: enumerate the minimum supports
#
# Each solve returns one support; a no-good cut removes it and the next solve
# finds another. Here there are 2^4 = 16 of them, one per choice of a_i or b_i.

# %%
m, v, z = task_model(size_limit=k_star)
supports = []
while True:
    m.optimize()
    if m.Status != GRB.OPTIMAL:
        break
    support = frozenset(r for r in COUNTED if z[r].X > 0.5)
    supports.append(support)
    m.addConstr(gp.quicksum(z[r] for r in support) <= len(support) - 1)
union_by_enumeration = frozenset().union(*supports)
print(len(supports), "minimum supports; union:", sorted(union_by_enumeration))
assert len(supports) == 16 and len(union_by_enumeration) == 8

# %% [markdown]
# ## Route 2: ask for the union directly
#
# One feasibility question per counted reaction: fix z_j = 1 and keep the size
# limit. A feasible answer is a **witness** that j belongs to A(C); an
# infeasible answer **excludes** j. Nine questions settle the union, however
# many supports the family has.


# %%
def direct_union(size_limit):
    members, excluded = set(), set()
    for j in COUNTED:
        m, v, z = task_model(size_limit=size_limit)
        z[j].LB = 1.0
        m.optimize()
        if m.Status == GRB.OPTIMAL:
            members.add(j)
        elif m.Status == GRB.INFEASIBLE:
            excluded.add(j)
    return members, excluded


members, excluded = direct_union(k_star)
print("A(k*) =", sorted(members), "| excluded:", sorted(excluded))
assert members == union_by_enumeration and excluded == {"x"}

# %% [markdown]
# ## A larger budget admits non-minimal supports
#
# At C = 5 the family also contains supports that use both a_i and b_i for one
# product, so it is larger than 16, yet the union is unchanged: the decoy x
# still never helps the task.

# %%
members5, excluded5 = direct_union(5)
assert members5 == members and excluded5 == {"x"}
print("A(5) = A(4):", members5 == members)
