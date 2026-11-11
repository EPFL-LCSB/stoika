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
# # Tutorial 3: checking certificates exactly
#
# A floating-point solver says "feasible" or "infeasible" up to tolerances.
# CENSUS only counts an answer once its **certificate** passes a check that
# uses no tolerance at all:
#
# * a **confirmation** carries a witness flux vector. The check converts it to
#   exact rationals and verifies steady state, bounds, the task, the activity
#   floor and the size limit with zero tolerance;
# * an **exclusion** carries a proof. The simplest kind, a **zero-elimination
#   certificate**, is a chain of metabolite balances, each of which forces its
#   remaining reactions to zero; a reaction forced to zero cannot carry the
#   floor. (The paper's other exclusion proofs are UNSAT answers of Z3 and
#   cvc5 checked by Ethos, and VIPR-checked rational MILP certificates; see
#   `docs/census/TOOLCHAIN.md`.)
#
# This tutorial needs no solver: it checks certificates for the toy of
# tutorial 1 with Python's `fractions` module.

# %%
from fractions import Fraction

EPS, UB, DEMAND = Fraction(1, 1000), Fraction(10), Fraction(1)
REACTIONS = {f"{p}{i}": {f"P{i}": 1} for i in (1, 2, 3, 4) for p in "ab"}
REACTIONS["x"] = {"Q": 1}
REACTIONS["demand"] = {f"P{i}": -1 for i in (1, 2, 3, 4)}
COUNTED = [r for r in REACTIONS if r != "demand"]
METABOLITES = sorted({m for st in REACTIONS.values() for m in st})


def check_witness(flux, size_limit, uses):
    """Exact check that ``flux`` is a support of size <= size_limit using ``uses``."""
    v = {r: Fraction(flux.get(r, 0.0)).limit_denominator(10**9) for r in REACTIONS}
    for met in METABOLITES:
        balance = sum(st[met] * v[r] for r, st in REACTIONS.items() if met in st)
        if balance != 0:
            return f"steady state violated at {met}: {balance}"
    if any(not (0 <= v[r] <= UB) for r in REACTIONS) or v["demand"] < DEMAND:
        return "bounds or task violated"
    active = {r for r in COUNTED if v[r] != 0}
    if any(v[r] < EPS for r in active):
        return "an active reaction is below the activity floor"
    if len(active) > size_limit:
        return f"support has {len(active)} > {size_limit} reactions"
    if uses not in active:
        return f"{uses} is not active"
    return "confirmed"


# %% [markdown]
# ## A witness, as a solver returns it
#
# Solver output carries rounding noise. Rationalising it recovers the intended
# point, and the exact check then holds with no tolerance.

# %%
solver_point = {"a1": 1.0000000000002, "b2": 0.9999999999998, "a3": 1.0, "b4": 1.0,
                "demand": 1.0}
verdict = check_witness(solver_point, size_limit=4, uses="b2")
print("witness for b2:", verdict)
assert verdict == "confirmed"

# %% [markdown]
# A point that misses the balance by more than rounding is refused, however
# small the violation looks in floating point.

# %%
bad = dict(solver_point, b2=0.999)
verdict = check_witness(bad, size_limit=4, uses="b2")
print("perturbed witness:", verdict)
assert verdict.startswith("steady state violated")


# %% [markdown]
# ## A zero-elimination certificate for the decoy x
#
# Q is made by x and consumed by nothing. Its balance reads v_x = 0, so x is
# forced to zero, can never carry the floor and is excluded at every size
# limit. The checker below accepts a certificate (a list of metabolites) only if
# every listed balance, given the reactions already forced to zero, has all its
# remaining coefficients of one sign on non-negative fluxes.


# %%
def check_zero_elimination(certificate, target):
    forced = set()
    for met in certificate:
        terms = {r: st[met] for r, st in REACTIONS.items() if met in st and r not in forced}
        if not terms or not (all(c > 0 for c in terms.values()) or all(c < 0 for c in terms.values())):
            return f"{met} does not force its reactions to zero"
        forced |= set(terms)          # sum of same-sign terms on v >= 0 equals 0
    return "excluded" if target in forced else f"{target} is not forced to zero"


print("x:", check_zero_elimination(["Q"], "x"))
assert check_zero_elimination(["Q"], "x") == "excluded"
# P1 is made by a1, b1 and drained by the demand: its balance forces nothing.
assert check_zero_elimination(["P1"], "a1").endswith("does not force its reactions to zero")
