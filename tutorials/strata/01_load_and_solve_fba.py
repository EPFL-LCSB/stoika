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
# # Tutorial 1: load a model, formulate FBA, solve it
#
# If you know COBRApy, you know `model.optimize()`: one call reads the
# model's solver objects and returns fluxes. STRATA splits that call into
# steps you can see and control. It keeps three objects apart:
#
# 1. the **metabolic model**: reactions, metabolites, stoichiometry, bounds
#    (including the medium) and the objective, as in any GEM;
# 2. the **stored optimization problem**: a named list of variables, their
#    bounds, the constraints and the objective, written down before any
#    solver is involved;
# 3. the **solver model**: the solver's own copy of that problem, the object
#    the optimizer actually works on.
#
# *Formulating* turns (1) into (2). *Constructing* turns (2) into (3).
# This tutorial does both for flux balance analysis (FBA) on the E. coli core
# model (95 reactions, 72 metabolites).
#
# You need `stoika` with the Gurobi extra and a Gurobi licence (free for
# academic users, or commercial); the size-limited licence bundled with
# `gurobipy` 12.0.3 expired on 23 November 2026. Every problem in these
# tutorials stays below 2000 variables and 2000 constraints.

# %%
from pathlib import Path

from stoika.io import load_model_auto_detect
from stoika.optim.inspection import describe_problem
from stoika.optim.problem_builder import ProblemBuilder
from stoika.solvers import GurobiInterface, SolverConfig

# Find the repository folder, whether this runs as a script or a notebook.
try:
    START = Path(__file__).resolve().parent
except NameError:  # in Jupyter, __file__ is undefined; the notebook folder is the cwd
    START = Path.cwd().resolve()
ROOT = next(p for p in [START, *START.parents] if (p / "models/e_coli").is_dir())

# %% [markdown]
# ## 1. Read the metabolic model
#
# `load_model_auto_detect` reads SBML, COBRApy JSON or MATLAB files and
# returns the metabolic model. Reactions keep their identifiers and bounds,
# exactly as in the file.

# %%
model = load_model_auto_detect(ROOT / "models/e_coli/e_coli_core/model.json")
glucose = model.reactions.get_by_id("EX_glc__D_e")
print(f"{len(model.reactions)} reactions, {len(model.metabolites)} metabolites")
print(f"glucose exchange bounds: [{glucose.lower_bound}, {glucose.upper_bound}]")

# %% [markdown]
# ## 2. Formulate the stored optimization problem
#
# `ProblemBuilder().build_fba_problem` writes the FBA problem: maximize the
# objective subject to steady-state mass balance (S v = 0) and flux bounds.
#
# `representation="signed_net"` gives each reaction a single variable that
# holds its net flux, with the reaction's own bounds. (The default,
# `"explicit_net"`, adds nonnegative forward and reverse variables per
# reaction, which thermodynamic constraints need; tutorial 2 uses it.)
#
# No solver is involved yet. `describe_problem` reports what was written.

# %%
problem = ProblemBuilder().build_fba_problem(model, representation="signed_net")
report = describe_problem(problem)
print("variables:  ", report["variables"]["total"])
print("constraints:", report["constraints"]["linear_rows"],
      f"({report['constraints']['equality_rows']} equalities)")
print("objective:  ", problem.objective.direction, problem.objective.expression)

# %% [markdown]
# Every variable and constraint carries a biological name. A reaction's flux
# variable has the reaction identifier. The mass balance of a metabolite is
# the constraint `stoich_<metabolite id>`. You can read any of them before
# the solver exists.

# %%
balance = problem.constraints["stoich_glc__D_e"]
print("mass balance of extracellular glucose:", balance.expression,
      f"= {balance.lb}")
flux = problem.variables["EX_glc__D_e"]
print("glucose exchange variable bounds:", flux.lb, flux.ub)

# %% [markdown]
# ## 3. Construct the solver model and optimize
#
# `GurobiInterface` is STRATA's interface to Gurobi.
# `build_problem_from_abstract` constructs the solver model from the stored
# problem. Numerical settings, such as the number of threads, go in a
# separate `SolverConfig`; they are not part of the formulation.

# %%
config = SolverConfig(output_verbosity_level=0,
                      solver_specific_params={"gurobi": {"Threads": 1}})
solver = GurobiInterface(model_name="e_coli_core_fba")
solver.build_problem_from_abstract(problem, config=config)
solution = solver.optimize()
print("status:", solution.status)
print("growth rate (1/h):", round(solution.objective_value, 6))

# %% [markdown]
# `solution.primals` maps each variable name to its value. In this
# representation the names are reaction identifiers, so these are the
# fluxes (mmol/gDW/h).

# %%
v = solution.primals
exchanges = {r: round(v[r], 3) for r in v if r.startswith("EX_") and abs(v[r]) > 1e-6}
print("nonzero exchange fluxes:", exchanges)

# %% [markdown]
# ## 4. Check the answer against the stored problem
#
# Because the stored problem lists every constraint explicitly, the answer
# can be checked independently of the solver: put the fluxes into each row
# and measure the largest violation of its bounds.

# %%
def worst_violation(problem, values):
    """Largest amount by which `values` violate a row or a variable bound."""
    rows = (
        max(c.lb - a, a - c.ub, 0.0)
        for c in problem.constraints
        for a in [sum(k * values[x] for x, k in c.expression.items())]
    )
    bounds = (max(x.lb - values[x.name], values[x.name] - x.ub, 0.0)
              for x in problem.variables)
    return max(max(rows), max(bounds))


worst = worst_violation(problem, v)
print(f"largest violation: {worst:.1e}")

# %% [markdown]
# ## Summary
#
# Formulating and constructing are separate calls, so you can read or change
# the stored problem before any solver model exists. The next tutorial adds
# thermodynamics to the same model.

# %%
assert solution.status == "optimal"
assert abs(solution.objective_value - 0.873922) < 1e-6
assert report["variables"]["total"] == 95  # one net-flux variable per reaction
assert report["constraints"]["linear_rows"] == 72  # one mass balance per metabolite
assert abs(v["EX_glc__D_e"] - glucose.lower_bound) < 1e-6  # glucose limits growth
assert worst < 1e-6
print("Tutorial 1 checks passed.")
