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
# # Tutorial 4: four routes to the same change
#
# A change, here "glucose uptake at most 5 mmol/gDW/h", can enter at any of
# the three objects from tutorial 1:
#
# | route | you edit | then |
# |---|---|---|
# | A | the metabolic model | formulate and construct again |
# | B | the stored problem | construct again |
# | C | the stored problem | checked update of the existing solver model |
# | D | the solver model | nothing |
#
# All four give the same optimum. They differ in cost and, more
# importantly, in **where the change lives**: a later formulation or
# construction keeps it or loses it depending on the route. We use the TFA
# problem of tutorial 2.

# %%
import time
from pathlib import Path

from stoika.io import load_model_auto_detect
from stoika.model_setup.thermo_setup import ThermoSetupConfig, setup_thermo_model
from stoika.optim.constraints import OptimizationConstraint
from stoika.optim.problem_builder import ProblemBuilder
from stoika.solvers import GurobiInterface, SolverConfig
from stoika.utils.exceptions import SolverError

try:
    START = Path(__file__).resolve().parent
except NameError:  # in Jupyter, __file__ is undefined; the notebook folder is the cwd
    START = Path.cwd().resolve()
ROOT = next(p for p in [START, *START.parents] if (p / "models/e_coli").is_dir())
CONFIG = SolverConfig(output_verbosity_level=0,
                      solver_specific_params={"gurobi": {"Threads": 1}})
GLC = "EX_glc__D_e"

# %%
model = load_model_auto_detect(ROOT / "models/e_coli/e_coli_core/model.json")
tmodel = setup_thermo_model(model, ThermoSetupConfig(
    thermo_data_filepath=ROOT / "models/e_coli/e_coli_core/thermo.json",
    compartment_data_filepath=ROOT / "models/e_coli/e_coli_core/compartments.json",
)).thermo_model
tmodel.prepare_thermo_data(assume_input_dgf_units=tmodel.thermo_db_units)


def formulate():
    """Stored TFA problem from the metabolic model as it is now."""
    return ProblemBuilder().build_tfba_problem(tmodel)


def construct(problem):
    """New solver model from a stored problem."""
    solver = GurobiInterface(model_name="routes")
    solver.build_problem_from_abstract(problem, config=CONFIG)
    return solver


# %% [markdown]
# ## 1. Apply the change four ways
#
# Each route is timed from the edit to a solver model ready to optimize.
# Routes C and D start from a solver model constructed before the change.

# %%
results = {}

# A: edit the metabolic model, then formulate and construct.
tmodel.reactions.get_by_id(GLC).lower_bound = -5.0
start = time.perf_counter()
solver_a = construct(formulate())
results["A metabolic model"] = (time.perf_counter() - start, solver_a)
tmodel.reactions.get_by_id(GLC).lower_bound = -10.0  # back to the original medium

# B: edit the stored problem, then construct.
problem_b = formulate()
problem_b.variables[GLC].lb = -5.0
start = time.perf_counter()
solver_b = construct(problem_b)
results["B stored problem"] = (time.perf_counter() - start, solver_b)

# C: edit the stored problem, then a checked update of the existing solver model.
problem_c = formulate()
solver_c = construct(problem_c)
problem_c.variables[GLC].lb = -5.0
start = time.perf_counter()
solver_c.sync_from_abstract(problem_c)
results["C checked update"] = (time.perf_counter() - start, solver_c)

# D: edit the solver model only.
problem_d = formulate()
solver_d = construct(problem_d)
start = time.perf_counter()
solver_d.change_variable_bounds(GLC, lb=-5.0)
results["D solver model"] = (time.perf_counter() - start, solver_d)

growth = {}
for route, (seconds, solver) in results.items():
    growth[route] = solver.optimize().objective_value
    print(f"{route:18s} {seconds:7.4f} s   growth {growth[route]:.6f} /h")

# %% [markdown]
# Routes A and B construct a new solver model (A also formulates the
# problem again); routes C and D edit the solver model that already exists.
# On a model this small every route takes milliseconds and the order of the
# timings can change from run to run; the routes differ in the work they
# repeat, not in the answer.
#
# ## 2. Where the change lives
#
# Now construct each route's solver model again from its stored problem.

# %%
print("B, constructed again from problem_b:", round(construct(problem_b).optimize().objective_value, 6))
c_again = construct(problem_c).optimize().objective_value
print("C, constructed again from problem_c:", round(c_again, 6))
print("D, constructed again from problem_d:", round(construct(problem_d).optimize().objective_value, 6))
print("a new formulation from the metabolic model:", round(construct(formulate()).optimize().objective_value, 6))

# %% [markdown]
# * Route D's edit existed only in its solver model. Constructing again from
#   the unchanged stored problem restores the original medium (growth back
#   to 0.873922 /h).
# * Routes B and C recorded the change in the stored problem, so every later
#   construction keeps it. A *new formulation* from the metabolic model does
#   not, because the metabolic model was never told.
# * Route A recorded it in the metabolic model (here we reset it), so every
#   later formulation would keep it.
#
# Pick the route by how long the change should last.
#
# ## 3. A change the checked update refuses
#
# Some assumptions are not a single bound. "Acetate secretion is at least
# 10 % of glucose uptake" relates two fluxes:
# EX_ac_e + 0.1 EX_glc__D_e >= 0 (uptake is negative flux). The metabolic
# model has no place for it, but the stored problem does: add it once as a
# named constraint.
#
# A checked update cannot add a constraint, so it refuses, *before*
# writing anything to the solver model. Constructing from the revised
# problem carries the new constraint into the solver model.

# %%
before = solver_c.optimize().objective_value
problem_c.add_constraint(OptimizationConstraint(
    "acetate_at_least_10pct_of_glucose", expression={"EX_ac_e": 1.0, GLC: 0.1}, lb=0.0))
try:
    solver_c.sync_from_abstract(problem_c)
    refused = False
except SolverError as error:
    refused = True
    print("refused:", str(error).split("synchronization: ")[-1])
after = solver_c.optimize().objective_value
print(f"existing solver model unchanged: {before:.6f} -> {after:.6f} /h")

solution = construct(problem_c).optimize()
ratio = solution.primals["EX_ac_e"] / -solution.primals[GLC]
print(f"new solver model: growth {solution.objective_value:.6f} /h, "
      f"acetate/glucose {ratio:.3f}")

# %%
values = list(growth.values())
assert all(abs(g - values[0]) < 1e-6 for g in values)
assert abs(values[0] - 0.873922) > 0.1  # the change took effect
assert abs(construct(problem_d).optimize().objective_value - 0.873922) < 1e-6
assert abs(construct(problem_b).optimize().objective_value - values[0]) < 1e-6
assert abs(c_again - values[0]) < 1e-6
assert refused and abs(after - before) < 1e-9
assert solution.status == "optimal" and solution.objective_value < values[0] - 1e-6
assert ratio >= 0.1 - 1e-6
print("Tutorial 4 checks passed.")
