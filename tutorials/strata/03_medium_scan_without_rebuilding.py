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
# # Tutorial 3: change the medium and re-solve without rebuilding
#
# A medium scan solves the same problem many times with different uptake
# bounds. Constructing the solver model again for every condition repeats
# work: the variables, the mass balances and the thermodynamic rows do not
# change. STRATA lets you keep the solver model and apply a
# **checked update** instead:
#
# 1. change the bounds in the stored optimization problem;
# 2. call `solver.sync_from_abstract(problem)`. It compares the revised
#    problem with the one the solver model was constructed from and, if the
#    only differences are ones it can apply (variable bounds, constraint
#    bounds, linear objective), writes them into the existing solver model.
#    Any other difference is refused before the solver is touched
#    (tutorial 4 shows a refusal).
#
# We scan glucose uptake on the TFA problem of tutorial 2.

# %%
import time
from pathlib import Path

from stoika.io import load_model_auto_detect
from stoika.model_setup.thermo_setup import ThermoSetupConfig, setup_thermo_model
from stoika.optim.problem_builder import ProblemBuilder
from stoika.solvers import GurobiInterface, SolverConfig

try:
    START = Path(__file__).resolve().parent
except NameError:  # in Jupyter, __file__ is undefined; the notebook folder is the cwd
    START = Path.cwd().resolve()
ROOT = next(p for p in [START, *START.parents] if (p / "models/e_coli").is_dir())
CONFIG = SolverConfig(output_verbosity_level=0,
                      solver_specific_params={"gurobi": {"Threads": 1}})

# %%
model = load_model_auto_detect(ROOT / "models/e_coli/e_coli_core/model.json")
tmodel = setup_thermo_model(model, ThermoSetupConfig(
    thermo_data_filepath=ROOT / "models/e_coli/e_coli_core/thermo.json",
    compartment_data_filepath=ROOT / "models/e_coli/e_coli_core/compartments.json",
)).thermo_model
tmodel.prepare_thermo_data(assume_input_dgf_units=tmodel.thermo_db_units)

# %% [markdown]
# ## 1. Formulate and construct once

# %%
problem = ProblemBuilder().build_tfba_problem(tmodel)
solver = GurobiInterface(model_name="glucose_scan")
start = time.perf_counter()
solver.build_problem_from_abstract(problem, config=CONFIG)
construct_seconds = time.perf_counter() - start

# The solver model itself: a gurobipy.Model (tutorial 5 uses it directly).
native = solver._solver_problem
size_before = (native.NumVars, native.NumConstrs)
print(f"constructed in {construct_seconds:.3f} s: {size_before[0]} variables, "
      f"{size_before[1]} constraints")

# %% [markdown]
# ## 2. Scan glucose uptake with checked updates
#
# The glucose exchange variable is named after its reaction, `EX_glc__D_e`.
# Uptake is negative flux, so the lower bound sets the maximum uptake.

# %%
growth = {}
update_seconds = []
for uptake in (10.0, 8.0, 6.0, 4.0, 2.0):
    problem.variables["EX_glc__D_e"].lb = -uptake
    start = time.perf_counter()
    solver.sync_from_abstract(problem)
    update_seconds.append(time.perf_counter() - start)
    solution = solver.optimize()
    assert solution.status == "optimal"
    growth[uptake] = solution.objective_value
    print(f"glucose uptake <= {uptake:4.1f}  growth {growth[uptake]:.6f} /h")

# %% [markdown]
# ## 3. What was reused
#
# The solver model is the same object as before the scan, with the same
# variables and constraints. Only the bound of one variable changed.

# %%
print("same solver model object:", solver._solver_problem is native)
print("size unchanged:", (native.NumVars, native.NumConstrs) == size_before)
print("glucose lower bound inside the solver:", native.getVarByName("EX_glc__D_e").LB)
print(f"mean update {sum(update_seconds) / len(update_seconds):.4f} s "
      f"vs one construction {construct_seconds:.4f} s")

# %% [markdown]
# On a model this small both steps take milliseconds. On larger models the
# benefit depends on how much each constructed solver model is reused: the
# more conditions one construction serves, the more construction is saved.
#
# Note what was *not* changed: the metabolic model still allows 10
# mmol/gDW/h of glucose. The scan edited the stored problem and the solver
# model, the two objects that are optimized.

# %%
print("metabolic model glucose bound:",
      tmodel.reactions.get_by_id("EX_glc__D_e").lower_bound)

# %% [markdown]
# ## 4. Check one point against a fresh build
#
# Edit the metabolic model instead, then formulate and construct from
# scratch. The answer must match the updated solver model.

# %%
tmodel.reactions.get_by_id("EX_glc__D_e").lower_bound = -4.0
fresh = GurobiInterface(model_name="fresh_build")
fresh.build_problem_from_abstract(ProblemBuilder().build_tfba_problem(tmodel), config=CONFIG)
fresh_growth = fresh.optimize().objective_value
print(f"fresh build at 4.0: {fresh_growth:.6f} /h; updated solver model: {growth[4.0]:.6f} /h")

# %%
uptakes = sorted(growth)
assert all(growth[a] < growth[b] for a, b in zip(uptakes, uptakes[1:]))
assert abs(growth[10.0] - 0.873922) < 1e-6
assert solver._solver_problem is native
assert (native.NumVars, native.NumConstrs) == size_before
assert native.getVarByName("EX_glc__D_e").LB == -2.0
assert abs(fresh_growth - growth[4.0]) < 1e-6
print("Tutorial 3 checks passed.")
