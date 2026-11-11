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
# # Tutorial 5: use the solver model directly
#
# STRATA does not hide the solver. After construction, the solver model is
# an ordinary `gurobipy.Model`, held by the interface as
# `solver._solver_problem`, and its variables and constraints carry the same
# biological names as the stored problem. You can use any Gurobi feature
# on it. This tutorial:
#
# 1. checks that the requested numerical settings really reached Gurobi;
# 2. uses a Gurobi feature STRATA does not wrap, the irreducible
#    inconsistent subsystem (IIS), to explain an infeasible condition;
# 3. saves the solver model in a standard file format.
#
# Edits made this way stay in the solver model only (tutorial 4, route D).

# %%
import tempfile
from pathlib import Path

import gurobipy as gp

from stoika.io import load_model_auto_detect
from stoika.model_setup.thermo_setup import ThermoSetupConfig, setup_thermo_model
from stoika.optim.problem_builder import ProblemBuilder
from stoika.solvers import GurobiInterface, SolverConfig
from stoika.solvers.attestation import ProfileAttestationError, attest_solver_profile

try:
    START = Path(__file__).resolve().parent
except NameError:  # in Jupyter, __file__ is undefined; the notebook folder is the cwd
    START = Path.cwd().resolve()
ROOT = next(p for p in [START, *START.parents] if (p / "models/e_coli").is_dir())
BIOMASS = "BIOMASS_Ecoli_core_w_GAM"

# %%
model = load_model_auto_detect(ROOT / "models/e_coli/e_coli_core/model.json")
tmodel = setup_thermo_model(model, ThermoSetupConfig(
    thermo_data_filepath=ROOT / "models/e_coli/e_coli_core/thermo.json",
    compartment_data_filepath=ROOT / "models/e_coli/e_coli_core/compartments.json",
)).thermo_model
tmodel.prepare_thermo_data(assume_input_dgf_units=tmodel.thermo_db_units)
problem = ProblemBuilder().build_tfba_problem(tmodel)

# %% [markdown]
# ## 1. Request settings, then read them back
#
# `SolverConfig` states the numerical settings you want: here one thread
# and a feasibility tolerance of 1e-9. They are applied during
# construction. `attest_solver_profile` reads the values back from the live
# solver model and raises an error if a required one differs. If you call
# it before you optimize and report what it returns, a run cannot silently
# use settings other than the ones you report.

# %%
config = SolverConfig(output_verbosity_level=0, lp_feasibility_tolerance=1e-9,
                      solver_specific_params={"gurobi": {"Threads": 1}})
solver = GurobiInterface(model_name="e_coli_core_tfa")
solver.build_problem_from_abstract(problem, config=config)
requested = {"Threads": 1, "FeasibilityTol": 1e-9}
attestation = attest_solver_profile(solver, requested, required=tuple(requested))
print("settings applied:", attestation["profile_application_assertion_passed"],
      {name: solver.get_parameter(name) for name in requested})

# %% [markdown]
# Change a setting behind STRATA's back, through gurobipy, and the check
# stops you before you optimize:

# %%
native = solver._solver_problem
print(type(native))
native.setParam("Threads", 2)
try:
    attest_solver_profile(solver, requested, required=tuple(requested))
    caught = False
except ProfileAttestationError as error:
    caught = True
    print("stopped:", error)
native.setParam("Threads", 1)

# %% [markdown]
# ## 2. Read the solver model with gurobipy
#
# Gurobi's own attributes describe what was constructed. The variable for a
# reaction's Gibbs energy is found by the same name as in the stored problem.

# %%
print(f"{native.NumVars} variables ({native.NumBinVars} binary), "
      f"{native.NumConstrs} constraints, MILP: {bool(native.IsMIP)}")
native.optimize()
print("growth:", round(native.ObjVal, 6), "| DG_PFK:",
      round(native.getVarByName("DG_PFK").X, 2), "kJ/mol")

# %% [markdown]
# ## 3. Ask Gurobi why a condition is infeasible
#
# Require a growth rate of 1 /h, above the maximum of 0.874 /h, by raising
# the lower bound of the biomass variable in the solver model. Gurobi's
# `computeIIS` returns an irreducible inconsistent subsystem: constraints and
# bounds that cannot all hold, and that become feasible if any one of them
# is dropped. Because every name is biological, the answer reads as biology:
# the growth demand, the glucose uptake limit, often the maintenance ATP
# demand (`ATPM`), and the mass balances and irreversible reactions that
# connect them. Gurobi may return a different, equally valid subsystem from
# one run to the next.

# %%
native.getVarByName(BIOMASS).LB = 1.0
native.optimize()
print("status is INFEASIBLE:", native.Status == gp.GRB.INFEASIBLE)
native.computeIIS()
iis_rows = [c.ConstrName for c in native.getConstrs() if c.IISConstr]
iis_bounds = [x.VarName for x in native.getVars() if x.IISLB or x.IISUB]
print(f"{len(iis_rows)} constraints, e.g. {sorted(iis_rows)[-6:]}")
print("bounds involved include:",
      [b for b in iis_bounds if b in (BIOMASS, "ATPM", "EX_glc__D_e", "R_EX_glc__D_e")])
native.getVarByName(BIOMASS).LB = 0.0  # undo the native edit

# %% [markdown]
# `R_EX_glc__D_e` is not a second glucose exchange. TFA splits each
# reaction's flux into a forward (`F_`) and a reverse (`R_`) variable;
# glucose uptake is the reverse direction of `EX_glc__D_e`, so its bound can
# appear in the IIS on either name.

# %% [markdown]
# The stored problem never saw that edit: its biomass bound is still the
# one formulated from the metabolic model.

# %%
print("stored biomass lower bound:", problem.variables[BIOMASS].lb)

# %% [markdown]
# ## 4. Save the solver model in a standard format
#
# Any format Gurobi writes (`.lp`, `.mps`, ...) can be read by other
# solvers and tools.

# %%
with tempfile.TemporaryDirectory() as folder:
    path = Path(folder) / "e_coli_core_tfa.lp"
    native.write(str(path))
    lp_text = path.read_text()
print(f"wrote {len(lp_text.splitlines())} lines; the Gibbs row of PFK is there:",
      "GIBBS_PFK" in lp_text)

# %%
assert attestation["profile_application_assertion_passed"] and caught
assert solver.get_parameter("Threads") == 1
assert bool(native.IsMIP) and native.NumVars == len(problem.variables)
assert BIOMASS in iis_bounds and {"EX_glc__D_e", "R_EX_glc__D_e"} & set(iis_bounds)
assert iis_rows and all("_" in name for name in iis_rows)
assert problem.variables[BIOMASS].lb == 0.0
assert "GIBBS_PFK" in lp_text
native.optimize()
assert abs(native.ObjVal - 0.873922) < 1e-6
print("Tutorial 5 checks passed.")
