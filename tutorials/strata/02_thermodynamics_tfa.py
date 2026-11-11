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
# # Tutorial 2: add thermodynamics (TFA) and read Gibbs energies
#
# Thermodynamics-based flux analysis (**TFA**) adds one rule to FBA: a
# reaction can carry flux in a direction only if its Gibbs free energy of
# reaction, ΔrG', is negative in that direction. ΔrG' depends on the
# standard energy ΔrG'° and on metabolite concentrations:
#
# ΔrG' = ΔrG'° + RT Σ n_i ln(c_i)
#
# where n_i is the stoichiometric coefficient of metabolite i and c_i its
# concentration (in M), restricted to an interval.
#
# STRATA takes two inputs for this, besides the model:
#
# * **thermodynamic data**: standard formation energies, here estimated with
#   eQuilibrator for E. coli core;
# * a **compartment file**: pH, ionic strength and membrane potential of each
#   compartment, from the literature.
#
# *Preparing* the data computes ΔrG'° for each reaction at those conditions.
# Then the TFA problem is formulated and constructed exactly like FBA in
# tutorial 1.

# %%
from collections import Counter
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

# %% [markdown]
# ## 1. Prepare the thermodynamic model
#
# `setup_thermo_model` attaches the data to a copy of the metabolic model
# and returns a *thermodynamic model*. `prepare_thermo_data` then computes
# the standard reaction energies at each compartment's conditions.

# %%
model = load_model_auto_detect(ROOT / "models/e_coli/e_coli_core/model.json")
setup = setup_thermo_model(model, ThermoSetupConfig(
    thermo_data_filepath=ROOT / "models/e_coli/e_coli_core/thermo.json",
    compartment_data_filepath=ROOT / "models/e_coli/e_coli_core/compartments.json",
))
tmodel = setup.thermo_model
tmodel.prepare_thermo_data(assume_input_dgf_units=tmodel.thermo_db_units)
print("compartment pH:", tmodel.compartment_ph)

# %% [markdown]
# ## 2. Formulate the TFA problem
#
# `build_tfba_problem` writes the FBA rows plus the thermodynamic ones. The
# new variables are named after the reaction or metabolite they belong to:
#
# | prefix | meaning |
# |---|---|
# | `F_`, `R_` | nonnegative forward and reverse flux of a reaction |
# | `FU_`, `BU_`, `NU_` | 0/1 variables: the reaction is used forward, backward, or not at all |
# | `DG_` | ΔrG' of a reaction (kJ/mol) |
# | `DGSTD_` | ΔrG'° of a reaction, free within its estimation uncertainty |
# | `LC_` | ln(concentration) of a metabolite |
# | `Z_CC_`, `G_CC_` | the shared, correlated uncertainty of the estimates |
#
# Only reactions with thermodynamic data get a `DG_` variable.

# %%
problem = ProblemBuilder().build_tfba_problem(tmodel)
prefixes = Counter(v.name.split("_")[0] for v in problem.variables if "_" in v.name)
print(f"{len(problem.variables)} variables, {len(problem.constraints)} constraints")
print("variables by prefix:", {k: prefixes[k] for k in ("F", "R", "FU", "BU", "NU",
                                                         "DG", "DGSTD", "LC")})

# %% [markdown]
# The constraint `GIBBS_<reaction>` is the equation above, written out for
# that reaction, with every term moved to the left-hand side. For
# phosphofructokinase (PFK), the `LC_` coefficients are ±RT (2.479 kJ/mol at
# 298.15 K): +RT for the substrates ATP and F6P, −RT for the products. The
# proton has no `LC_` term: its concentration is set by the compartment pH,
# which enters through the transformed standard Gibbs energy instead.

# %%
gibbs = problem.constraints["GIBBS_PFK"]
print({name: round(coef, 4) for name, coef in gibbs.expression.items()}, "=", gibbs.lb)

# %% [markdown]
# ## 3. Construct, solve and read the Gibbs energies
#
# The problem now has 0/1 variables, so Gurobi solves a mixed-integer linear
# program (MILP). The calls are the same as for FBA.

# %%
solver = GurobiInterface(model_name="e_coli_core_tfa")
solver.build_problem_from_abstract(problem, config=CONFIG)
solution = solver.optimize()
v = solution.primals
print("status:", solution.status, "| growth (1/h):", round(solution.objective_value, 6))
for rxn in ("PGI", "PFK", "FBA", "PGK", "PYK"):
    print(f"{rxn:4s} flux {v[rxn]:8.3f}   DG {v['DG_' + rxn]:8.2f} kJ/mol"
          f"   forward={v['FU_' + rxn]:.0f} backward={v['BU_' + rxn]:.0f}")

# %% [markdown]
# Here thermodynamics leaves the maximum growth rate unchanged (FBA also
# gives 0.873922 /h), but it restricts which flux distributions reach it.
# Every active reaction with a Gibbs energy must run "downhill": positive
# flux with negative ΔrG', negative flux with positive ΔrG'.

# %%
TOL = 1e-6
dg = {name[3:]: value for name, value in v.items() if name.startswith("DG_")}
uphill = [r for r, g in dg.items() if (v[r] > TOL and g > TOL) or (v[r] < -TOL and g < -TOL)]
print(f"{len(dg)} reactions with a Gibbs energy; running uphill: {uphill}")

# %% [markdown]
# ## 4. Directionality without solving
#
# The bounds of each `DG_` variable already span every allowed concentration
# and the uncertainty of ΔrG'°. If the upper bound is negative, the reaction
# can only run forward, whatever the rest of the network does.

# %%
forward_only = sorted(x.name[3:] for x in problem.variables
                      if x.name.startswith("DG_") and x.ub < -TOL)
print("thermodynamically forward-only:", forward_only)
print("their fluxes:", {r: round(v[r], 3) for r in forward_only})

# %% [markdown]
# ## 5. Two ways to write the on/off rule
#
# The link between a 0/1 variable and the sign of ΔrG' can use big-M
# constraints (a large constant switches a row off; the default) or Gurobi's
# indicator constraints. Same model, same optimum, different sizes.

# %%
objectives = {}
for formulation in ("bigm", "indicator"):
    p = ProblemBuilder(formulation=formulation).build_tfba_problem(tmodel)
    s = GurobiInterface(model_name=formulation)
    s.build_problem_from_abstract(p, config=CONFIG)
    objectives[formulation] = s.optimize().objective_value
    print(f"{formulation:9s} variables {len(p.variables)}  linear rows "
          f"{len(p.constraints)}  indicator rows {len(p.indicator_constraints)}"
          f"  growth {objectives[formulation]:.6f}")

# %% [markdown]
# ## Summary
#
# TFA is FBA plus named thermodynamic variables and constraints. The next
# tutorial changes the medium of this TFA problem without constructing it
# again.

# %%
assert solution.status == "optimal"
assert abs(solution.objective_value - 0.873922) < 1e-6
assert len(problem.variables) < 2000 and len(problem.constraints) < 2000
assert len(dg) == prefixes["DG"] == 74
assert uphill == []
assert forward_only and all(v[r] > -TOL for r in forward_only)
assert abs(objectives["bigm"] - objectives["indicator"]) < 1e-6
print("Tutorial 2 checks passed.")
