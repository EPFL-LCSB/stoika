# STRATA tutorials

Five short tutorials for users who know genome-scale models and COBRApy but
not STRATA. They all use the small E. coli core model, so every problem stays
below 2000 variables and 2000 constraints. They call Gurobi and need a
Gurobi licence (free for academic users, or commercial): the size-limited
licence bundled with `gurobipy` 12.0.3 expired on 23 November 2026.

STRATA keeps three objects apart: the **metabolic model** (reactions,
metabolites, bounds, objective), the **stored optimization problem**
(named variables, constraints and objective, written before any solver is
involved) and the **solver model** (the solver's own copy of that problem).
Tutorial 1 introduces them; the others build on it.

| Tutorial | What you learn |
|---|---|
| [01_load_and_solve_fba.py](01_load_and_solve_fba.py) | Read a model, formulate FBA, inspect constraints by biological name, construct the solver model, solve and check the answer against the stored problem. |
| [02_thermodynamics_tfa.py](02_thermodynamics_tfa.py) | Prepare thermodynamic data, formulate TFA, read Gibbs energies and reaction directions, compare big-M and indicator constraints. |
| [03_medium_scan_without_rebuilding.py](03_medium_scan_without_rebuilding.py) | Scan glucose uptake on one solver model with checked updates, and see what was reused. |
| [04_routes_for_a_change.py](04_routes_for_a_change.py) | Apply the same change through the metabolic model, the stored problem, a checked update or the solver model; compare time and which later builds keep it; add a flux relation that the checked update refuses. |
| [05_solver_native_model.py](05_solver_native_model.py) | Use the `gurobipy` model directly: check that the requested settings were applied, explain an infeasible condition with Gurobi's IIS, write an LP file. |

## Running them

Each tutorial is a plain Python script that ends with assertions on its
results. Install the package (`pip install ".[gurobi]"` is enough), then run
them from the repository root. The published notebooks were executed after
`pip install ".[gurobi,sbml,plot,mat,test]"` (the install that runs the tests;
it includes the eQuilibrator packages), with jupytext, nbconvert and ipykernel
added to execute them:

```bash
python tutorials/strata/01_load_and_solve_fba.py
```

They are also notebooks in jupytext's "percent" format (`# %%` marks a code
cell, `# %% [markdown]` a text cell). Open one as a notebook with:

```bash
pip install jupytext jupyterlab
jupytext --to ipynb tutorials/strata/01_load_and_solve_fba.py
jupyter lab tutorials/strata/01_load_and_solve_fba.ipynb
```

With jupytext installed, JupyterLab can also open the `.py` file directly as
a notebook (right-click, *Open With*, *Notebook*).

## Data

The tutorials read `models/e_coli/e_coli_core/model.json`, the eQuilibrator
estimates in `models/e_coli/e_coli_core/thermo.json` and the compartment
conditions in `models/e_coli/e_coli_core/compartments.json`, located relative to the
tutorial file (or to the notebook's folder). The model is the E. coli core
model of BiGG Models (Orth et al. 2010); the thermodynamic file was generated
from it with eQuilibrator (Beber et al. 2022) by
`stoika-build-thermodb-from-equilibrator`; the compartment file is the authors'
curation from the literature. Sources, versions, licences and SHA-256
digests are listed in `models/README.md`.
