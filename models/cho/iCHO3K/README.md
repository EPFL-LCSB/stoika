# iCHO3K (published)

The genome-scale model of Chinese hamster ovary (CHO) cell metabolism of
Di Giusto et al., *Cell Systems* 17(6):101574 (2026),
<https://doi.org/10.1016/j.cels.2026.101574>: the published generic unblocked
model (`iCHO3K_cho_generic_unblocked.xml`, 8368 reactions, 4695 metabolites,
2929 genes, nine compartments, objective `biomass_cho`), as distributed at
<https://github.com/LewisLabUCSD/iCHO3K> (CC BY 4.0), with BiGG and MetaNetX 4.5
identifiers added to its species. `PROVENANCE.json` records the upstream file,
every change, the commands and the SHA-256 digests. Curated variants of
iCHO3K are not included.

| file | what |
|---|---|
| `model.xml` | the published SBML with the added identifiers (written with libsbml; nothing else changed) |
| `thermo.json` | eQuilibrator-derived formation energies (resolver v4 + MetaNetX 4.5 overlay), keyed by metabolite id; 2875 of 4695 metabolites have an estimate |
| `compartments.json` | pH, ionic strength, membrane potential and concentration bounds for the nine compartments, including `im` (pH 6.9, -30 mV) |
| `PROVENANCE.json` | sources, versions, commands, digests |

## Load it

```bash
python -m pip install ".[gurobi,sbml,equilibrator]"
```

The `equilibrator` extra matters here. `thermo.json` stores, for each
metabolite, its Component-Contribution vector, so the uncertainties of the
reaction energies can be treated as correlated: errors that cancel across a
reaction (the same compound on both sides of a transport, for example) then
cancel exactly. stoika uses these vectors only when `component-contribution`
is installed and its parameter file (`cc_params.npz`, which it fetches once
into the eQuilibrator cache) matches the one the database was built with.
Otherwise it falls back to independent uncertainties per metabolite and says
so at INFO level only (without the extra: "Correlated ΔG′° uncertainty
unavailable (ModuleNotFoundError); using the scalar quadrature path."). Then
3,075 reactions get a Gibbs-energy constraint instead of
5,298, and growth on the test medium rises from 168.998 to
195.413. The INFO line "Shared ΔG′° uncertainty basis: 5298
reactions" confirms the correlated path.

```python
from pathlib import Path
from stoika.io import load_model_auto_detect
from stoika.model_setup.thermo_setup import ThermoSetupConfig, setup_thermo_model
from stoika.optim.problem_builder import ProblemBuilder

root = Path("models/cho/iCHO3K")
model = load_model_auto_detect(root / "model.xml")
# set the exchange bounds of your medium on `model` here
tmodel = setup_thermo_model(model, ThermoSetupConfig(
    thermo_data_filepath=root / "thermo.json",
    compartment_data_filepath=root / "compartments.json",
    lexicon_filepath=None,            # the database is keyed by metabolite id
)).thermo_model
tmodel._preserve_thermo_during_build = True   # keep the data setup just prepared
problem = ProblemBuilder().build_tfba_problem(tmodel, formulation="indicator")
```

In a configuration, the same three keys: `thermo_data_filepath`,
`compartment_data_filepath` and an empty `lexicon_filepath`.

## Growth on the all-open test medium

No physiological medium ships with this model. The SBML opens only H+, H2O,
HCO3-, O2, Pi and SO4 (and ethanol at 1), so growth on its own bounds is zero.
The test medium opens every one of the 768 boundary reactions at
[-100, 1000]; it tests the network, not a physiological condition. Maximising
`biomass_cho`:

* FBA: 205.440053
* TFA: 168.998 (82.3 % of FBA), decided by the fixed-binary check described
  below (measured first with the engine of the authors' working repository)

On the stoika engine, from this folder's three files in a fresh install with the `equilibrator` extra (68,694 columns, 25,104 binaries, 32,397 rows, 35,700 indicator constraints; 5,298 reactions with a Gibbs-energy constraint), 1800 s per solve, 4 threads:

* settings B: status optimal after 1534 s, incumbent 168.998, bound 168.998; its fixed-binary linear program at A: optimal, 168.998
* settings A: status time_limit after 1800 s, incumbent 143.340, bound 168.998; its fixed-binary linear program at A: optimal, 143.340

The growth value is 168.998: B's point, confirmed by the linear program at settings A and equal to both bounds. Settings A alone would have reported 143.340, a feasible point 15 % below the optimum.

Without the `equilibrator` extra (31,254 indicator constraints): settings B 195.413, settings A 195.413, both confirmed by the fixed-binary linear program (195.413).

## Test your own medium

Each user must test their own medium. TFA on this model is a hard
mixed-integer program, and solver settings change the answer: with presolve
off and 1e-9 tolerances, Gurobi has returned near-zero incumbents and wrong
"infeasible" verdicts on it, and presolve can return a wrong optimum. Solve
with both settings (A: Presolve 0, feasibility, integrality and optimality
tolerances 1e-9; B: Presolve 2), then decide the growth value with the
fixed-binary check: fix the binaries of the solution, keep only the indicator
constraints they activate, and solve that linear program with settings A.
Report a value only when that linear program confirms it.
