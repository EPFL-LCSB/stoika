# STRATA examples

Short, single-purpose scripts. Each one checks its own result with
assertions and finds its data relative to its own file, so it runs from any
folder. For a step-by-step introduction, start with the
[tutorials](../../tutorials/strata/README.md).

Install the package with its Gurobi extra, then run, for example:

```bash
python examples/strata/medium_bounds.py
```

It needs a Gurobi licence (free for academic users, or commercial): the
size-limited licence bundled with `gurobipy` 12.0.3 expired on 23 November 2026.

| Example | What it shows | Paper |
|---|---|---|
| [medium_bounds.py](medium_bounds.py) | Listing S1: limit glucose uptake to 5 and require acetate secretion of at least 2 mmol/gDW/h by editing two exchange-reaction bounds, then formulate FBA, construct the solver model and solve (growth 0.369765 /h). | Section 2.1; Listing S1 (Section S1.8) |
| [fba_layers.py](fba_layers.py) | The metabolic model, stored optimization problem and solver model of a three-reaction network declared in code; the stored problem is saved and restored with the same digest before the solver model is constructed. `--build-only` stops before the solver and needs no licence. | Section 2.1 |
