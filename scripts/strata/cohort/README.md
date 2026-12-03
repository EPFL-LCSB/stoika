# STRATA 100-model cohort harness

Measures the cohort results of the STRATA paper (Figs. 3, S15, S16, S18, S19, Table 1,
Tables S4, S5, S11, S12): AGORA2 gut-microbe models are read, put on their
published diets, and asked the same questions through four strategies (STRATA or
COBRApy, each with a per-model cache or one union model), in fresh worker
processes, with three technical blocks. It also holds the two single-model
examples of the supplement (PPP projection, Fig. S14; respiratory capacity,
Fig. S17).

| Step | File |
|---|---|
| Acquire the models (three cohort lists: `configs/strata/cohort/pilot`, `cohort/original`, `cohort/scale`) | `acquire_models_pilot.py`, `acquire_models_original.py`, `acquire_models_scale.py` |
| Acquire the diets (downloads the COBRA Toolbox AGORA2 diet files; nothing is bundled) | `acquire_conditions.py` |
| Apply a diet (implements the useDiet diet rule of the COBRA Toolbox) | `conditions.py` (loaded by the runners) |
| Run the cohort | `run_cohort.py` (drives `query_budget.py`, `scaling.py`, `amortization.py`, `original.py`, `native_artifacts.py`, `process_memory.py`, `audit_structure.py`, `union_model.py`) |
| Analyze | `analyze_cohort.py` (uses `query_budget_analysis.py`, `scaling_analysis.py`, `amortization_analysis.py`) |
| Independent review, without a solver | `review_cohort.py` (uses `query_budget_review.py`, `query_budget_check.py`) |
| PPP projection example | `run_physiology.py` |
| Respiratory-capacity example | `run_respiratory.py`, then `review_respiratory.py` |

The protocol of the paper's run is `COHORT_PROTOCOL.txt`; the run policy is
`configs/strata/cohort/query_budget/pilot_policy.json`.
Gurobi is required (`gurobipy<13`). Run from the repository root.

The three cohort model lists (`configs/strata/cohort/{pilot,original,scale}/cohort_registry.json`),
the models they name (`data/cohort/{pilot,original,scale}/`) and the records the cohort policy
names are in the data archive (`strata_cohort_models.tar.gz`,
`strata_cohort_records.tar.gz`). Unpack it into `data/archive/` with
`python scripts/strata/fetch_data_archive.py <record URL> --extract`. The lists and
policies record the paths they were measured under; the scripts here translate
them to this layout, read them under `data/archive/`, and the acquisition scripts write there.

## Commands that produced the paper's numbers

```bash
python scripts/strata/cohort/acquire_models_pilot.py
python scripts/strata/cohort/acquire_models_original.py
python scripts/strata/cohort/acquire_models_scale.py plan
python scripts/strata/cohort/acquire_models_scale.py acquire
python scripts/strata/cohort/acquire_conditions.py

python scripts/strata/cohort/run_cohort.py prepare --phase confirm
python scripts/strata/cohort/run_cohort.py verify --phase confirm
python scripts/strata/cohort/run_cohort.py run-all --phase confirm
python scripts/strata/cohort/analyze_cohort.py --phase confirm
python scripts/strata/cohort/review_cohort.py

python scripts/strata/cohort/run_physiology.py --prepare
python scripts/strata/cohort/run_physiology.py --run
python scripts/strata/cohort/run_respiratory.py --prepare
python scripts/strata/cohort/run_respiratory.py --run
python scripts/strata/cohort/review_respiratory.py
```

`--phase smoke` runs the same chain on a small subset first. The figures and
tables are then redrawn from the results with `scripts/strata/figures/`.
