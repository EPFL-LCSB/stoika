# STRATA

STRATA is the stoika component that keeps three representations of a
flux-analysis study separate: the **metabolic model** (reactions, metabolites,
bounds, medium, objective, compartments), the **stored optimization problem**
(variables, constraints and objective of an FBA linear program or a TFA
mixed-integer program) and the **solver model** built from it. Each can be
inspected, serialized and edited on its own.

Paper: Joly D, Hatzimanikatis V. *STRATA* (manuscript in preparation).

## Install

From a clone of this repository (Python 3.11):

```bash
python -m pip install ".[gurobi]"
```

Gurobi is the supported solver; the `gurobipy` wheel from PyPI carries a
size-limited licence that solves the examples and tutorials, while
genome-scale models need a full (for example academic) licence. Optional
extras: `sbml` (read SBML through COBRApy), `plot`, `mat` (MATLAB v7.3 files),
`cplex`, `equilibrator` (eQuilibrator: build thermodynamic databases and
correlated uncertainties), `scripts` (plotting and the benchmark comparators
used by `scripts/strata/`), `test`, and `all`.

**With or without eQuilibrator.** The `equilibrator` and `test` extras install
equilibrator-api 0.6, equilibrator-cache and component-contribution. Without
component-contribution the engine computes no correlated ΔG′° uncertainty and
logs `Correlated ΔG′° uncertainty unavailable (ModuleNotFoundError); using the
scalar quadrature path`. One result changes: when a thermodynamic database
matches none of a model's metabolites, the 18 frame-only translocation
reactions of the E. coli core model still receive a ΔG′° with
component-contribution installed, and none do without it. The published
tutorial notebooks were executed with the `test` install below.

## Tests

```bash
python -m pip install ".[gurobi,sbml,plot,mat,test]"
python -m pytest tests
```

Run them from the repository root. Tests and scripts find the root with
`git rev-parse --show-toplevel` in a git checkout and otherwise by walking up
to the folder that holds `pyproject.toml`, so an unpacked release archive
works as well.

## First example and tutorials

```bash
python examples/strata/medium_bounds.py
```

This is Listing 1 of the paper: it reads `models/e_coli/e_coli_core/model.json`,
sets the glucose uptake and acetate secretion bounds, builds the FBA problem
and solves it (growth 0.369765 h^-1, acetate secretion 2).
`examples/strata/fba_layers.py` walks through the three layers on a model
built in code; `--build-only` needs no solver licence.

`tutorials/strata/` holds five numbered tutorials on the E. coli core model,
each as a jupytext source (`.py`, runnable as a script) and as an executed
notebook (`.ipynb`); see `tutorials/strata/README.md`.

## Layout

| path | content |
|---|---|
| `src/stoika/` | the engine: `core` (metabolic model), `optim` (stored problem), `solvers` (solver models), `thermo`, `io`, `analysis` |
| `models/<organism>/<model>/` | one folder per model: `model.json`, thermodynamic data, `compartments.json`, lexicon, `PROVENANCE.json` (sources, licences and SHA-256: `models/README.md`) |
| `data/media/` | media per organism and the diet download manifest (`data/media/README.md`) |
| `data/archive/` | download target of the Zenodo data archive (`data/archive/README.md`); not tracked |
| `examples/strata/` | the paper's code examples |
| `tutorials/strata/` | numbered tutorials (scripts and executed notebooks) |
| `scripts/strata/figures/` | one script per figure and table of the paper; drawing code in `_lib/` |
| `scripts/strata/benchmark/` | construction and solve benchmark, editing routes |
| `scripts/strata/cohort/` | AGORA2 cohort harness, conditions, physiology and respiratory examples |
| `configs/strata/` | the registries, policies and protocols those scripts read |
| `tests/` | STRATA unit tests and engine tests (fixtures in `tests/data/`) |

## Reproduce every figure and table

The figure and table scripts redraw from recorded measurement records; they
never call a solver; they need `python -m pip install ".[gurobi,plot]"` and,
for Figs S13, S14 and S16, librsvg and Poppler (`pdftoppm`, `pdfimages`).
Byte-identical images also need the plotting releases that drew the published
ones: add `-c scripts/strata/figures/constraints.txt` to that install (other
releases draw the same content with small anti-aliasing differences). The
records are in the Zenodo data archive: download it
with `python scripts/strata/fetch_data_archive.py <record URL> --extract`
(into `data/archive/`, which the scripts read by default; `--data-root`
names another folder). `--reference
<published image>` compares a product with the published figure.
"Inputs" says where each input comes from: **shipped** (this repository),
**archive** (the data archive, `data/archive/README.md`) or **download**
(fetched from a pinned URL by the script named).

| item | command | inputs |
|---|---|---|
| Fig. 1 | `python scripts/strata/figures/fig1_workflow.py --data-root data/archive` | archive: `results/strata/figure_manifests/workflow/`, `results/strata/figure_manifests/complete/` |
| Fig. 2 | `python scripts/strata/figures/fig2_construction.py --data-root data/archive` | archive: `results/strata/figure_manifests/construction/`, `results/strata/figure_manifests/complete/` |
| Fig. 3 | `python scripts/strata/figures/fig3_cohort_design.py --data-root data/archive` | archive: `results/strata/cohort/` |
| Fig. 4 | `python scripts/strata/figures/fig4_query_budget.py --data-root data/archive` | archive: `results/strata/cohort/` |
| Fig. 5 | `python scripts/strata/figures/fig5_cohort.py --data-root data/archive` | archive: `results/strata/cohort/` |
| Fig. 6 | `python scripts/strata/figures/fig6_edit_routes.py --data-root data/archive` | archive: `results/strata/edit_routes/` |
| Fig. S1 | `python scripts/strata/figures/figS1_formulations.py --data-root data/archive` | archive: `results/strata/benchmark/solve_and_extraction/`, `results/strata/figure_manifests/supplementary/`, `results/strata/cohort/confirmation/`, `results/strata/cohort/scaling/`, `results/strata/benchmark/publication_panel/`, `results/strata/yeast/membrane_policy/`, `results/strata/yeast/pka_replay/` |
| Fig. S2 | `python scripts/strata/figures/figS2_screen.py --data-root data/archive` | archive: `results/strata/benchmark/solve_and_extraction/`, `results/strata/figure_manifests/supplementary/`, `results/strata/cohort/confirmation/`, `results/strata/cohort/scaling/`, `results/strata/benchmark/publication_panel/`, `results/strata/yeast/membrane_policy/`, `results/strata/yeast/pka_replay/` |
| Fig. S3 | `python scripts/strata/figures/figS3_first_answer.py --data-root data/archive` | archive: `results/strata/benchmark/solve_and_extraction/`, `results/strata/figure_manifests/supplementary/`, `results/strata/cohort/confirmation/`, `results/strata/cohort/scaling/`, `results/strata/benchmark/publication_panel/`, `results/strata/yeast/membrane_policy/`, `results/strata/yeast/pka_replay/` |
| Fig. S4 | `python scripts/strata/figures/figS4_next_answer.py --data-root data/archive` | archive: `results/strata/benchmark/solve_and_extraction/`, `results/strata/figure_manifests/supplementary/`, `results/strata/cohort/confirmation/`, `results/strata/cohort/scaling/`, `results/strata/benchmark/publication_panel/`, `results/strata/yeast/membrane_policy/`, `results/strata/yeast/pka_replay/` |
| Fig. S5 | `python scripts/strata/figures/figS5_variability.py --data-root data/archive` | archive: `results/strata/benchmark/solve_and_extraction/`, `results/strata/figure_manifests/supplementary/`, `results/strata/cohort/confirmation/`, `results/strata/cohort/scaling/`, `results/strata/benchmark/publication_panel/`, `results/strata/yeast/membrane_policy/`, `results/strata/yeast/pka_replay/` |
| Fig. S6 | `python scripts/strata/figures/figS6_parallel.py --data-root data/archive` | archive: `results/strata/benchmark/solve_and_extraction/`, `results/strata/figure_manifests/supplementary/`, `results/strata/cohort/confirmation/`, `results/strata/cohort/scaling/`, `results/strata/benchmark/publication_panel/`, `results/strata/yeast/membrane_policy/`, `results/strata/yeast/pka_replay/` |
| Fig. S7 | `python scripts/strata/figures/figS7_sequential.py --data-root data/archive` | archive: `results/strata/benchmark/solve_and_extraction/`, `results/strata/figure_manifests/supplementary/`, `results/strata/cohort/confirmation/`, `results/strata/cohort/scaling/`, `results/strata/benchmark/publication_panel/`, `results/strata/yeast/membrane_policy/`, `results/strata/yeast/pka_replay/` |
| Fig. S8 | `python scripts/strata/figures/figS8_yeast_interventions.py --data-root data/archive` | archive: `results/strata/benchmark/solve_and_extraction/`, `results/strata/figure_manifests/editorial/`, `results/strata/figure_manifests/print/`, `results/strata/figure_manifests/supplementary/`, `results/strata/cohort/confirmation/`, `results/strata/cohort/scaling/`, `results/strata/benchmark/publication_panel/`, `results/strata/yeast/membrane_policy/`, `results/strata/yeast/pka_replay/` |
| Fig. S9 | `python scripts/strata/figures/figS9_extensions.py --data-root data/archive` | archive: `results/strata/benchmark/solve_and_extraction/`, `results/strata/figure_manifests/supplementary/`, `results/strata/cohort/confirmation/`, `results/strata/cohort/scaling/`, `results/strata/benchmark/publication_panel/`, `results/strata/yeast/membrane_policy/`, `results/strata/yeast/pka_replay/` |
| Fig. S10 | `python scripts/strata/figures/figS10_yeast_audit.py --data-root data/archive` | archive: `results/strata/benchmark/solve_and_extraction/`, `results/strata/figure_manifests/editorial/`, `results/strata/figure_manifests/print/`, `results/strata/figure_manifests/supplementary/`, `results/strata/cohort/confirmation/`, `results/strata/cohort/scaling/`, `results/strata/benchmark/publication_panel/`, `results/strata/yeast/membrane_policy/`, `results/strata/yeast/pka_replay/` |
| Fig. S11 | `python scripts/strata/figures/figS11_direct_controls.py --data-root data/archive` | archive: `results/strata/benchmark/solve_and_extraction/`, `results/strata/benchmark/construction/`, `results/strata/figure_manifests/construction/` |
| Fig. S12 | `python scripts/strata/figures/figS12_architecture.py --data-root data/archive` | archive: `results/strata/benchmark/solve_and_extraction/`, `results/strata/figure_manifests/editorial/`, `results/strata/figure_manifests/print/`, `results/strata/figure_manifests/supplementary/`, `results/strata/figure_manifests/workload/`, `results/strata/cohort/confirmation/`, `results/strata/cohort/query_budget/`, `results/strata/cohort/scaling/`, `results/strata/benchmark/publication_panel/`, `results/strata/yeast/membrane_policy/`, `results/strata/yeast/pka_replay/` |
| Fig. S13 | `python scripts/strata/figures/figS13_guardrails.py --data-root data/archive` | shipped: `models/e_coli/e_coli_core/model.json`; archive: `results/strata/cohort/confirmation/`, `results/strata/figure_manifests/complete/`, `results/strata/cohort/`, `results/strata/guardrails/`, `results/strata/edit_routes/` |
| Fig. S14 | `python scripts/strata/figures/figS14_PPP_projection.py --data-root data/archive` | shipped: `models/e_coli/e_coli_core/model.json`; archive: `results/strata/cohort/confirmation/`, `results/strata/figure_manifests/complete/`, `results/strata/cohort/`, `results/strata/guardrails/`, `results/strata/edit_routes/` |
| Fig. S15 | `python scripts/strata/figures/figS15_historical_cohort.py --data-root data/archive` | archive: `results/strata/cohort/confirmation/`, `results/strata/cohort/`, `results/strata/guardrails/`, `results/strata/edit_routes/` |
| Fig. S16 | `python scripts/strata/figures/figS16_historical_query_budget.py --data-root data/archive` | shipped: `models/e_coli/e_coli_core/model.json`; archive: `results/strata/cohort/confirmation/`, `results/strata/figure_manifests/complete/`, `results/strata/cohort/`, `results/strata/guardrails/`, `results/strata/edit_routes/` |
| Fig. S17 | `python scripts/strata/figures/figS17_respiratory.py --data-root data/archive` | shipped: `models/e_coli/e_coli_core/model.json`; archive: `results/strata/cohort/` |
| Supplementary text: extraction ratio (1.72-2.06) | `python scripts/strata/figures/supp_extraction_ratio.py --data-root data/archive` | archive: `results/strata/benchmark/solve_and_extraction/` |
| Tables 2, S1-S3 | not scripted in this release: model and problem dimensions read from the shipped models and the benchmark registries, and the solver settings of each experiment | none |
| Tables 3, S10 | `python scripts/strata/figures/table3_construction.py --data-root data/archive` | archive: `results/strata/benchmark/construction/`, `results/strata/figure_manifests/construction/`, `results/strata/figure_manifests/complete/` |
| Tables 4, S4, S5, S11, S12 | `python scripts/strata/figures/table4_cohort.py --data-root data/archive` | archive: `results/strata/cohort/` |
| Tables S7-S9 | `python scripts/strata/figures/tableS7_S9_workflow.py --data-root data/archive` | archive: `results/strata/benchmark/solve_and_extraction/`, `results/strata/figure_manifests/supplementary/`, `results/strata/cohort/confirmation/`, `results/strata/cohort/scaling/`, `results/strata/benchmark/publication_panel/`, `results/strata/yeast/membrane_policy/`, `results/strata/yeast/pka_replay/` |
| Cohort re-run (records behind Figs 3-5, Table 4) | `python scripts/strata/cohort/run_cohort.py run-all` | shipped: `configs/strata/cohort/query_budget/pilot_policy.json`; archive: `configs/strata/cohort/pilot/cohort_registry.json`, `data/cohort/original/`, `data/cohort/scale/`, `results/strata/cohort/confirmation/`, `results/strata/cohort/query_budget/`, `results/strata/cohort/scaling/`; download: `data/media/diets/` |
| Benchmark re-run (records behind Figs 2, S1-S12, Tables 2, 3) | `see scripts/strata/benchmark/README.md` | shipped: `models/e_coli/iJO1366/`, `models/yeast/yeast8.3.4/`, `models/human/recon3d/`, `data/media/` |

Tables 1, 5 and S6 are descriptive and have no producer.
`scripts/strata/figures/README.md` names the drawing modules each script runs.
The measurements themselves are re-run with `scripts/strata/benchmark/` and
`scripts/strata/cohort/` (their READMEs give the commands); a re-run writes
new records under `results/strata/`, which the figure scripts read with
`--data-root .` (their default is `data/archive`).

## Cohort policy

The cohort runner of the paper (`scripts/strata/cohort/run_cohort.py`) starts
from `configs/strata/cohort/query_budget/pilot_policy.json`. The policies
frozen during the measurements recorded SHA-256 digests of every source file
of the authors' working repository, including files that are not part of
stoika, so they are not distributed. The policy shipped at that path is
regenerated from the frozen one: the experimental design (models, conditions,
budgets, schedules, tolerances) is unchanged, its source inventory
(`script_sha256`) lists only files that ship here, hashed as shipped, every
`source_files` entry says where the file comes from (`availability`:
`shipped`, `archive` or `download`), and `release_policy` records the digest
of the frozen policy it was derived from. The review gates
(`review_gate.json`) record the digest of the frozen policy that was
reviewed, so the reviewer scripts report a different digest for the
regenerated one.

The two frozen policies that the figure records pin (the confirmation policy,
read by Figs S1-S10 and Tables S7-S9, and the query-budget policy, read by
Fig. S12) ship redacted, as `pilot_policy.redacted.json` in
`configs/strata/cohort/confirmation/` and `configs/strata/cohort/query_budget/`.
A redaction is the frozen file without the inventory entries (`script_sha256`,
`source_files` and the other file lists) that name files of the working
repository that are neither shipped here, nor archive members, nor public
condition downloads; every other field is unchanged and keeps its recorded
value, paths included. Its `redaction` block gives the SHA-256 of the frozen
file (`original_sha256`, the digest the records pin), the SHA-256 of the
design (`design_sha256`: the canonical JSON, sorted keys and no whitespace, of
the policy without its inventory fields and without the block) and the number
of removed entries. The figure producers accept a policy whose SHA-256 is the
recorded one, or a redaction whose `original_sha256` is the recorded one and
whose `design_sha256` recomputes from the file
(`scripts/strata/figures/_lib/frozen_policy.py`); they print one line when a
redaction was verified.

## What re-running needs

* **The AGORA2 cohort** (Figs 3-5, Table 4, Figs S2, S15-S16) uses 100 AGORA2
  reconstructions (VMH AGORA2 version 2.01). They and the three cohort model
  lists (`configs/strata/cohort/{pilot,original,scale}/cohort_registry.json`, about 8 MB each)
  are in the data archive (`strata_cohort_models.tar.gz`); the cohort harness
  reads them, and the records the cohort policy names, under `data/archive/`,
  where `--extract` unpacks the whole archive. Their recorded paths stay
  repository-relative, as measured. The acquisition scripts in
  `scripts/strata/cohort/` can also download the models from the upstream
  archive recorded in the model lists, check each entry's hash and convert
  it.
* **Diet conditions**: `scripts/strata/cohort/acquire_conditions.py`
  downloads the two AGORA2 diet files and the other condition sources listed
  in `data/media/diets/manifest.json` into `data/media/diets/` and checks
  each SHA-256.
* **Frozen configurations** record SHA-256 digests of the inputs and of the
  sources as they were in the working repository. The package rename and the
  layout change the bytes of renamed sources and configurations, so a check
  against those recorded source digests reports a difference; recorded data
  digests are unchanged.
* **Benchmark comparators**: COBRApy, optlang and pyTFA (`pip install
  ".[scripts]"`).
