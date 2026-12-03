# STRATA construction and solve benchmark

Self-contained harness that measured the construction, solve-loop and extraction
times reported in the STRATA paper (Fig. 2, Figs. S1, S11, Tables S1-S3, S10
and S15, the extraction ratio), plus the editing-route checks of Fig. 4.

| File | Role |
|---|---|
| `arch_registry.py` | the frozen problem registry: three published models (`PUB_EC` iJO1366, `PUB_SC` yeast, `PUB_HS` Recon3D), LP and MILP classes |
| `arch_medium.py`, `arch_nothermo.py` | medium bounds and the thermodynamics-free variant used by the registry |
| `arch_routes.py` | the construction routes: STRATA (`S`), COBRApy/optlang (`O`), direct Gurobi (`G`), and the others named by letter |
| `arch_equality.py`, `arch_gate.py` | equality gate: every route must build the same problem before it is timed |
| `arch_bench.py` | one benchmark cell (`--case`, `--problem-class`, `--sections`, `--routes`, ...) |
| `arch_campaign.py` | the construction re-run: six cells, 11 timed builds each, garbage collection held out of the timed region, started only into a quiet machine (5-min load below 1.5 and no other process above 50 % of a core, sustained for 10 min); a cell whose run is disturbed (1-min load above 2.0 in more than 10 % of the samples) is re-run once |
| `arch_ledger.py`, `arch_provenance.py` | the run ledger and the source/environment snapshot written next to the results |
| `run_edit_routes.py` | the controlled editing-route checks (Fig. 4) |
| `strata_run_ladder.py` (drives `strata_measure_first_answer.py`) | first checked answer for the five formulation arms (COBRApy, STRATA signed, split, direction MILP, TFA MILP), one fresh process per run, arms counterbalanced by block (`publication_panel_v1/raw_ladder`: Fig. S3, Table S7) |
| `strata_run_first_answer.py` (drives `strata_measure_first_answer.py`) | the same first-answer measurement through each framework's own pipeline (`publication_panel_v1/raw_fig1`; these records are not in the data archive) |
| `strata_run_next_answer.py` (drives `strata_measure_next_answer.py`) | next checked LP answer after a bound or objective change, persistent and rebuild paths, one fresh process per cell (`publication_panel_v1/raw_fig2`: Fig. S4, Table S8, Section S2.5) |
| `strata_run_variability.py` (drives `strata_measure_variability.py`) | serial variability analysis, one analysis process, preprocessing off and on (`publication_panel_v1/raw_variability`: Fig. S5, Table S7) |
| `strata_run_parallel.py` (drives `strata_measure_variability.py`) | variability analysis at 1-16 worker processes on the three models (`publication_panel_v1/raw_parallel`: Fig. S6, Table S9) |
| `strata_run_dynamic.py` (drives `strata_measure_dynamic.py`) | sequential solving along a dynamic FBA/TFA trajectory (`publication_panel_v1/raw_dynamic`: Fig. S7) |

Gurobi is required (`gurobipy<13`). Run from the repository root.

## Commands that produced the paper's numbers

Problem registries, then the equality gate, once per problem (the gate must
pass before timing; it reads the registry that `arch_registry.py` writes to
`results/strata/benchmark/run/registry_<case>[_lp].json`):

```bash
for case in PUB_EC PUB_SC PUB_HS; do for cls in lp milp; do
  python scripts/strata/benchmark/arch_registry.py $case $cls
  python scripts/strata/benchmark/arch_gate.py $case $cls G,M,S,P
done; done
```

Solve loop and extraction (`results/strata/benchmark/solve_and_extraction`: Fig. S11 C-D, Tables S1-S3, Fig. S1, the extraction ratio):

```bash
export ARCH_OUT=results/strata/benchmark/solve_and_extraction
python scripts/strata/benchmark/arch_provenance.py --snapshot
for case in PUB_EC PUB_SC PUB_HS; do for cls in lp milp; do
  python scripts/strata/benchmark/arch_bench.py --case $case --problem-class $cls \
      --sections construction,solve_loop,extraction --routes G,M,S,P \
      --builds 5 --blocks 3 --endpoints 8 --extraction-reps 5 --run-id arch_bench_v2
done; done
```

Construction (`results/strata/benchmark/construction`: Fig. 2, Fig. S11 A-B, Tables S2, S10 and S15):

```bash
python scripts/strata/benchmark/arch_campaign.py      # defaults are the paper's settings
```

Editing routes (`results/strata/edit_routes/edit_routes`: Fig. 4):

```bash
python scripts/strata/benchmark/run_edit_routes.py
```

The figures and tables are then redrawn from these results with
`scripts/strata/figures/` (see its README).

## Publication-panel harnesses

The first-answer, next-answer, parallel and dynamic measurements were taken one
cell per fresh process, strictly one after another, with BLAS/OpenMP pinned to
one thread. Each driver writes one JSON record per cell under
`results/strata/benchmark/publication_panel/` and keeps a run log beside it:

```bash
python scripts/strata/benchmark/strata_run_ladder.py         # raw_ladder (Fig. S3, Table S7)
python scripts/strata/benchmark/strata_run_first_answer.py   # raw_fig1
python scripts/strata/benchmark/strata_run_next_answer.py    # raw_fig2
python scripts/strata/benchmark/strata_run_variability.py    # raw_variability (Fig. S5)
python scripts/strata/benchmark/strata_run_parallel.py       # raw_parallel (--cases, --reps)
python scripts/strata/benchmark/strata_run_dynamic.py        # raw_dynamic (--arms, --cases, --reps)
```

The parallel and dynamic drivers also run the pyTFA comparator. It needs
pyTFA 0.9.4, whose package metadata pip 24.1 and later refuse; install it last,
with pip 24.0: `python -m pip install "pip<24.1"`, then
`python -m pip install ".[pytfa-comparator]" -c constraints/strata-measured.txt`
(the other comparators come with `".[scripts]"`). The TFA problems of
`PUB_EC` read two databases that the repository does not ship; the harnesses
take them from the unpacked data archive: iJO1366's eQuilibrator database
(`data/archive/data/equilibrator_thermo/iJO1366.json`, first-answer ladder) and
ETFL's database in JSON form
(`data/archive/results/strata/compact_fba_and_native_tfa/DB_AlbertyUpdate.json`,
`strata_measure_tfa_strata.py`, the variability runs and `arch_registry.py`). These copies are the measurement code as committed
after the runs (the next-answer records of 2026-09-23 were measured from the working
state after `e3db1c10`);
apart from their module paths they equal `scripts/strata/strata_run_*.py` and
`strata_measure_{next_answer,dynamic}.py` of the source repository. The code
state behind each record set is given in
`docs/strata/REPRODUCE.md`. `strata_run_ladder.py`
and `strata_run_variability.py` equal `scripts/strata/strata_run_ladder.py` and
`strata_run_variability.py` of the source repository apart from their module and folder paths; the ladder,
first-answer and next-answer runners also gained a `--help` option (it starts nothing).
