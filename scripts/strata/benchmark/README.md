# STRATA construction and solve benchmark

Self-contained harness that measured the construction, solve-loop and extraction
times reported in the STRATA paper (Fig. 2, Table 2, Table 3, Figs. S1, S11,
Tables S1-S3 and S10), plus the editing-route checks of Fig. 6.

| File | Role |
|---|---|
| `arch_registry.py` | the frozen problem registry: three published models (`PUB_EC` iJO1366, `PUB_SC` yeast, `PUB_HS` Recon3D), LP and MILP classes |
| `arch_medium.py`, `arch_nothermo.py` | medium bounds and the thermodynamics-free variant used by the registry |
| `arch_routes.py` | the construction routes: STRATA (`S`), COBRApy/optlang (`O`), direct Gurobi (`G`), and the others named by letter |
| `arch_equality.py`, `arch_gate.py` | equality gate: every route must build the same problem before it is timed |
| `arch_bench.py` | one benchmark cell (`--case`, `--problem-class`, `--sections`, `--routes`, ...) |
| `arch_campaign.py` | the construction re-run: six cells, 11 timed builds each, garbage collection held out of the timed region, started only into a quiet machine (5-min load below 1.5 and no other process above 50 % of a core, sustained for 10 min); a cell whose run is disturbed (1-min load above 2.0 in more than 10 % of the samples) is re-run once |
| `arch_ledger.py`, `arch_provenance.py` | the run ledger and the source/environment snapshot written next to the results |
| `run_edit_routes.py` | the controlled editing-route checks (Fig. 6) |

Gurobi is required (`gurobipy<13`). Run from the repository root.

## Commands that produced the paper's numbers

Equality gate, once per problem (must pass before timing):

```bash
for case in PUB_EC PUB_SC PUB_HS; do for cls in lp milp; do
  python scripts/strata/benchmark/arch_gate.py $case $cls G,M,S,P
done; done
```

Solve loop and extraction (`results/strata/benchmark/solve_and_extraction`: Table 2, Tables S1-S3, Fig. S1):

```bash
export ARCH_OUT=results/strata/benchmark/solve_and_extraction
python scripts/strata/benchmark/arch_provenance.py --snapshot
for case in PUB_EC PUB_SC PUB_HS; do for cls in lp milp; do
  python scripts/strata/benchmark/arch_bench.py --case $case --problem-class $cls \
      --sections construction,solve_loop,extraction --routes G,M,S,P \
      --builds 5 --blocks 3 --endpoints 8 --extraction-reps 5 --run-id arch_bench_v2
done; done
```

Construction (`results/strata/benchmark/construction`: Fig. 2, Table 3, Fig. S11, Table S10):

```bash
python scripts/strata/benchmark/arch_campaign.py      # defaults are the paper's settings
```

Editing routes (`results/strata/edit_routes/edit_routes`: Fig. 6):

```bash
python scripts/strata/benchmark/run_edit_routes.py
```

The figures and tables are then redrawn from these results with
`scripts/strata/figures/` (see its README).
