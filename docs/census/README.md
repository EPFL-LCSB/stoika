# CENSUS

CENSUS asks which reactions can take part in the smallest subnetworks that
perform a metabolic task: the minimum size k* (the number of active counted
reactions) and the combined reaction set A(C), the union of the reactions
that carry flux in at least one feasible subnetwork of size at most C.
Instead of enumerating the alternative subnetworks, it searches directly for
feasible subnetworks that use reactions not seen yet. Every allowed reaction
is **confirmed** (it occurs in a checked feasible solution, a witness),
**excluded** (ruled out by the stated verification procedure; a certified
exclusion needs Z3 and cvc5 to report infeasibility on the same saved query
and Ethos to accept the cvc5 proof) or **unresolved**; the answer is complete
when no allowed reaction is unresolved. A floating-point solver status alone
never excludes a reaction. The union says which reactions are available, not
their combinations or frequencies. The exact checks are described in
`docs/census/TOOLCHAIN.md`.

Paper: Joly D, Hatzimanikatis V. *CENSUS* (manuscript in preparation; its
supplement is the S1 Appendix, whose section numbers this page cites).
Software and reproducibility materials: release `v0.3.0`, Zenodo DOI
[10.5281/zenodo.24893663](https://doi.org/10.5281/zenodo.24893663) (https://zenodo.org/records/24893663).

## Install

CENSUS uses the stoika engine; install it as for STRATA (Python 3.11). Which
workflows need Gurobi, and which run without commercial software, is listed in
`docs/census/TOOLCHAIN.md`:

```bash
python -m pip install ".[gurobi]"
python examples/census/direct_union_e_coli_core.py
```

The tutorials (`tutorials/census/`) explain support families and k* (1),
coverage semantics (2) and exact certificate checks (3, no solver needed).
Tests (with the `test` extra): `python -m pip install ".[gurobi,test]"`, then
`python -m pytest tests/census` (each test session charges its solver calls to
a private ledger in a temporary folder; set `CENSUS_TEST_LEDGER` to choose the
file).

## Reproduce every figure and table

The figure and table scripts redraw from recorded results and never solve;
they need `python -m pip install ".[gurobi,plot]"` (add
`-c scripts/strata/figures/constraints.txt` for byte-identical images, see
below). The records they read are in the CENSUS data archive
(`docs/census/DATA.md`), the Zenodo record of release `v0.3.0`, DOI
[10.5281/zenodo.24893663](https://doi.org/10.5281/zenodo.24893663):

```bash
python scripts/strata/fetch_data_archive.py --chapter census --extract
```

The figure and table scripts, the Section 5.9 reanalysis and the Table N
proof re-checks need only three of the five archive files (DATA.md).
`docs/census/REPRODUCE.md` maps every figure, table and quantitative
statement of the paper and its S1 Appendix to its exact inputs, the command
or documented assembly, the verification level and whether it can be redrawn
from the records, needs a proof re-check or needs a new optimisation run.

| item | command | inputs |
|---|---|---|
| Fig 1 | `python scripts/census/figures/fig1_counted_object.py --data-root data/archive` | archive: `results/census/first_figures/` |
| Fig 2 | `python scripts/census/figures/fig2_maintenance_alternatives.py --data-root data/archive` | archive: `results/census/ceiling_series/`, `results/census/membership_baseline/`, `results/census/support_count/` |
| Fig 3 | `python scripts/census/figures/fig3_cofactor_exact.py --data-root data/archive` | archive: `results/census/exact_summary/`, `results/census/glcd_minimum/`, `results/census/support_count/` |
| Fig 4 | `python scripts/census/figures/fig4_thermo_sensitivity.py --data-root data/archive` | archive: `results/census/exact_biology_reduced/`, `results/census/exact_summary/`, `results/census/genome_closure/`, `results/census/glcd_minimum/`, `results/census/soundness_followup/`, `results/census/validation_campaign/`, `results/census/validation_summary/` |
| Fig 5 | `python scripts/census/figures/fig5_edd_requirement.py --data-root data/archive` | archive: `results/census/ceiling_series/`, `results/census/maintenance_summary/`, `results/census/soundness_followup/` |
| Fig 6 | `python scripts/census/figures/fig6_curation_pilot.py --data-root data/archive` | archive: `results/census/curation_pilot/` |
| Fig 7 | `python scripts/census/figures/fig7_search_verification.py --data-root data/archive` | archive: `results/census/exact_biology_reduced/`, `results/census/exact_summary/`, `results/census/genome_closure/`, `results/census/glcd_minimum/`, `results/census/soundness_followup/`, `results/census/validation_campaign/`, `results/census/validation_summary/` |
| Fig A (S1 Appendix) | `python scripts/census/figures/figA_exact_closure.py --data-root data/archive` | archive: `results/census/first_figures/`, `results/census/probe_transport/`, `results/census/soundness_replay/` |
| Fig B (S1 Appendix) | `python scripts/census/figures/figB_pipeline_coverage.py --data-root data/archive` | archive: `results/census/method_pilot/`, `results/census/probe_transport/` |
| Fig C (S1 Appendix) | `python scripts/census/figures/figC_cost_object.py --data-root data/archive` | archive: `results/census/method_pilot/`, `results/census/probe_transport/` |
| Fig D (S1 Appendix) | `python scripts/census/figures/figD_mechanisms.py --data-root data/archive` | archive: `results/census/method_pilot/`, `results/census/probe_transport/`, `results/census/soundness_replay/` |
| Fig E (S1 Appendix) | `python scripts/census/figures/figE_scale_results.py --data-root data/archive` | archive: `results/census/organisms/`, `results/census/scale_series/` |
| Fig F (S1 Appendix) | `python scripts/census/figures/figF_slack_organism.py --data-root data/archive` | archive: `results/census/organism_prediction/`, `results/census/slack_sweep/` |
| Fig G (S1 Appendix) | `python scripts/census/figures/figG_numerical_diagnostics.py --data-root data/archive` | archive: `results/census/organisms/` |
| Fig H (S1 Appendix) | `python scripts/census/figures/figH_direct_union.py --data-root data/archive` | archive: `results/census/union_direct/` |
| Fig I (S1 Appendix) | `python scripts/census/figures/figI_union_thermo.py --data-root data/archive` | archive: `results/census/union_thermo/` |
| Fig J (S1 Appendix) | `python scripts/census/figures/figJ_numerical_robustness.py --data-root data/archive` | archive: `results/census/participation_study/` |
| Fig K (S1 Appendix) | `python scripts/census/figures/figK_union_comparison.py --data-root data/archive` | archive: `results/census/participation_study/` |
| Fig L (S1 Appendix) | `python scripts/census/figures/figL_whole_network_tasks.py --data-root data/archive` | archive: `results/census/participation_study/` |
| Fig M (S1 Appendix) | `python scripts/census/figures/figM_counterexample.py --data-root data/archive` | archive: `results/census/participation_followup/` |
| Fig N (S1 Appendix) | `python scripts/census/figures/figN_cofactor_routes.py --data-root data/archive` | archive: `results/census/participation_followup/` |
| Fig O (S1 Appendix) | `python scripts/census/figures/figO_fba_tfa_benchmark.py --data-root data/archive` | archive: `results/census/fba_tfa_benchmark/analysis/` |
| Fig P (S1 Appendix) | `python scripts/census/figures/figP_fba_tfa_sensitivity.py --data-root data/archive` | archive: `results/census/fba_tfa_benchmark/analysis/`, `results/census/fba_tfa_benchmark/sensitivity_debris0/analysis/` |
| Table A (S1 Appendix) | `python scripts/census/figures/tableA_maintenance_unions.py --data-root data/archive` | archive: `results/census/maintenance_summary/` |
| Method runs (Figs 1-2, A-N, Table A records) | see scripts/census/method/README.md | shipped: `configs/census/`, `models/e_coli/iML1515/model.json`, `models/pseudomonas/iJN1462/model.xml` |
| Exact certification (Figs 3, 4, 7, M records) | see scripts/census/exact/README.md | shipped: `configs/census/`, `docs/census/TOOLCHAIN.md` |
| Curation pilot (Fig 6, Tables 2, G-K records) | see scripts/census/curation/README.md | shipped: `docs/census/curation_pilot_protocol.md`, `models/pseudomonas/iJN1462/model.xml`; archive: `results/census/curation_pilot/frozen_protocol.json`, `results/census/curation_pilot/frozen_protocol.sha256` |
| Tables L-Q (S1 Appendix): benchmark analysis, final diagnostic and satisfiable recheck | see scripts/census/benchmark/README.md (ten analysis scripts, --data-root data/archive; Tables L, N, Q written from the reports) | archive: `results/census/fba_tfa_benchmark/`, `results/census/validation_campaign/frozen/` |
| Controlled FBA/TFA benchmark runs (Tables L-Q, Figs O-P records) | see scripts/census/benchmark/README.md | shipped: `docs/census/TOOLCHAIN.md`, `models/e_coli/e_coli_core/model.json`; archive: `results/census/fba_tfa_benchmark/manifest.json`, `results/census/fba_tfa_benchmark/main/CAMPAIGN.json`, `results/census/fba_tfa_benchmark/proof_tools/`, `results/census/validation_campaign/frozen/` |
| S1 Appendix, Section 5.9 (numerical reliability counts) | `python scripts/census/analyze_numerical_reliability.py --data-root data/archive --out-dir <new folder>` | archive: the 392 recorded evidence files listed in the recorded `summary.json` (390 under 24 folders of `results/census/` and `results/census/artifact_relocations.json` in the archive, plus the shipped `configs/census/soundness_replay/REPLAY_CONTRACT.md`; 368 of them are in `census_validation_and_audit.tar.gz`, 18 in `census_records.tar.gz` and 6 in `census_fba_tfa_benchmark.tar.gz`); recorded outputs `results/census/numerical_reliability/` (`census_validation_and_audit.tar.gz`; see REPRODUCE.md) |
| Table N † cells (S1 Appendix; FRD7 and SUCDi certified excluded at C = 36, 37) | `python scripts/census/benchmark/analysis/october_exact_exclusions.py --data-root data/archive --out-dir <new folder>` (re-runs Ethos on the two saved proofs, no solver) | archive: `results/census/validation_targeted/` (queries, SMT files, CPC proofs, Ethos logs, protocol, `proof_tools/`; `census_validation_and_audit.tar.gz`), `results/census/fba_tfa_benchmark/`, `results/census/validation_campaign/frozen/` (`census_fba_tfa_benchmark.tar.gz`) |
| Tables 1, 2 (article), B-K and the task-context table (S1 Appendix) | not scripted in this release: written in the manuscript from the recorded summaries their captions name (Table 3 of the article compares related methods from the literature and reads no record) | archive: `results/census/curation_pilot/`, `results/census/participation_study/`, `results/census/ceiling_series/`, `results/census/membership_baseline/`, `results/census/soundness_followup/`, `results/census/scip_exact_pilot/` and the other folders `docs/census/REPRODUCE.md` names for each cell (`census_supporting_records.tar.gz` and `census_proof_artifacts.tar.gz`; see DATA.md) |

Each figure script writes `<Name>.png`, `.pdf`, `_source_map.tsv` and
`.inputs.tsv` (every input read, with its SHA-256) under
`figures/census/paper/`; `--reference <published.png>` compares the result
with a published file. Fonts are pinned per figure
(`scripts/census/figures/_lib/style.py`): Liberation Sans from the
Debian/Ubuntu packages `fonts-liberation` and `fonts-liberation2`, both of
which byte-identical files need (`apt install fonts-liberation
fonts-liberation2`). The published PNG files were drawn
with matplotlib 3.10.6, Pillow 11.3.0 and NumPy 2.3.3; other versions draw
the same figures with small pixel differences. For byte-identical files:
`python -m pip install matplotlib==3.10.6 pillow==11.3.0 numpy==2.3.3`.

## Controlled FBA/TFA benchmark

S1 Appendix, Section 6 (Tables L-Q, Figs O and P) runs five procedures
on the frozen E. coli core family at the same absolute ceilings (C = 36, 37
and 39): FBA support enumeration (A), the same enumeration followed by an
existential TFA (δ = 0) filter (B), direct TFA support enumeration (C),
CENSUS under TFA (D) and CENSUS under FBA as a control (E), with Z3 on one
thread and 1,800 s per run; a declared sensitivity family and a final
targeted diagnostic follow. The code is in `scripts/census/benchmark/` (its
README lists every script, the order in which the analysis scripts run and
how the copies relate to the recorded ones), the tests in
`tests/census/test_fba_tfa_benchmark.py` and `test_fba_tfa_debris0.py`; they
need z3 and cvc5, and the tests that read the records or check proofs skip,
with the reason, until the benchmark archive and the pinned Ethos are in
place. The complete record (protocol, manifests, ledgers, witnesses, saved
queries, proofs, Ethos outputs, reports) is the archive file
`census_fba_tfa_benchmark.tar.gz` (`docs/census/DATA.md`). Figs O and P and
the products behind Tables M, O and P are redrawn from it without a solver
(table above); re-running a campaign needs the exact toolchain of
`docs/census/TOOLCHAIN.md`, up to 6 h, and the numerical stack the core
family was frozen with: each run rebuilds the family and compares it with the
frozen one bit for bit, which NumPy 2.3.3 with its default BLAS threading
reproduces and one BLAS thread or NumPy 2.4.6 does not (details in the
benchmark README).

The benchmark's own reports (`report/REPORT.md`,
`sensitivity_debris0/report/REPORT_debris0.md`, `final/FINAL_REPORT.md`) are
corrected by `final/ERRATUM_20261204.md`, which takes precedence: earlier
direct exact queries on the identical frozen (primary) family certify that
FRD7 and SUCDi take part in no TFA (δ = 0) support of size at most 37
(evidence: `final/october_exact_exclusions.json`). The frozen family and the
declared sensitivity family (`debris0`) are different problems; a result of
one is not reported for the other.

## Re-running the analyses

The commands that produced the records, stage by stage, are in
`scripts/census/method/README.md` (enumeration, direct unions, coverage),
`scripts/census/exact/README.md` (exact certification) and
`scripts/census/curation/README.md` (the curation pilot). They need Gurobi
and a Gurobi licence (free academic or commercial; the size-limited licence
bundled with `gurobipy` 12.0.3 expired on 23 November 2026); the exact route also needs
the toolchain of `docs/census/TOOLCHAIN.md`. The models are in `models/`
(`models/README.md`), the media in `data/media/`.
