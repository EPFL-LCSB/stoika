# CENSUS paper figures and tables

One script per figure of the article (Figs 1–7) and of the S1 Appendix (Figs A–P), and one per
regenerated table. They redraw from recorded results under `results/census/` and never solve
anything. All drawing code is in `_lib/` (one module per topic, composed by `_lib/kit.py`; the
layouts, panel letters and captions are in `_lib/figures.yaml`); `_common.py` is the runner.
Figs O and P (the controlled FBA/TFA benchmark) are drawn by the benchmark's own figure scripts
(`../benchmark/analysis/make_figures.py` and `make_figures_debris0.py`; guide in
`../benchmark/README.md`); their wrappers here take the same `--data-root` and `--out-dir` and
write the four panels of each figure, one image each, in the records' layout under `--out-dir`.

```bash
python scripts/census/figures/fig1_counted_object.py                 # writes figures/census/paper/Fig1.{png,pdf}
python scripts/census/figures/fig1_counted_object.py --data-root DIR --out-dir OUT --reference published.png
```

* `--data-root`: the folder holding `results/census/` (default: this checkout, or the unpacked data archive).
  A missing input stops the script with its name before anything is drawn.
* `--out-dir`: where `<Name>.png`, `<Name>.pdf`, `<Name>_source_map.tsv` and `<Name>.inputs.tsv` (every
  input read, with its SHA-256) are written; never under `thesis/`.
* `--reference`: compare the product with a published file (`identical`, `pixel-identical` or the difference).
* Fonts are pinned per figure (`_lib/style.py`) so the published PNG files are reproduced byte for byte;
  `--uniform-fonts` draws every face from the liberation2 release instead.

## Figure map

| paper | script | registry key | drawing module | recorded results (`results/census/`) |
|---|---|---|---|---|
| Fig 1 | `fig1_counted_object.py` | `fig1` | `_lib/counted_object.py` | `first_figures`, `fig1_inputs` |
| Fig 2 | `fig2_maintenance_alternatives.py` | `fig20` | `_lib/maintenance_alternatives.py` | `ceiling_series`, `membership_baseline`, `support_count` |
| Fig 3 | `fig3_cofactor_exact.py` | `fig16` | `_lib/cofactor_exact.py` | `exact_biology`, `exact_biology_reduced`, `exact_proof_extension`, `exact_summary`, `glcd_minimum`, `support_count` |
| Fig 4 | `fig4_thermo_sensitivity.py` | `fig18` | `_lib/search_verification.py` | `exact_biology_reduced`, `exact_summary`, `genome_closure`, `glcd_minimum`, `soundness_followup`, `validation_campaign`, `validation_summary` |
| Fig 5 | `fig5_edd_requirement.py` | `fig19` | `_lib/edd_requirement.py` | `ceiling_series`, `maintenance_summary`, `soundness_followup` |
| Fig 6 | `fig6_curation_pilot.py` | `fig21` | `_lib/curation_pilot.py` | `curation_pilot` |
| Fig 7 | `fig7_search_verification.py` | `fig17` | `_lib/search_verification.py` | `exact_biology_reduced`, `exact_summary`, `genome_closure`, `glcd_minimum`, `soundness_followup`, `validation_campaign`, `validation_summary` |
| Fig A | `figA_exact_closure.py` | `fig2` | `_lib/exact_closure.py` | `first_figures`, `probe_transport`, `soundness_replay` |
| Fig B | `figB_pipeline_coverage.py` | `fig3` | `_lib/pipeline_coverage.py` | `method_pilot`, `probe_transport` |
| Fig C | `figC_cost_object.py` | `fig4` | `_lib/cost_object.py` | `method_pilot`, `probe_transport` |
| Fig D | `figD_mechanisms.py` | `fig5` | `_lib/mechanisms.py` | `method_pilot`, `probe_transport`, `soundness_replay` |
| Fig E | `figE_scale_results.py` | `fig6` | `_lib/scale_results.py` | `organisms`, `scale_series` |
| Fig F | `figF_slack_organism.py` | `fig7` | `_lib/slack_organism.py` | `organism_prediction`, `slack_sweep` |
| Fig G | `figG_numerical_diagnostics.py` | `fig8` | `_lib/numerical_diagnostics.py` | `organisms` |
| Fig H | `figH_direct_union.py` | `fig9` | `_lib/direct_union.py` | `union_direct` |
| Fig I | `figI_union_thermo.py` | `fig10` | `_lib/union_thermo.py` | `union_thermo` |
| Fig J | `figJ_numerical_robustness.py` | `fig11` | `_lib/participation_study.py` | `participation_study` |
| Fig K | `figK_union_comparison.py` | `fig12` | `_lib/participation_study.py` | `participation_study` |
| Fig L | `figL_whole_network_tasks.py` | `fig13` | `_lib/participation_study.py` | `participation_study` |
| Fig M | `figM_counterexample.py` | `fig14` | `_lib/followup_checks.py` | `participation_followup` |
| Fig N | `figN_cofactor_routes.py` | `fig15` | `_lib/followup_checks.py` | `participation_followup` |
| Fig O | `figO_fba_tfa_benchmark.py` | none | `../benchmark/analysis/make_figures.py` | `fba_tfa_benchmark` |
| Fig P | `figP_fba_tfa_sensitivity.py` | none | `../benchmark/analysis/make_figures_debris0.py` | `fba_tfa_benchmark` |

The commands that produced those results are in `../method/README.md`, `../exact/README.md` and
`../curation/README.md`.

## Tables

| table | script | recorded results |
|---|---|---|
| Table A (S1 Appendix) | `tableA_maintenance_unions.py` | `maintenance_summary/summary.json` |

The other tables (Tables 1–2 of the article, Tables B–K and the task-context table of the S1 Appendix)
were written by hand in the manuscript from the recorded summaries named in their captions; no script
regenerates them yet. Table 3 of the article compares related methods from the literature and reads
no record. Tables L–Q of the S1 Appendix (the benchmark) were written from the products
of `../benchmark/analysis/` (Tables M, O and P) and from the benchmark reports (Tables L, N and Q);
see `../benchmark/README.md`. The † cells of Table N (FRD7 and SUCDi certified excluded at C = 36
and 37 by earlier direct exact queries) rest on `final/october_exact_exclusions.json`, written by
`../benchmark/analysis/october_exact_exclusions.py` from the records of `validation_targeted/`.
The counts of S1 Appendix Section 5.9 come from `../analyze_numerical_reliability.py`
(`../exact/README.md`).
