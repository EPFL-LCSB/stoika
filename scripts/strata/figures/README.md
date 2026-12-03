# STRATA paper: one script per figure and table

Each script redraws one figure of the STRATA paper (or writes one group of table
values) from the recorded results. No optimization problem is solved. Example:

```bash
python scripts/strata/figures/fig2_construction.py --data-root /path/to/data_archive --out-dir out/
python scripts/strata/figures/fig2_construction.py --reference published_fig2.png   # compare
```

- `--data-root` is the folder that holds `results/`, `data/` and `models/`: this
  checkout by default, or the unpacked Zenodo data archive
  (`scripts/strata/fetch_data_archive.py`).
- Every script runs its steps in a private work tree (`_common.py`). Linked data
  folders are copy-on-write, so the data root is never modified.
- `--reference` compares the product with a published image and prints
  `identical`, `pixel-identical`, or the number of differing pixels.
- All drawing code lives in `_lib/`, one module per topic. The figure scripts only
  name the `_lib` modules to run and the product to keep.

## Fonts

Two Liberation Sans releases (`liberation/` and `liberation2/`) are often
installed side by side. matplotlib ranks them equally, so the font cache used to
decide which one was drawn. `_lib/style.py` removes that freedom: before any
drawing it keeps exactly one release per face (regular, bold, italic, bold
italic), chosen by the folder name of the font file. `style.PUBLISHED` records
the choice that reproduces each published image byte for byte; `--uniform-fonts`
draws every face from `liberation2` instead.

Figure 4 is drawn in Nimbus Sans (URW base35 fonts; on Debian and Ubuntu the
`fonts-urw-base35` package), found through fontconfig; no font file is shipped.
Without it the producer falls back to Helvetica, Arial or Liberation Sans and
records the face it used in `fig4_style_audit.json`. With Nimbus Sans and the
versions of `constraints.txt` its PNG is pixel-identical to the printed image;
the file bytes differ only in the PNG text chunk that names the matplotlib
release (the printed file was written by matplotlib 3.10.8, which reproduces it
byte for byte).

## Map

Numbering follows the manuscript (four main figures, Figures S1-S19, Table 1,
Tables S1-S16).

| Paper item | Script | `_lib` modules run (in order) | Recorded inputs (`results/strata/...`) |
|---|---|---|---|
| Fig. 1 | `fig1_workflow.py` | `workflow_figure` (uses `workflow_layout`, `workflow_primitives`, `concept_primitives`) | `figure_manifests/complete` |
| Fig. 2 | `fig2_construction.py` | `construction_figure` | `benchmark/construction` |
| Fig. 3 | `fig3_query_budget.py` | `cohort_figures` (uses `concept_primitives`, `cohort_primitives`) | `cohort` |
| Fig. 4 | `fig4_editing_routes.py` | `editing_routes_schematic` (checks the drawn facts against the report) | `edit_routes/edit_routes` |
| Figs. S1-S7, S9 | `figS1_formulations.py` ... `figS7_sequential.py`, `figS9_extensions.py` | `benchmark_figures --arch v2` (uses `print_style`, `benchmark_panels`, `confirmation_plots`, `cohort_timing_plots`, `yeast_plots`, `results_plots`) | `benchmark/solve_and_extraction`, `benchmark/publication_panel`, `cohort/confirmation`, yeast records |
| Figs. S8, S10 | `figS8_yeast_interventions.py`, `figS10_yeast_audit.py` | `benchmark_figures`, then `yeast_figures` | as above |
| Fig. S11 | `figS11_direct_controls.py` | `benchmark_figures --only-construction` | `benchmark/construction` |
| Fig. S12 | `figS12_architecture.py` | `benchmark_figures`, `yeast_figures`, then `architecture_figure` | as above |
| Figs. S13, S14, S16 | `figS13_guardrails.py`, `figS14_PPP_projection.py`, `figS16_historical_query_budget.py` | `guardrails_figure`, `ppp_figure` (uses `physiology_primitives`), `cohort_history_figures --only historical`, then `svg_trim` (needs librsvg, Poppler's `pdftoppm`/`pdfimages`) | `guardrails`, `edit_routes`, `cohort` |
| Fig. S15 | `figS15_historical_cohort.py` | `cohort_history_figures --only historical` | `cohort` |
| Fig. S17 | `figS17_respiratory.py` | `respiratory_figure` | `cohort/respiratory` |
| Figs. S18, S19 | `figS18_cohort_design.py`, `figS19_cohort.py` | `cohort_figures` | `cohort` |
| Table 1, Tables S4, S5, S11, S12 | `table1_cohort.py` | `cohort_numbers` | `cohort` |
| Table S2 | `tableS2_exported_problems.py` | `exported_problems_table` (the `counts` of each exported problem) | `benchmark/construction` (`registry_*.json`) |
| Tables S7-S9 | `tableS7_S9_workflow.py` | `benchmark_figures --arch v2` (the `tables_data` block) | `benchmark/publication_panel`, `benchmark/solve_and_extraction` |
| Tables S10, S15 | `tableS10_S15_construction.py` | `construction_figure` (manifest medians) | `benchmark/construction` |
| Supplementary text: extraction ratio | `supp_extraction_ratio.py` | `extraction_numbers` | `benchmark/solve_and_extraction` |

Tables S1 (solver-model dimensions), S3 (solver settings by experiment) and S6
(access route of ten Gurobi settings) are not scripted in this release; S13, S14
and S16 are descriptive. The results folder names are the names under which the
measurements were recorded; they are data, not code.

The drawing modules check that the recorded data files still match the hashes
stored with them, and refuse to draw otherwise. Code files that changed since a
measurement are reported, not refused.

## Measurements

The recorded results were measured with `scripts/strata/benchmark/` (construction
and solve benchmark, editing routes) and `scripts/strata/cohort/` (100-model
cohort, physiology and respiratory examples); their READMEs give the commands.
