# CENSUS method runs: enumeration, direct unions and coverage semantics

These are the analyses behind the paper's method results: the matched-family
pilot, the scale, slack and organism series, the direct union queries (FBA and
thermodynamic families), the whole-network task study, the *P. putida*
maintenance and EDD application and its budget ceiling series. Every command
runs from the repository root with `python`, needs Gurobi (spawned workers,
never forked; `Threads` is set per stage) and writes under `results/census/`.
Re-running a stage whose manifest exists skips it; delete the manifest to redo.
The entry points live one folder up, in `scripts/census/`, with the helper
modules they import (`census_*.py`).

| results folder | paper item | commands |
|---|---|---|
| `first_figures/`, `soundness_replay/` | Figs 1, A, D | `python scripts/census/run_exact_controls.py`; `python scripts/census/run_method_pilot.py` |
| `method_pilot/` | Figs B, C, D | `python scripts/census/t3_calibration.py`; `python scripts/census/t8_certified_pilot.py` |
| `organisms/` | Figs E, G | `python scripts/census/t11_organism_calibration.py` |
| `scale_series/` | Fig E | `python scripts/census/t15_scale_ladder.py` |
| `slack_sweep/`, `organism_prediction/` | Fig F | `python scripts/census/t16_slack_sweep.py`; `python scripts/census/t17_organism_prediction.py` |
| `union_direct/` | Fig H | `python scripts/census/run_union_qualification.py` |
| `union_thermo/` | Fig I | `python scripts/census/run_union_thermo_qualification.py`; `python scripts/census/run_union_thermo_followup.py` |
| `participation_study/` | Figs J, K, L | `python scripts/census/run_publication_study.py --stage {controls,robustness,benchmark,tasks,uncertain,independent}`; `python scripts/census/continue_publication_study.py`; `python scripts/census/analyze_publication_study.py` |
| `participation_followup/` | Figs M, N | `python scripts/census/analyze_publication_followup.py` |
| `maintenance_summary/` | Fig 5; Table A | `python scripts/census/run_maintenance_application.py --stage all`; `python scripts/census/analyze_maintenance_summary.py` |
| `ceiling_series/`, `membership_baseline/`, `support_count/` | Fig 2 | `python scripts/census/run_ceiling_series.py --stage freeze`, then `--stage union --ceiling C` for C = 10..24; `python scripts/census/run_membership_baseline.py`; `python scripts/census/run_support_count.py` |

The figures and Table A are redrawn from these folders by
`scripts/census/figures/` (no solver). The exact checks that close the unions
are in `../exact/README.md`.
