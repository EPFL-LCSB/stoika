# CENSUS exact certification

The exact route re-checks what the floating-point runs established: positive
points are re-audited in exact rationals, exclusions are decided twice (Z3 and
cvc5 on the saved SMT query, with cvc5's CPC proof checked by Ethos), and the
rational MILP route runs SCIP with exact solving (SoPlex) and checks its
certificates with VIPR. The toolchain, its versions, build steps and checksums
are in `docs/census/TOOLCHAIN.md`; `source` its environment before these
commands. All commands run from the repository root with `python` and write
under `results/census/`.

| results folder | paper item | commands |
|---|---|---|
| `exact_biology/`, `exact_biology_reduced/`, `exact_proof_extension/`, `exact_summary/` | Fig 3 | `python scripts/census/run_exact_biology.py`; `python scripts/census/run_exact_biology_reduced.py`; `python scripts/census/extend_exact_proof_checks.py`; `python scripts/census/analyze_exact_publication.py` |
| `glcd_minimum/` | Figs 3, 4, 7 | `python scripts/census/run_glcd_minimum.py` |
| `validation_campaign/`, `validation_summary/` | Figs 4, 7 | `python scripts/census/run_validation_campaign.py --stage all`; `python scripts/census/analyze_validation_publication.py` |
| `validation_targeted/` | Table N † cells (S1 Appendix, Sections 6.3, 10.11) | `python scripts/census/run_validation_targeted.py --stage all` (config `configs/census/validation_targeted.json`); the benchmark's `python scripts/census/benchmark/analysis/october_exact_exclusions.py` re-checks the FRD7 and SUCDi proofs with Ethos and binds them to the frozen family (no solver) |
| `genome_closure/` | Figs 4, 7 | `python scripts/census/run_genome_closure.py --stage freeze`, then `--stage exact` / `--stage scip` / `--stage numerical` per pool |
| `soundness_followup/` | Figs 4, 5, 7 | `python scripts/census/run_soundness_followup.py` |
| `scip_exact_pilot/` | rational MILP route | `python scripts/census/run_scip_exact_pilot.py` |
| `participation_followup/` (counterexample) | Fig M | `python scripts/census/verify_rational_counterexample.py` |

The numerical-reliability counts of S1 Appendix Section 5.9 (decisions checked independently,
confirmed, contradicted, unresolved) are a solver-free reanalysis of 392 recorded evidence files:
`python scripts/census/analyze_numerical_reliability.py --data-root <folder holding results/census/>
--out-dir <new folder>` (standard library only; about 15 s) writes `summary.json`, `table.tsv` and
`README.md`; the recorded outputs are `results/census/numerical_reliability/`.

An exclusion is counted only when its proof checks; a timeout, an unknown or a
proof that fails or cannot be exported leaves the reaction unresolved.
