# Controlled FBA/TFA benchmark

The controlled FBA/TFA benchmark of the CENSUS paper (Methods, "Controlled FBA/TFA
benchmark"; S1 Appendix, Section 6, Tables L-Q and Figs O and P). Five procedures
answer the same question on the frozen E. coli core family of the CENSUS validation
campaign (glucose medium, 75 counted reactions) at the same absolute ceilings C = 36, 37 and 39:

| arm | procedure |
|---|---|
| A | FBA support enumeration with exact-pattern cuts |
| B | the same FBA enumeration, then an existential fixed-support TFA (δ = 0) filter |
| C | direct TFA (δ = 0) support enumeration |
| D | CENSUS under TFA (δ = 0) |
| E | CENSUS under FBA (control) |

Z3 runs with one thread; each run has 1,800 s (proof export and checking included) and
the campaign 6 h; three seeds were planned. "Confirmed" (W) means an exactly validated
rational witness; "certified" (Q) means Z3 and cvc5 infeasibility on the same saved query
plus a CPC proof checked by Ethos (toolchain: `docs/census/TOOLCHAIN.md`); anything else
is unresolved. A declared sensitivity family (`debris0`: the two floating-point residues of
H2Ot and ACALDt set to exact zero, together) was run as a second campaign, followed by a
targeted diagnostic of six certified FBA supports at C = 36.

## Folders

| folder | what |
|---|---|
| `fba_tfa/` | benchmark modules, the driver (plan, process groups, deadlines, ledger, resume) and the campaign supervisor; a campaign fingerprint hashes these files |
| `fba_tfa_sensitivity/` | the declared sensitivity family and its campaign |
| `../fba_tfa_benchmark/` | preparation-stage checks: the independent witness validator, family nesting, the canonical core-family rebuild |
| `analysis/` | the analysis, table and figure producers of the paper (below) |
| `final_diagnostic/` | the code of the final targeted diagnostic |

Tests: `tests/census/test_fba_tfa_benchmark.py` (toy networks against a brute-force oracle,
the core family, the driver) and `tests/census/test_fba_tfa_debris0.py` (the sensitivity
family). They need z3 and cvc5; the tests that read the records or check proofs skip, with the
reason, while the benchmark records or the pinned Ethos are absent.

## Reproduce the tables and figures from the records

Every script in `analysis/` takes `--data-root DIR` (the folder holding `results/census/`;
default `$CENSUS_DATA_ROOT`, else this checkout; `data/archive` for the unpacked data
archive) and `--out-dir DIR` (default: the records folder itself, where the original
copies wrote; products keep the records' layout). No script calls a solver. In this order:

```bash
python scripts/census/benchmark/analysis/inflight_fingerprints.py           # analysis/inflight_queries.json
python scripts/census/benchmark/analysis/analyse_campaign.py                # analysis/ run, identity, stuck-query, cost tables (Table M)
python scripts/census/benchmark/analysis/review_round1_checks.py            # analysis/review_round1_checks.json
python scripts/census/benchmark/analysis/october_exact_exclusions.py        # final/october_exact_exclusions.json (erratum; runs Ethos, ~6 s)
python scripts/census/benchmark/analysis/make_figures.py                    # report/figures/ = Fig O a-d
python scripts/census/benchmark/analysis/inflight_fingerprints_debris0.py   # sensitivity_debris0/analysis/
python scripts/census/benchmark/analysis/analyse_debris0.py                 # sensitivity_debris0/analysis/ (Table M)
python scripts/census/benchmark/analysis/make_figures_debris0.py            # sensitivity_debris0/report/figures/ = Fig P a-d
python scripts/census/benchmark/analysis/final_table.py                     # final/final_table.{csv,md}, final_checks.json (Table O)
python scripts/census/benchmark/analysis/satisfiable_recheck.py             # final/satisfiable_recheck.json (Table P)
python scripts/census/benchmark/analysis/eval_controls.py                   # final/eval_controls.json
```

`analyse_campaign.py` and `analyse_debris0.py` read the in-flight fingerprints from their own
output folder, so the fingerprint scripts run first; every other input is read from the
records under `--data-root`. `scripts/census/figures/figO_fba_tfa_benchmark.py` and
`figP_fba_tfa_sensitivity.py` draw Figs O and P with the same options. Tables L, N and Q,
and the wording of Tables M, O and P, were written in the manuscript from these products
and the benchmark reports (`report/REPORT.md`, `sensitivity_debris0/report/REPORT_debris0.md`,
`final/FINAL_REPORT.md`).

Checked on 2026-11-30 against the records (`--out-dir` a fresh folder): of the 44 products,
35 are byte-identical, `final/satisfiable_recheck.json` differs only in its recorded run time
(`_about.wall_sec`), and the eight PDF files differ only in their creation date. This check used
the working-repository copies. With the copies in this release and the deposited records, the
counts differ only where a product echoes a path or a folder name (the release's folder names,
the placeholders of the deposited copies) or a date; `docs/census/REPRODUCE.md` gives the
counts of the last check. Every number is identical. This check predates the erratum below. The eight PNG panels are the
images of Figs O and P in the S1 Appendix.

**Erratum of 2026-12-04** (`final/ERRATUM_20261204.md`). Earlier direct exact queries on the identical frozen-family
problem certify that FRD7 and SUCDi take part in no TFA (δ = 0) support of size at most 37.
`october_exact_exclusions.py` (new; it re-runs the pinned Ethos on the two saved proofs and calls no solver) writes
the evidence and the corrected primary bounds to `final/october_exact_exclusions.json`; it reads the saved queries,
SMT files and proofs of `results/census/validation_targeted/` and needs cvc5 (no solving, only its SMT-LIB
printer) and the pinned Ethos of that folder. `make_figures.py` (panels b, d) and `make_figures_debris0.py` (panel b)
read the recorded `final/october_exact_exclusions.json` (and `final/final_checks.json`) under `--data-root`, and both
copies of each were changed; the old panels are kept in the records as `*_pre_erratum.{png,pdf}`. Panels O a, O c and
P a, c, d are unchanged. The erratum takes precedence over `report/REPORT.md`, `sensitivity_debris0/report/REPORT_debris0.md`
and `final/FINAL_REPORT.md`, which stay as recorded.

Later the same day, panel P b was regenerated with larger text only (reaction labels 5.6 to 8 pt, column
labels 5.6 to 7 pt, counts 5.5 to 6.5 pt, figure height 10.2 to 11.6 in), so that the labels stay legible at print
size. Cells, rows, columns, colours and legend are unchanged; panels P a, c, d regenerate pixel-identical.

## Re-running the benchmark

The commands that ran the recorded campaigns are in the docstrings of
`fba_tfa/driver.py` (one plan: arms x ceilings x seeds), `fba_tfa/freeze_campaign.py` and
`fba_tfa/launch_campaign.sh` (freeze and start a campaign; resume is the same command),
and `fba_tfa_sensitivity/freeze_sensitivity.py` and `launch_sensitivity.sh` (the declared
sensitivity campaign). The recorded settings are in `main/CAMPAIGN.json` of the records:
arms A-E, ceilings 36, 37 and 39, seeds 0-2, `--budget-s 1800`, `--global-limit-s 21600`,
`--memory-gib 8` and the order seed recorded as `order_seed` (it fixes the arm order). A resume
refuses to run when the benchmark code, the frozen family bundles or the manifest differ from the fingerprint the
campaign recorded, so a recorded campaign resumes only with the code that froze it; a new
run starts from `driver.py` with a new `--out` folder. The benchmark reads its inputs
(the frozen core families in `results/census/validation_campaign/frozen/`, the
preparation manifest and witness, the pinned Ethos and CPC signatures in `proof_tools/`)
under `results/census/` of this checkout, and z3 and cvc5 from `$CENSUS_EXACT_DEPS`, by
default `~/.local/share/census-toolchain/exact-deps` (`docs/census/TOOLCHAIN.md`).

Every run on the core family first rebuilds it in a child process (`arm_runner.py`,
`bench_family.load_core(rebuild=True)`) and refuses to start unless the rebuilt family equals
the frozen one bit for bit. That rebuild depends on the numerical stack: on the authors'
machine (72 cores) NumPy 2.3.3 with its default BLAS threading reproduces the frozen family,
while one BLAS thread (`OMP_NUM_THREADS=1`) or NumPy 2.4.6 changes 84 variable bounds and 58
component-contribution rows in their last bits (relative differences 1e-14 to 1e-10), and the
check refuses (the four tests that use the `core` fixture then error). The analysis scripts
above read the frozen families and are not affected.

The final diagnostic ran from a copy of `final_diagnostic/` inside its batch folder
(`results/census/fba_tfa_benchmark/final_diagnostic_debris0/code/`): `fd_prepare.py`
freezes the batch (MANIFEST.json, refused if one exists), `launch.sh` starts `fd_driver.py`
detached, which runs each support through `fd_runner.py`. The driver refuses to run when the
code differs from the SHA-256 values frozen in MANIFEST.json. The four files in the working
repository have exactly those values; the copies in this release differ from them only where
the release rewrites interpreter calls and internal module and folder names, so the recorded
values identify the code as it ran, and this release's driver refuses to start a recorded batch.

## Provenance of the copies

The scripts in `analysis/` and `final_diagnostic/` were promoted from the benchmark's
record folder (`results/census/fba_tfa_benchmark/`), where the originals stay as
the provenance of the recorded products. Changes in the copies: the input and output
folders come from `analysis/_paths.py` instead of the script's own location, the run
lines name the new location, and unused imports were removed. SHA-256 of each file in the
working repository (a release snapshot renames the package and the record folders, which
changes the bytes of some copies; in this release, `analyse_campaign.py` and `identity_and_diagnosis.py` also lost
two comments that named a review round, so their bytes differ from the values below while their code is the same):

| copy | original (in the record folder) | original SHA-256 | copy SHA-256 |
|---|---|---|---|
| `analysis/analyse_campaign.py` | `analysis/analyse_campaign.py` | `2abd5fcad7a6c0893bbe31353e21a670e008159cf99e06973892e2d87a180636` | `c97e00adbbec2a534e822c79eeabb00230f48c96e6cfef99c68d2afc7af0845b` |
| `analysis/identity_and_diagnosis.py` | `analysis/identity_and_diagnosis.py` | `1d0ea720c526f51a71ccf79d5ee3e20addf82ac774118f1009bab7135bd3d510` | same bytes |
| `analysis/inflight_fingerprints.py` | `analysis/inflight_fingerprints.py` | `b29c750ba641dcc16f343af6ae3f123bec67ac291ca14cd4e66254d68924136b` | `bf977f4ef6a1cd93694e4e289d0c8b8716fc410e92660ec25fd6cbaac15b4972` |
| `analysis/review_round1_checks.py` | `analysis/review_round1_checks.py` | `75b94136434e9d00b0cb229db285e7e08725a7279fd2a62ef920b8c9be8a9082` | `c4600d02eab98d77277d57213e648a83a4863baddabdd822ef0b1517f50e8c57` |
| `analysis/make_figures.py` (erratum 2026-12-04; before: `905be86b…` / `0f60ca46…`) | `analysis/make_figures.py` | `f6ba0854c4ce60c0e42208ed26fe9064716e8a05c3761dba617c5d4a58b21528` | `14744786304b83e60b1907a4ee54f685ef19d5c24427972631ed46cb2d473e11` |
| `analysis/inflight_fingerprints_debris0.py` | `sensitivity_debris0/analysis/inflight_fingerprints_debris0.py` | `d68bdd2a6aba441e30e11f8f0033109c448a7e3b90f6108243acbe7e411edfdb` | `fcfe564db088ec708c8eeb432f8883e683aff36f89841c73e275cf1e57467642` |
| `analysis/analyse_debris0.py` | `sensitivity_debris0/analysis/analyse_debris0.py` | `9aaf17a071faead7d7e22b053be66ff74db44b45810695b6e5206599a01bb698` | `0334f5a45c5ad5c13dcff24ca1ca0250f1beea7f7b396c99aeae68cfc2fbfd72` |
| `analysis/make_figures_debris0.py` (erratum 2026-12-04, then panel b text sizes 2026-12-04; before the erratum: `4403614b…` / `ac4f8739…`; between the two changes: `fdaf74ce…` / `eec70bf3…`) | `sensitivity_debris0/analysis/make_figures_debris0.py` | `b0fe9ab17fc245f61f8596e1d26524683ec1708742bcae7ee20d74791ba85d32` | `79ec2501c5f762984ae2b6afa89755336183b2e68bee63e1a91be23c8e9afc71` |
| `analysis/october_exact_exclusions.py` (new, erratum 2026-12-04) | none (written in `scripts/`) | – | `00f43d124c5e3475e082cec58ec2439e1033810d31bb291a7c84a373cc918ae4` |
| `analysis/final_table.py` | `final/final_table.py` | `f7351e607eca9360bfca346b6343f3ecbc1da05b80cef50e211c44a16d097f07` | `a4b8855a25d3666630b9d8959300727df9ae94bdb87383c61f2c9525aca1afda` |
| `analysis/satisfiable_recheck.py` | `final/satisfiable_recheck.py` | `fcc5f269143cbb5dce73051bcc6ffa913a32d77d2f966928554414b22e071fc0` | `d6fa27d1c5003e4cfbf0d2dff0efc4a47b527317777f2c6bc211dae2ef243d5c` |
| `analysis/eval_controls.py` | `final/eval_controls.py` | `b554dc28f87907cdb988c7d4d6d4989125f0fd4815986ff6a2a106b28940bb7d` | `6d2a643de16c9e74e77681f34eb4f7a89fe1d1602f03e05bdaea2ac442d31bd2` |
| `analysis/exact_eval.py` | `final/exact_eval.py` | `76162ea7bc13aea2e6a0ae4bb7b240957ae0d2abaf7b6ca5b46c4b398029075a` | same bytes |
| `final_diagnostic/fd_prepare.py` | `final_diagnostic_debris0/code/fd_prepare.py` | `47071dc0c2fb47721db66616f144100481e6bd94db8b426a9d41a989a9905bb7` | same bytes |
| `final_diagnostic/fd_driver.py` | `final_diagnostic_debris0/code/fd_driver.py` | `305399d6c2389735fbca5a9b8e7893fc43507ffd70a8d32797ccdad364f71acf` | same bytes |
| `final_diagnostic/fd_runner.py` | `final_diagnostic_debris0/code/fd_runner.py` | `a9ee2b44ee1db040e710826aea923ea784a8172aa90deed04afb509d060d3910` | same bytes |
| `final_diagnostic/launch.sh` | `final_diagnostic_debris0/code/launch.sh` | `057dac61a6edf05238380ab1a1b9d1f8fe96fd2e4b3b3a6ebf87e7fad00310d0` | same bytes |
