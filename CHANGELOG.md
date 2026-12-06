# Changelog

All notable changes to stoika are documented in this file.

## 0.3.0 - 2026-12-06

CENSUS release. Archived on Zenodo with the CENSUS paper's reproducibility
materials:
CENSUS: Identifying reactions across alternative minimal and near-minimal metabolic networks (software and reproducibility materials),
https://doi.org/10.5281/zenodo.24893663 (tag `v0.3.0`, record https://zenodo.org/records/24893663).
STRATA's release `v0.2.0` keeps its own record and DOI (10.5281/zenodo.24800068); STRATA's
code is unchanged except `scripts/strata/fetch_data_archive.py` (below).

### CENSUS reproducibility materials

- `scripts/census/data_archive_manifest.json` names the Zenodo record of
  `v0.3.0` (title, DOI, record page and download URL of a file) and
  accounts for its fifteen files: the twelve data and support files with their
  size and SHA-256 (the five archives, their five licence notices,
  `census_records_manifest.json` and `path_scrub_map.json`), and the source
  archive of the tag, `REPRODUCE.md` and `SHA256SUMS`. It describes the five
  archives as packed (sizes, SHA-256, member counts and folders), lists the
  members of the three archives the scripts read and gives the full member
  list by its SHA-256.
- `python scripts/strata/fetch_data_archive.py --chapter census --extract`
  downloads the data and support files from that record and checks them; the
  proof archive `census_proof_artifacts.tar.gz` (6.8 GB) only with
  `--include census_proof_artifacts.tar.gz` or `--all`.
- `docs/census/REPRODUCE.md` maps every figure, table and quantitative
  statement of the paper and its S1 Appendix to its inputs, command or
  documented assembly, verification level and reproduction route, and names
  the release, the record and its files. `docs/census/DATA.md` explains
  partial download, the changes made for publication and what is not
  deposited.
- `docs/census/CLAIM_TO_EVIDENCE.tsv` (every figure and claim with its archive
  members and their SHA-256) and `docs/census/WITHHELD.md` (every file of the
  records not deposited, with size, SHA-256 and reason) ship. The S1 Appendix
  Section 5.9 rows give the documented commands, the 59 input digests that
  differ from the recorded ones and the one replay-contract cell that differs
  after folder mapping; the Fig O and Fig P rows carry the verification labels
  W+Q+U (Q only for FRD7 and SUCDi in the primary family at C = 36 and 37 and
  in the sensitivity family at C = 36). WITHHELD.md lists 6,131 files one by
  one and the 7,367-file SCIP tool tree by one digest.
- `docs/census/TOOLCHAIN.md` states the tested boundary of Ethos and the proof
  re-checks (x86-64 Linux), points to `constraints/strata-measured.txt` for
  `gurobipy==12.0.3` and lists which workflows solve with Gurobi.
- The CENSUS scripts and configuration files find the exact toolchain by one
  rule (`scripts/census/census_toolchain.py`): `$CENSUS_TOOLCHAIN/<folder>`,
  by default `~/.local/share/census-toolchain`, the install prefix of
  `docs/census/TOOLCHAIN.md`; `CENSUS_EXACT_DEPS`, `CENSUS_LPX_DEPS` and
  `CENSUS_SCIP_DEPS` override one folder each. No path of the authors'
  machine remains in a shipped script or configuration file.
- `scripts/census/analyze_numerical_reliability.py`: the solver-free
  reanalysis behind S1 Appendix Section 5.9, with `--data-root` and
  `--out-dir`; it reproduces the recorded table from the records.
  `scripts/census/summarise_numerical_reliability.py` and
  `analyze_numerical_reliability.py --questions` script the Section 5.9
  populations (722 and 771) and the table of the 26 genome-scale questions.
- Controlled FBA/TFA benchmark erratum: `october_exact_exclusions.py`
  re-checks the two earlier FRD7 and SUCDi proofs (Ethos, no solver) and
  writes the corrected primary-family bounds; Figs O b, O d and P b read
  them; Fig P b has larger labels. Fig I panel a labels the archived
  floating-point analysis as such, and its panel letters use the bold face
  of the published image.
- The CENSUS figure scripts accept a deposited copy that the archive's
  `results/census/path_scrub_map.json` links to a pinned digest.
- CENSUS documentation cites the PLOS Computational Biology S1 Appendix
  numbering.

### Gurobi licence (STRATA and CENSUS documentation)

The size-limited licence bundled with `gurobipy` 12.0.3, the version this
release pins (`gurobipy<13`), expired on 23 November 2026. The README, the
STRATA and CENSUS guides, the examples and the tutorials now say that every
step that calls Gurobi, the examples and tutorials on the E. coli core model
included, needs a Gurobi licence (a free academic or a commercial one). No
code or pin changes.

### STRATA (documentation and metadata since `v0.2.0`)

Tag `v0.2.0`, its record and the STRATA results are unchanged.

- The Zenodo record of `v0.2.0` is published. The README, CITATION.cff,
  `docs/strata/REPRODUCE.md`, `data/archive/README.md` and the STRATA data
  archive manifest name it by its registered title:
  *STRATA: explicit formulation and efficient solver model construction for genome-scale metabolic modelling (software and reproducibility materials)*.
- CITATION.cff and the README's STRATA "How to cite" part add the concept
  DOI 10.5281/zenodo.24800067 (all versions of the STRATA record) as a general
  link. The version-specific DOI 10.5281/zenodo.24800068 remains the citation of `v0.2.0`.
- Removed the wording that said the concept DOI would follow publication.
- `scripts/strata/fetch_data_archive.py` downloads files that a manifest marks
  as optional (`optional_files`) only with `--include NAME` or `--all`, takes
  the download URL of a file from the manifest's record block (`file_url`) and
  accepts a size next to each SHA-256 in `files`; STRATA's manifest has no
  optional files and names the same record, so its download is unchanged.

### Package and citation

- Package version 0.3.0 (`pyproject.toml`, `stoika.__version__`).
- CITATION.cff cites this release by the DOI of its record, 10.5281/zenodo.24893663,
  lists STRATA's release `v0.2.0` (version DOI 10.5281/zenodo.24800068 and concept DOI
  10.5281/zenodo.24800067) and both papers; the preferred citation stays the
  STRATA paper.

## 0.2.0 - 2026-12-03

First public release, with STRATA and CENSUS. Archived on Zenodo with the
STRATA paper's reproducibility materials:
STRATA: explicit formulation and efficient solver model construction for genome-scale metabolic modelling (software and reproducibility materials),
https://doi.org/10.5281/zenodo.24800068 (tag `v0.2.0`).

### STRATA

First STRATA content in stoika.

- The Python package is named `stoika` (it was developed as `pytfa_next`).
  Imports, entry points (`stoika-convert-thermodb`,
  `stoika-build-thermodb-from-equilibrator`, `stoika-annotate-model`) and
  environment variables (`STOIKA_*`) were renamed accordingly.
- STRATA engine: metabolic model, stored optimization problem and solver
  model as separate layers; FBA and TFA formulations; Gurobi and CPLEX
  adapters; variability analysis.
- `examples/strata/`: the examples cited by the paper, including Listing S1
  (`medium_bounds.py`).
- `tutorials/strata/`: five numbered tutorials on the E. coli core model, as
  jupytext sources and executed notebooks.
- `scripts/strata/`: one script per figure and table of the paper
  (`figures/`), the construction and solve benchmark (`benchmark/`) and the
  AGORA2 cohort harness (`cohort/`); `configs/strata/` holds the registries
  and policies they read. See `docs/strata/README.md`.
- `models/`: the E. coli core model and the three publication models
  (iJO1366, Yeast8.3.4 as curated for yETFL, Recon3D as curated for
  redHUMAN), each with its thermodynamic and compartment data
  (`models/README.md`, `NOTICE`). `data/media/`: media and the diet download
  manifest. `data/archive/`: download target of the Zenodo data archive.

### CENSUS

First CENSUS content in stoika, on the same engine.

- CENSUS: support families of a flux-analysis question with explicit
  coverage semantics (exact, bounded, unresolved), direct union queries and
  exact certificate checks; the activity certification and label provenance
  modules are in `stoika.analysis`, the scan-layout helpers in
  `stoika.utils.threads`.
- `examples/census/` and `tutorials/census/`: a direct union on the E. coli
  core model and three tutorials (support families and k*, coverage
  semantics, certificate checks).
- `scripts/census/`: one script per figure and scripted table of the paper
  (`figures/`) and the harnesses that produced the records (`method/`,
  `exact/`, `curation/` READMEs); `configs/census/` holds their configs. See
  `docs/census/README.md`, `docs/census/DATA.md` (data archive) and
  `docs/census/TOOLCHAIN.md` (exact toolchain).
- `models/`: iML1515 (E. coli), iJN1462 (P. putida) and iSO783
  (S. oneidensis), each with its thermodynamic and compartment data.
- Controlled FBA/TFA benchmark (Additional file 1, Section 11, Tables L-Q,
  Figs O and P): `scripts/census/benchmark/` (benchmark modules, campaign
  driver and supervisor, the declared sensitivity family, the analysis,
  table and figure scripts, the final diagnostic; guide in its README),
  `scripts/census/fba_tfa_benchmark/` (preparation-stage checks),
  `scripts/census/figures/figO_fba_tfa_benchmark.py` and
  `figP_fba_tfa_sensitivity.py`, and two test modules. Its record is a
  second CENSUS archive file, `census_fba_tfa_benchmark.tar.gz`
  (`docs/census/DATA.md`).
