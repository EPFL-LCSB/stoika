# Changelog

All notable changes to stoika are documented in this file.

## Unreleased

Post-release notes: documentation and metadata only. The package version
stays 0.2.0 and tag `v0.2.0` is unchanged.

- The Zenodo record of `v0.2.0` is published. The README, CITATION.cff,
  `docs/strata/REPRODUCE.md`, `data/archive/README.md` and the STRATA data
  archive manifest name it by its registered title:
  *STRATA: explicit formulation and efficient solver model construction for genome-scale metabolic modelling (software and reproducibility materials)*.
- CITATION.cff and the README's STRATA "How to cite" part add the concept
  DOI 10.5281/zenodo.24800067 (all versions) as a general link. The
  version-specific DOI 10.5281/zenodo.24800068 remains the citation of this release.
- Removed the wording that said the concept DOI would follow publication.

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
