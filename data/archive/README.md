# Data archive

This folder is the download target of the STRATA data archive on Zenodo
([Zenodo DOI pending]). It is not tracked: only
this README is part of the repository.

```bash
python scripts/strata/fetch_data_archive.py https://zenodo.org/records/<id> --extract
```

downloads every archive file, checks it against the SHA-256 in
`scripts/strata/data_archive_manifest.json` and unpacks it here. The
manifest also lists every member file with its size and SHA-256, and the
script checks the unpacked members against it. Paths inside the archive are
repository-relative (`results/strata/...`, `data/cohort/...`,
`configs/strata/cohort/{pilot,original,scale}/cohort_registry.json`) and unpack
below this folder. The paths recorded inside the measurement records (their
inputs, outputs and producers) refer to the original working layout, in which
these folders had other names; `scripts/strata/figures/_lib/recorded_paths.json`
maps each of them to its name here. The figure and table scripts read it by default (`--data-root`), and
the cohort harness reads the cohort models, the three cohort model lists and
the records the cohort policy names here.

| archive file | content | files | size (unpacked) |
|---|---|---|---|
| `strata_cohort_models.tar.gz` | the AGORA2 originals, canonical models and acquisition records of the three cohort registries (data/cohort/{pilot,original,scale}/) and the three cohort model lists (configs/strata/cohort/{pilot,original,scale}/cohort_registry.json) | 948 | 241.5 MB |
| `strata_cohort_records.tar.gz` | the measurement records the cohort policy names (results/strata/) | 4 | 0.1 MB |
| `strata_figure_records.tar.gz` | the measurement records every figure and table script reads (results/strata/) | 1053 | 975.5 MB |

Total: 1217.1 MB unpacked. `docs/strata/README.md` lists, for every
figure and table, the command and the inputs it reads.

## CENSUS

The CENSUS records unpack into the same folder (`results/census/...`):

```bash
python scripts/strata/fetch_data_archive.py https://zenodo.org/records/<id> --extract --chapter census
```

Its manifest is `scripts/census/data_archive_manifest.json`; what it holds,
and the folder names the records use inside, are in `docs/census/DATA.md`.
