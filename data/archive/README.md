# Data archive

This folder is the download target of the STRATA data archive: the data files
of the Zenodo record
*STRATA: explicit formulation and efficient solver model construction for genome-scale metabolic modelling (software and reproducibility materials)*, DOI
[10.5281/zenodo.24800068](https://doi.org/10.5281/zenodo.24800068) (https://zenodo.org/records/24800068). It is not tracked: only
this README is part of the repository.

```bash
python scripts/strata/fetch_data_archive.py --extract
```

downloads the 7 data files of that record (not its source archive,
`REPRODUCE.md` and `SHA256SUMS`), checks each against the SHA-256 in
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

| archive file | content | files | size (unpacked) | download |
|---|---|---|---|---|
| `strata_code_states.tar.gz` | the historical code states that produced the records: filtered source trees of e3db1c10 and 08e3c157, their change records, a per-file SHA-256 list of both commits and the verification scripts (unpacks to strata_code_states/; see its README.md) | 829 | 20.3 MB | 4.2 MB |
| `strata_cohort_models.tar.gz` | the AGORA2 originals, canonical models and acquisition records of the three cohort registries (data/cohort/{pilot,original,scale}/) and the three cohort model lists (configs/strata/cohort/{pilot,original,scale}/cohort_registry.json); the AGORA2 MIT licence notice (licences/strata_cohort_models/) | 950 | 241.5 MB | 69.2 MB |
| `strata_cohort_records.tar.gz` | the measurement records the cohort policy names (results/strata/) | 4 | 0.1 MB | 0.0 MB |
| `strata_figure_records.tar.gz` | the measurement records every figure and table script reads (results/strata/); third-party notices (licences/strata_figure_records/) | 1054 | 975.0 MB | 269.6 MB |
| `strata_supporting_records.tar.gz` | the six exported optimization problems (Table S2), the provenance, load samples and source snapshots of the two benchmark runs (including the e3db1c10 change record), the equality-check reports, the three cited independent-review records and the scrub map (results/strata/); the two iJO1366 thermodynamic databases the repository does not ship (data/equilibrator_thermo/iJO1366.json, results/strata/compact_fba_and_native_tfa/DB_AlbertyUpdate.json) and the third-party notices of the six exported problems (licences/strata_supporting_records/) | 84 | 66.3 MB | 6.6 MB |

Total: 1303.2 MB unpacked, 349.7 MB to download.
`docs/strata/README.md` lists, for every figure and table, the command and the
inputs it reads; `docs/strata/REPRODUCE.md` adds the code state that produced
each record set and the expected outputs.

**Published copies.** Some records named the absolute path of the authors'
working repository or the computer's host name; in the archive these strings
read `<pytfa_next>` and `<host>`, and two records that inventoried every file
of the working repository are redacted. The manifest gives the published
SHA-256 of these members, and `results/strata/path_scrub_map.json` (a member)
maps each one to the SHA-256 the other records pin. The figure library accepts
such a copy in place of the pinned file and prints one line when it does
(`scripts/strata/figures/_lib/frozen_policy.py`). In seven records the names
of other processes on the computer read `other-process-<n>`. One third-party
input of the physiology records, an article page whose licence does not allow
redistribution, is not in the archive; `path_scrub_map.json` lists it under
`withheld_members` and the figure library accepts it as withheld.

**Licences.** Each record archive that holds third-party material carries
`licences/<archive>/NOTICE.md` (unpacked below this folder). The 100 AGORA2
reconstructions of the cohort (Heinken A et al., Nat Biotechnol 41:1320-1331
(2023), doi:10.1038/s41587-022-01628-0) and the cohort records derived from
them are under the MIT License of the AGORA2 repository
(https://github.com/VirtualMetabolicHuman/AGORA2), whose README names
https://www.vmh.life/reconstructionDownload as the only distribution point of
the AGORA2 data. The files were downloaded from vmh.life: the pilot and scale
cohorts from the API export
`https://vmh.life/api/getMicrobeReconstructions?id=<organism>&version=agora2_2.01&format=sbml`,
the original cohort from the versioned MAT archives
`https://vmh.life/api/reconstructionFiles?download=AGORA2%2Fversion2.01%2Fmat_files%2Fzipped%2FAGORA2_annotatedMat_<range>.zip.zip`.
The licence notice, also in `licences/strata_cohort_models/LICENSE-AGORA2-MIT.txt`:

```text
MIT License

Copyright (c) 2022 VirtualMetabolicHuman

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

The six exported problems keep the terms of their source models (ETFL iJO1366
and redHUMAN Recon3D: Apache-2.0; yETFL and yeast-GEM: CC BY 4.0), and the
Schuetz et al. 2007 dataset keeps its CC BY-NC-ND 3.0 licence; see the
NOTICE files. The authors' own records and documentation are under CC BY 4.0,
as the Zenodo record states.

**Historical code states.** `strata_code_states.tar.gz` unpacks to
`strata_code_states/`: the filtered source trees of the two commits of the
authors' working repository that produced the records, the change records of
each measured state, a per-file SHA-256 list of both commits, and the scripts
that verify them. Its own `README.md` and `docs/strata/REPRODUCE.md` explain
what was withheld and how to check the rest.

**CENSUS.** The CENSUS data archive unpacks into this folder too
(`results/census/...`):

```bash
python scripts/strata/fetch_data_archive.py --chapter census --extract
```

It is a separate Zenodo record, that of CENSUS's release `v0.3.0`
(DOI 10.5281/zenodo.24893663, https://zenodo.org/records/24893663), with its own manifest,
`scripts/census/data_archive_manifest.json`; `docs/census/DATA.md` lists its
five archive files, says which of them the scripts read, what was changed for
publication and what is withheld (`docs/census/WITHHELD.md`).

## CENSUS

The CENSUS records unpack into the same folder (`results/census/...`). They
are in the Zenodo record of CENSUS's release `v0.3.0`,
*CENSUS: Identifying reactions across alternative minimal and near-minimal metabolic networks (software and reproducibility materials)*,
DOI [10.5281/zenodo.24893663](https://doi.org/10.5281/zenodo.24893663) (https://zenodo.org/records/24893663):

```bash
python scripts/strata/fetch_data_archive.py --chapter census --extract
```

downloads its data and support files; it leaves out the source archive,
`REPRODUCE.md` and `SHA256SUMS`, and downloads the proof archive
`census_proof_artifacts.tar.gz` only with `--include census_proof_artifacts.tar.gz`
or `--all`. Its manifest is `scripts/census/data_archive_manifest.json`; what
it holds, and the folder names the records use inside, are in
`docs/census/DATA.md`.
