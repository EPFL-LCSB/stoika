# Reproducing the STRATA paper

Joly D, Hatzimanikatis V. *STRATA: explicit formulation and efficient solver
model construction for genome-scale metabolic modelling* (manuscript in
preparation; figure and table numbers below are those of that manuscript).

For every figure, table and quantitative statement this page gives the inputs
(data-archive members with their SHA-256), the code state that produced those
records, the command that redraws or recomputes the result from a clean
install of this release, and the expected output.

**Two kinds of code.** The measurements were taken with the authors' private
working repository at the historical code states listed below, not with this
release. This release redraws every figure and recomputes every scripted table
from the recorded measurements; it does not repeat the measurements. Its
measurement harnesses (`scripts/strata/benchmark/`, `scripts/strata/cohort/`)
are the code that took them, adapted to this repository's layout, so a re-run
produces new records, not the recorded ones. The historical code states are
deposited with the data archive (see "Historical code states").

**Release and record.** This page belongs to release `v0.2.0` of
https://github.com/EPFL-LCSB/stoika (2026-12-03). The release is published on
Zenodo as *STRATA: explicit formulation and efficient solver model construction
for genome-scale metabolic modelling (software and reproducibility materials)*,
version-specific DOI 10.5281/zenodo.24800068
(https://doi.org/10.5281/zenodo.24800068, record
https://zenodo.org/records/24800068), which the paper cites. The concept DOI
10.5281/zenodo.24800067 (https://doi.org/10.5281/zenodo.24800067) names all
versions of the record and resolves to the latest one. The software is under the Apache
License 2.0; the authors' records and documentation are under CC BY 4.0;
third-party files keep their own licences (`licences/<archive>/NOTICE.md`).

## 1. Setup

```bash
git clone --branch v0.2.0 https://github.com/EPFL-LCSB/stoika.git && cd stoika
python3.11 -m venv .venv && source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install ".[gurobi,plot]" -c constraints/strata-measured.txt \
    -c scripts/strata/figures/constraints.txt
python scripts/strata/fetch_data_archive.py --extract
python scripts/strata/fetch_data_archive.py --verify-only
```

Instead of the clone, the source archive of the record can be used: download
`stoika-v0.2.0-source.tar.gz`, then `tar -xzf stoika-v0.2.0-source.tar.gz && cd stoika-v0.2.0`
and continue with the second line. `fetch_data_archive.py` downloads the data
files of record 24800068 (`https://zenodo.org/records/24800068/files/<name>?download=1`)
into `data/archive/` and checks each against
`scripts/strata/data_archive_manifest.json`; it does not download the source
archive, `REPRODUCE.md` or `SHA256SUMS`, and stops without writing anything if
the record is not reachable. Files downloaded by hand into one folder are
checked with `sha256sum -c --ignore-missing SHA256SUMS` (it skips record files you did not download).

On Debian and Ubuntu, `python3.11 -m venv` needs the `python3.11-venv` package.

`--extract` also unpacks the archives into `data/archive/` and checks every member
against the size and SHA-256 in `scripts/strata/data_archive_manifest.json`;
`--verify-only` repeats that check; both exit with status 1 if a listed member
is missing or differs. The figure and table scripts never call a
solver and need no Gurobi licence. Figs S13, S14 and S16 also need librsvg and
Poppler (`pdftoppm`, `pdfimages`); Fig. 4 is drawn in Nimbus Sans
(`fonts-urw-base35` on Debian and Ubuntu), which this repository does not ship.
Products go to `figures/strata/paper/` (figures) and
`results/strata/paper_tables/` (tables) unless `--out-dir` names another
folder; `--reference <published image>` compares a product with a published
image and prints `identical`, `pixel-identical` or the number of differing
pixels.

Files of the Zenodo record (ten; `SHA256SUMS` lists the SHA-256 of the other
nine):

| file | SHA-256 |
|---|---|
| `strata_figure_records.tar.gz` | `76e4d178ec4a30e9fcd053e470fefb83de30748d078194f01c4b23df59bd6932` |
| `strata_cohort_records.tar.gz` | `0ae90f3aa0bece6d2be3710e9b4ebca18d2c943158421761dd75d9ea205a4d57` |
| `strata_cohort_models.tar.gz` | `68d93cecd00af20acb64cb9dcbbbee1c1a007437104a2f147c7a06374aeeafa7` |
| `strata_supporting_records.tar.gz` | `ef2356744be069951a0217de3f2564cbe09dac3d466d3f5171d4aa29ba6f39e6` |
| `strata_code_states.tar.gz` | `281bcb81ea6db0048eb1f8088f8c9bacfff8f0e4fbf2353176a368de701ed607` |
| `strata_records_manifest.json` | `8a0b8d4ea53665d3ad10e702244a9233101de83ef66b3378b9e7da31b2b20f4e` |
| `path_scrub_map.json` | `7abc04f2825b17177ddf581590837a50ef1b7ba0431c0a212311ea1bf526ab1a` |
| `stoika-v0.2.0-source.tar.gz` | source archive of tag `v0.2.0` (`git archive`); in `SHA256SUMS` |
| `REPRODUCE.md` | this page as of `v0.2.0`; in `SHA256SUMS` |
| `SHA256SUMS` | SHA-256 of the other nine files |

**Published copies.** 153 of the 2,092 record members differ from the files the
measurements wrote: 150 had the absolute path of the working repository or the
computer's host name replaced (`<pytfa_next>`, `<host>`); in seven
(`campaign_v4/samples.jsonl` and the six `bench_PUB_*_construction.json` of
`benchmark/construction`) the names of other processes on the computer were
replaced by neutral labels (`other-process-<n>`; CPU shares unchanged); and two
inventories of every file of the working repository were redacted
(`results/strata/cohort/cohort/config/pilot_policy.json`,
`results/strata/cohort/confirmation/confirm/analysis/analysis_manifest.json`).
`results/strata/path_scrub_map.json` (`7abc04f2825b17177ddf581590837a50ef1b7ba0431c0a212311ea1bf526ab1a`)
gives each one's original and published SHA-256; the figure scripts accept a
published copy in place of the file a record pins and print one line saying so.

**Licences of third-party material.** Each record archive has a
`licences/<archive>/NOTICE.md` (unpacked under `data/archive/licences/`): the
100 AGORA2 reconstructions and the cohort records derived from them are under
the AGORA2 MIT licence (copyright and permission notice in
`LICENSE-AGORA2-MIT.txt`); the six exported problems carry the terms of their
source models (ETFL iJO1366 and redHUMAN Recon3D: Apache-2.0; yETFL and
yeast-GEM: CC BY 4.0); the Schuetz et al. 2007 dataset
(`results/strata/edit_routes/published_inputs/schuetz_2007_experimental_fluxes.xls`
and its xlsx conversion) keeps its CC BY-NC-ND 3.0 licence. The Perrenoud and
Sauer 2005 article page that `run_physiology.py` parsed is copyright of its
publisher and is not deposited; the NOTICE gives its URL and recorded
SHA-256, and `path_scrub_map.json` lists it under `withheld_members`. The
producers of Figs S13, S14 and S16, which check every input of the physiology
records, accept it as withheld and print one line saying so. `strata_supporting_records` also holds two thermodynamic databases of
iJO1366 that the repository does not ship, each with a PROVENANCE file:
eQuilibrator's (`data/equilibrator_thermo/iJO1366.json`; the first-answer
harness, TFA level of `PUB_EC`) and ETFL's in this package's JSON form
(`results/strata/compact_fba_and_native_tfa/DB_AlbertyUpdate.json`; the TFA
problems of `PUB_EC` in `strata_measure_tfa_strata.py`, the variability
harness and `arch_registry.py`).

## 2. Code states of the records

Each state is a commit of the working repository plus at most one change
record (`strata_code_states.tar.gz`, `STATES.json`). Version labels are those
of the package in that tree.

| state | code | version | records (data-archive folder) |
|---|---|---|---|
| A | `e3db1c10` clean | 0.1.0a0 | exploratory cohort runs, not reported |
| B | `e3db1c10` + `patches/state_B_thermo_calculations.diff` (`8e4772d7115fb03d5c16c18406d20b9137d9ed9167fb56f61a67db354f715f94`) | 0.1.0a0 | `cohort/scaling` (historical strategy screen) |
| C | `e3db1c10` + `patches/state_C_0.1.0a0_changes.diff` (`87ea6e420c17d0f173b878f3935b5ebf8bc13c8336c2e8134101c70f54cbd691`) | 0.1.0a0 | `cohort/confirmation` (historical five-block confirmation) |
| D | `e3db1c10` + its local changes (`patches/e3db1c10_local_changes/src_dirty.diff`, `8ecdff56c44c539da1c7bacf559834fc8ffdfb07a321c8938e6413b41bdace43`; engine equal to `08e3c157`) | 0.1.0a2 | `benchmark/solve_and_extraction`, `cohort/query_budget`, `cohort` (four-strategy comparison), `figure_manifests/workload` |
| E | `08e3c157` clean | 0.1.0a2 | `benchmark/construction` (the reported construction times) |

`e3db1c10` = `e3db1c10670902f94e1a41e7386320d29aa7d4fe` (2026-09-23);
`08e3c157` = `08e3c15753d9ec898bb396939e70c43a14574a7f` (2026-11-09). B and C
carry the same version label but are different trees: the paper's "0.1.0a0"
for the screen means B and for the confirmation means C. "Not recorded" in the
tables below means that the records store no commit, engine hash or change
record; the most likely state is given where the dates allow it.

Both benchmark runs record Python 3.11.15, gurobipy 12.0.3, optlang 1.8.3,
NumPy 2.3.3 and SciPy 1.16.2 on a two-socket Xeon Gold 6254 machine (their
`PROVENANCE.json`); `constraints/strata-measured.txt` pins that stack, with
COBRApy 0.29.1, from the lock file of the authors' environment.

## 3. Figures

Every figure is redrawn from the archive by this release. The expected SHA-256
is that of the published image (the image in the Word file of the manuscript)
when the script runs with the pinned plotting releases; every row was checked
byte for byte, except Fig. 4, whose PNG differs from the published one only in
the PNG text chunk naming the matplotlib release (pixel-identical; with
matplotlib 3.10.8 it is byte-identical, `1ecbe42db55d38d106ca22be7c29c00303c66e59820d581828a2a12a96476638`).
Inputs are given in the archive's folder names below `data/archive/`; the
SHA-256 of every file in a folder is in the archive manifest.

| item | command | inputs | code state of the records | expected output (SHA-256) |
|---|---|---|---|---|
| Fig. 1 | `python scripts/strata/figures/fig1_workflow.py --data-root data/archive` | `results/strata/figure_manifests/workflow/` (1 file); `results/strata/figure_manifests/complete/` (1 file) | none (drawing; figure manifests only) | `fig1_workflow.png` `01babaa08eaf2687f18b25283a7069780bfc0911d4dc9e2a4507e0b82e017499` |
| Fig. 2 | `python scripts/strata/figures/fig2_construction.py --data-root data/archive` | `results/strata/benchmark/construction/` (45 files); `results/strata/figure_manifests/construction/` (4 files); `results/strata/figure_manifests/complete/` (1 file) | **E** | `fig2_construction.png` `752d81079791537c4db3f9a1087d1cd463029e1755cec059d1f0947023978102` |
| Fig. 3 | `python scripts/strata/figures/fig3_query_budget.py --data-root data/archive` | `results/strata/cohort/` (230 files) | **D** | `fig3_query_budget.png` `49c4bd87b8ff50972e2d5913f8b6c003573db54cb8799e2a2838f2cd1166182a` |
| Fig. 4 | `python scripts/strata/figures/fig4_editing_routes.py --data-root data/archive` | `results/strata/edit_routes/edit_routes/edit_routes_report.json` (`2cd6a5cf86125fefb011cb6841a4feb62c1ea115796c50c548c405ddc4ba4737`) | not recorded (producer SHA-256 recorded; most likely **D**) | `fig4_editing_routes.png` `4186e0a31fe157c365e20d5a84fe6f68ff6a006db69c6319be564e1c11a88fa9` |
| Fig. S1 | `python scripts/strata/figures/figS1_formulations.py --data-root data/archive` | `results/strata/benchmark/solve_and_extraction/` (43 files); `results/strata/figure_manifests/supplementary/` (1 file); `results/strata/cohort/confirmation/` (30 files); `results/strata/cohort/scaling/` (4 files); `results/strata/benchmark/publication_panel/` (632 files); `results/strata/yeast/membrane_policy/` (2 files); `results/strata/yeast/pka_replay/` (3 files) | **D** (solve and extraction); publication panel: see S3-S7 | `figS1_formulations.png` `3b1f79cb7dde95135d7ad75848715566a18ab849155d4a0714e7beeff22a9f9e` |
| Fig. S2 | `python scripts/strata/figures/figS2_screen.py --data-root data/archive` | `results/strata/benchmark/solve_and_extraction/` (43 files); `results/strata/figure_manifests/supplementary/` (1 file); `results/strata/cohort/confirmation/` (30 files); `results/strata/cohort/scaling/` (4 files); `results/strata/benchmark/publication_panel/` (632 files); `results/strata/yeast/membrane_policy/` (2 files); `results/strata/yeast/pka_replay/` (3 files) | **B** | `figS2_screen.png` `04517a66070977452cdf37ab7426860dbd3d9a124b39fba51f87e760039d8f92` |
| Fig. S3 | `python scripts/strata/figures/figS3_first_answer.py --data-root data/archive` | `results/strata/benchmark/publication_panel/raw_ladder/` (75 files); `results/strata/benchmark/solve_and_extraction/` (43 files); `results/strata/figure_manifests/supplementary/` (1 file); `results/strata/cohort/confirmation/` (30 files); `results/strata/cohort/scaling/` (4 files); `results/strata/benchmark/publication_panel/` (632 files); `results/strata/yeast/membrane_policy/` (2 files); `results/strata/yeast/pka_replay/` (3 files) | not recorded (written 2026-09-21..24, across 19 commits) | `figS3_first_answer.png` `329fd9816636054b28f840005bc4f29906b281aef8c0928cedaf0f58c26a3393` |
| Fig. S4 | `python scripts/strata/figures/figS4_next_answer.py --data-root data/archive` | `results/strata/benchmark/publication_panel/raw_fig2/` (175 files); `results/strata/benchmark/solve_and_extraction/` (43 files); `results/strata/figure_manifests/supplementary/` (1 file); `results/strata/cohort/confirmation/` (30 files); `results/strata/cohort/scaling/` (4 files); `results/strata/benchmark/publication_panel/` (632 files); `results/strata/yeast/membrane_policy/` (2 files); `results/strata/yeast/pka_replay/` (3 files) | not recorded (written 2026-09-23 after `e3db1c10`; most likely `e3db1c10`, local changes unknown) | `figS4_next_answer.png` `3805d3c6cf8895627ea3dca857557828700c5c03da7289b4d1759f31efd5957e` |
| Fig. S5 | `python scripts/strata/figures/figS5_variability.py --data-root data/archive` | `results/strata/benchmark/solve_and_extraction/` (43 files); `results/strata/figure_manifests/supplementary/` (1 file); `results/strata/cohort/confirmation/` (30 files); `results/strata/cohort/scaling/` (4 files); `results/strata/benchmark/publication_panel/` (632 files); `results/strata/yeast/membrane_policy/` (2 files); `results/strata/yeast/pka_replay/` (3 files) | not recorded (across 19 commits) | `figS5_variability.png` `5b1507b60aeb0053eef19b756bf3f7cc5706d9b421b4b3ce13aaf161308d28b2` |
| Fig. S6 | `python scripts/strata/figures/figS6_parallel.py --data-root data/archive` | `results/strata/benchmark/solve_and_extraction/` (43 files); `results/strata/figure_manifests/supplementary/` (1 file); `results/strata/cohort/confirmation/` (30 files); `results/strata/cohort/scaling/` (4 files); `results/strata/benchmark/publication_panel/` (632 files); `results/strata/yeast/membrane_policy/` (2 files); `results/strata/yeast/pka_replay/` (3 files) | not recorded (across 19 commits) | `figS6_parallel.png` `cf9dc23ed013d360c659ab88cb640379126f92942a00a6d24ef456e603f2ce89` |
| Fig. S7 | `python scripts/strata/figures/figS7_sequential.py --data-root data/archive` | `results/strata/benchmark/solve_and_extraction/` (43 files); `results/strata/figure_manifests/supplementary/` (1 file); `results/strata/cohort/confirmation/` (30 files); `results/strata/cohort/scaling/` (4 files); `results/strata/benchmark/publication_panel/` (632 files); `results/strata/yeast/membrane_policy/` (2 files); `results/strata/yeast/pka_replay/` (3 files) | not recorded (across 19 commits) | `figS7_sequential.png` `d9d6313975ae735698abe5f0b34f39779aad4c44b2670a0b6daa818636abe4e9` |
| Fig. S8 | `python scripts/strata/figures/figS8_yeast_interventions.py --data-root data/archive` | `results/strata/benchmark/solve_and_extraction/` (43 files); `results/strata/figure_manifests/editorial/` (1 file); `results/strata/figure_manifests/print/` (1 file); `results/strata/figure_manifests/supplementary/` (1 file); `results/strata/cohort/confirmation/` (30 files); `results/strata/cohort/scaling/` (4 files); `results/strata/benchmark/publication_panel/` (632 files); `results/strata/yeast/membrane_policy/` (2 files); `results/strata/yeast/pka_replay/` (3 files) | `e3db1c10` recorded for the membrane policy, local changes not recorded | `figS8_yeast_interventions.png` `d0e8a70c33a69b3bdb8047a20686ade526b63b12ba1d7a962223142a5f639dbb` |
| Fig. S9 | `python scripts/strata/figures/figS9_extensions.py --data-root data/archive` | `results/strata/benchmark/solve_and_extraction/` (43 files); `results/strata/figure_manifests/supplementary/` (1 file); `results/strata/cohort/confirmation/` (30 files); `results/strata/cohort/scaling/` (4 files); `results/strata/benchmark/publication_panel/` (632 files); `results/strata/yeast/membrane_policy/` (2 files); `results/strata/yeast/pka_replay/` (3 files) | not recorded (across 19 commits) | `figS9_extensions.png` `399fb710dd0f8dd424fbc1a65a6052e15a7b3e489e9a3b72af6dcfa0c340c14e` |
| Fig. S10 | `python scripts/strata/figures/figS10_yeast_audit.py --data-root data/archive` | `results/strata/benchmark/solve_and_extraction/` (43 files); `results/strata/figure_manifests/editorial/` (1 file); `results/strata/figure_manifests/print/` (1 file); `results/strata/figure_manifests/supplementary/` (1 file); `results/strata/cohort/confirmation/` (30 files); `results/strata/cohort/scaling/` (4 files); `results/strata/benchmark/publication_panel/` (632 files); `results/strata/yeast/membrane_policy/` (2 files); `results/strata/yeast/pka_replay/` (3 files) | `e3db1c10` recorded for the membrane policy, local changes not recorded | `figS10_yeast_audit.png` `660ed05a6a8007a6ec2b477c6f41ec3de9f8c8800c5343c614ee800a85aaa2c9` |
| Fig. S11 | `python scripts/strata/figures/figS11_direct_controls.py --data-root data/archive` | `results/strata/benchmark/solve_and_extraction/` (43 files); `results/strata/benchmark/construction/` (45 files); `results/strata/figure_manifests/construction/` (4 files) | A-B: **E**; C-D: **D** | `figS11_direct_controls.png` `17864306f17fffc0bbb153fa6f219c1256b5bc79701bf35d2be36359bf0fb3f2` |
| Fig. S12 | `python scripts/strata/figures/figS12_architecture.py --data-root data/archive` | `results/strata/benchmark/solve_and_extraction/` (43 files); `results/strata/figure_manifests/editorial/` (1 file); `results/strata/figure_manifests/print/` (1 file); `results/strata/figure_manifests/supplementary/` (1 file); `results/strata/figure_manifests/workload/` (1 file); `results/strata/cohort/confirmation/` (30 files); `results/strata/cohort/query_budget/` (103 files); `results/strata/cohort/scaling/` (4 files); `results/strata/benchmark/publication_panel/` (632 files); `results/strata/yeast/membrane_policy/` (2 files); `results/strata/yeast/pka_replay/` (3 files) | **D** | `figS12_architecture.png` `b1f8863313bc4c15a30b7e8b9c3e15c5770739c3ffe014c05def13b8bc361731` |
| Fig. S13 | `python scripts/strata/figures/figS13_guardrails.py --data-root data/archive` | `results/strata/cohort/confirmation/` (30 files); `results/strata/figure_manifests/complete/` (1 file); `results/strata/cohort/` (230 files); `results/strata/guardrails/` (3 files); `results/strata/edit_routes/` (29 files); `models/e_coli/e_coli_core/model.json` (shipped) | not recorded | `figS13_guardrails.png` `d7fa6af554b10b946ba20d92a3dd539fdcc6f2502d5d61ddd7d557a61e8dad3a` |
| Fig. S14 | `python scripts/strata/figures/figS14_PPP_projection.py --data-root data/archive` | `results/strata/cohort/confirmation/` (30 files); `results/strata/figure_manifests/complete/` (1 file); `results/strata/cohort/` (230 files); `results/strata/guardrails/` (3 files); `results/strata/edit_routes/` (29 files); `models/e_coli/e_coli_core/model.json` (shipped) | not recorded (most likely **D**) | `figS14_PPP_projection.png` `c8c9eb841d6c1886669397301a092e3df6c39ec8aa35e28bf453725d83674f36` |
| Fig. S15 | `python scripts/strata/figures/figS15_historical_cohort.py --data-root data/archive` | `results/strata/cohort/confirmation/` (30 files); `results/strata/cohort/` (230 files); `results/strata/guardrails/` (3 files); `results/strata/edit_routes/` (29 files) | **C** | `figS15_historical_cohort.png` `9b574afa3f807da55528e544e342dd4ff366fe4377ca449631cdbe7f146dc81c` |
| Fig. S16 | `python scripts/strata/figures/figS16_historical_query_budget.py --data-root data/archive` | `results/strata/cohort/confirmation/` (30 files); `results/strata/figure_manifests/complete/` (1 file); `results/strata/cohort/` (230 files); `results/strata/guardrails/` (3 files); `results/strata/edit_routes/` (29 files); `models/e_coli/e_coli_core/model.json` (shipped) | **D** | `figS16_historical_query_budget.png` `e40e27532fbb44110140dcf44b4e31d4649629c85925887c3a70e6e042ff6f9b` |
| Fig. S17 | `python scripts/strata/figures/figS17_respiratory.py --data-root data/archive` | `results/strata/cohort/` (230 files); `models/e_coli/e_coli_core/model.json` (shipped) | not recorded (most likely **D**) | `figS17_respiratory.png` `0c401c47a0bb1bab5976f34ac8c29756deb9f147b2d60af848ca567c0f858dec` |
| Fig. S18 | `python scripts/strata/figures/figS18_cohort_design.py --data-root data/archive` | `results/strata/cohort/` (230 files) | **D** | `figS18_cohort_design.png` `54a2e6759036ecc49ef24d9f8f3e6a85e4bd2a7120713c204cf98ebaad96f17b` |
| Fig. S19 | `python scripts/strata/figures/figS19_cohort.py --data-root data/archive` | `results/strata/cohort/` (230 files) | **D** | `figS19_cohort.png` `c447530a8f79ed15e136a6830edd991669a9b7ab5e96255342d569634b93818e` |

## 4. Tables

| item | command | inputs | code state | expected output |
|---|---|---|---|---|
| Table 1; Tables S4, S5, S11, S12 | `python scripts/strata/figures/table1_cohort.py --data-root data/archive` | `results/strata/cohort/` (230 files; `cohort/confirm/summary.json` `fad8a08d6ae2e830a652ab75a7bb22cc027713eb0acc1984ac41aa17f81f6329`, `numeric_payload.json` `d2e89f1426332b791e465a06e6aa9b91750112729488bf1dcc5e0ee42a9f4837`) | Table 1, S5: **D**; S4: **B**; S12: **C**; S11: **D** | `table1_cohort_numeric_payload.json` (values; cells compared with the Word tables) |
| Table S2 | `python scripts/strata/figures/tableS2_exported_problems.py --data-root data/archive` | `results/strata/benchmark/construction/registry_{PUB_EC,PUB_SC,PUB_HS}{_lp,}.json` (the six exported problems) and `registry_copies.sha256.v1` (`0efb94cc22f44bb28287e97661fa8ad3bd3dbe324afef09e83d359b9530e7c6d`; `sha256sum -c` checks the six) | **E** | `TableS2_exported_problems.tsv`, `.json`: the rows of Table S2 |
| Tables S7-S9 | `python scripts/strata/figures/tableS7_S9_workflow.py --data-root data/archive` | `results/strata/benchmark/publication_panel/` (632 files), `results/strata/benchmark/solve_and_extraction/`, `results/strata/figure_manifests/supplementary/` | not recorded (S8: see S2.5 below) | `tableS7_S9_figure_manifest.json` |
| Tables S10, S15 | `python scripts/strata/figures/tableS10_S15_construction.py --data-root data/archive` | `results/strata/benchmark/construction/bench_*_construction.json` (6 files), `results/strata/figure_manifests/construction/` | **E** | `tableS10_S15_construction_values.json` |
| Tables S1, S3, S6 | not scripted in this release | S1: solver-model dimensions from the benchmark records; S3: solver settings collated from the campaigns' settings; S6: Gurobi parameter access routes (`results/strata/benchmark/publication_panel/solver_config_reachability.json`, `3d4bb3ca6e0f549dc9f0a77043d9e0b3d4c83489d30cb99e4faef6559028ef48`) | not recorded | - |
| Tables S13, S14, S16 | descriptive | S14: `models/*/PROVENANCE.json` (shipped) | - | - |
| Listing S1 | `python examples/strata/medium_bounds.py` | `models/e_coli/e_coli_core/model.json` (shipped) | this release (needs Gurobi; the size-limited licence suffices) | growth 0.369765 h^-1, acetate secretion 2 |

## 5. Quantitative statements

| statement (where) | inputs | code state | how to check |
|---|---|---|---|
| Joint construction 4.4-8.7x faster for FBA and 10.9-27.7x for TFA; savings 0.194-1.89 s and 2.58-33.68 s; Recon3D TFA 1.26 vs 34.94 s (abstract, Section 3.1, Fig. 2, Fig. S11 A-B, Tables S10, S15) | `results/strata/benchmark/construction/bench_*_construction.json` (6 files; e.g. Recon3D MILP `de5e1c235aba81b07dec3d21cfde24ba8956a91b1bd2a183739818a1f14f61aa`, a published copy; `path_scrub_map.json` gives the recorded file's SHA-256), `PROVENANCE.json` (`22ce43e585a02fdf22d5222a7b2e8b6955e1b83cbe68f9c7b0454635dc7c6101`, empty source and harness diffs) | **E** | Tables S10, S15 row above |
| Machine load during the construction re-run: below 0.5 for ten minutes before launch, peak 1.69 (Section S1.2) | `results/strata/benchmark/construction/campaign_v4/samples.jsonl` (`2f8bfc84f96ca5601a2f167a2c0ff6a80a9484fe49c00ebc50d51154503a74a6`) | **E** | 1-min load (`load1`) of the samples before and after the first cell's start |
| Solve-loop and extraction ratios, extraction 1.72-2.06x (Fig. S11 C-D, Section S1) | `results/strata/benchmark/solve_and_extraction/construction_summary.json` (`13a078c3e7e8dae9f5a9ee310223f1515ebf3c0aba7238d22cb7bcc645868beb`), `bench_PUB_*.json` | **D** | `python scripts/strata/figures/supp_extraction_ratio.py --data-root data/archive` (`extraction_ratio.json`) |
| Every route builds the same problem: zero differences for all six problems (Section S1) | `results/strata/benchmark/solve_and_extraction/gate_PUB_*.json` (6 files) | **D** | each report's verdict; re-run with `scripts/strata/benchmark/arch_gate.py` |
| Comparison with the pre-release engine (factors 0.67-1.41 and 0.59-0.99; 3.6-33.2) (Sections 2.3, S1.2) | the pre-release campaign (recorded as `arch_iso_v1`) is not in the archive | heads `913e223c`, `2102500d` recorded in some of its records; local changes not recorded | not reproducible from the deposit |
| Cohort: 48 runs; 298, 613, 1,784 and 5,131 LPs; 93,912 fluxes compared, largest difference 3.68e-10; medians 26.95-90.19 s vs 35.67-153.04 s; 24.5-42.2 %; 6.4-11.4 % (abstract, Section 3.2, Fig. 3, Table 1, Figs S18, S19) | `results/strata/cohort/cohort/confirm/summary.json` (`fad8a08d6ae2e830a652ab75a7bb22cc027713eb0acc1984ac41aa17f81f6329`), `cohort/config/pilot_policy.json` (published copy `9f23fbbeb515c3f9ee9fbd9c616fcc78d94977cc80861d8f94d4b980fb097058`, records pin `b691d5d1…`) | **D** | Table 1 row above |
| Historical screen and five-block confirmation (Fig. S2, Fig. S15, Tables S4, S5, S12; "0.1.0a0") | `results/strata/cohort/scaling/` (4 files), `results/strata/cohort/confirmation/` (30 files) | screen **B**, confirmation **C** | Figs S2, S15; Table 1 row |
| Historical requested-count study, 11.05-66.08 s (Fig. S16, Table S11; "0.1.0a2") | `results/strata/cohort/query_budget/` (103 files) | **D** | Fig. S16; Table 1 row |
| First answer (Section S2.4, Fig. S3, Table S7) | `results/strata/benchmark/publication_panel/raw_ladder/` (75 files) | not recorded (written after `e3db1c10`; most likely `e3db1c10`, local changes unknown) | Fig. S3; Tables S7-S9 row |
| Next answer: 29-44 ms and 32-43 ms persistent; rebuild 1.27-1.43 s and 0.116-0.226 s; Recon3D 0.589 vs 0.805 s (Section S2.5, Fig. S4, Table S8) | `results/strata/benchmark/publication_panel/raw_fig2/` (175 files) | not recorded (written 2026-09-23 after `e3db1c10`; most likely `e3db1c10`, local changes unknown) | Fig. S4; Tables S7-S9 row |
| "All 100 next-answer measurements returned an optimal solution; the largest objective difference between persistent and rebuild paths was 1.16 × 10^-7" (Section S2.5) | as above | as above | the command below: `{"next_answer": 100, "optimal": 100, "max_persistent_vs_rebuild": 1.1617310194389496e-07}` |
| Variability analysis 1.30-1.34x; 2.6-8.1x; 5,166 to 2,338 endpoint solves (Section 4, Figs S5, S6, Tables S7, S9) | `results/strata/benchmark/publication_panel/raw_variability/`, `raw_parallel/` | not recorded (across 19 commits) | Figs S5, S6; Tables S7-S9 row |
| PGI restored at 0.873922 h^-1; seven solves; settings-mismatch check; largest error 3.70e-13 (Section 3.3, Fig. 4, Section S1.9) | `results/strata/edit_routes/edit_routes/edit_routes_report.json` (`2cd6a5cf86125fefb011cb6841a4feb62c1ea115796c50c548c405ddc4ba4737`); independent review `results/strata/edit_routes/edit_routes_independent_review.json` (`56c156afb5318bdd8cfaef000a01a2338fa42b0b2d23f27d07036bae1a9bab01`) | not recorded (most likely **D**) | Fig. 4: the script checks the drawn values against the report before drawing |
| PPP-entry interval, 0.586278 h^-1 (Fig. S14, Section S1.10) | `results/strata/edit_routes/physiology/physiology_report.json` (`f16e3fccf52335c444bbb2833b9f419babc28ae5f2032d5e2daf0bf1b67ae3d3`); review `results/strata/edit_routes/physiology_independent_review.json` (`e2598f20288f685633db6d5d590740c6a375b4f7608c9d0f3f966c9b04dfdf92`) | not recorded (most likely **D**) | Fig. S14 |
| Respiratory-capacity constraint (Fig. S17, Section S1.11) | `results/strata/cohort/respiratory/respiratory_report.json` (`fe6ec872300d2c2809170778910f7c9d846044980af23db01d7070a69e992482`); review `results/strata/cohort/respiratory_independent_review.json` (`5e220bbd6fc5e4585556e6e0fdef0cdb93957ea2832bb6a86b64c2293d35467c`) | not recorded (most likely **D**) | Fig. S17 |
| Yeast thermodynamic preparation: 3,171 to 1,879 rows; 1,226 of 3,182; 21.486 kJ/mol (Figs S8, S10) | `results/strata/yeast/membrane_policy/`, `results/strata/yeast/pka_replay/` | `e3db1c10` recorded for the membrane policy; local changes not recorded | Figs S8, S10 |
| Medium example, growth 0.369765 h^-1 (Section 2.1, Listing S1) | shipped model | this release | Listing S1 row |

The S2.5 count (paper arms COBRApy and STRATA split; every bound and objective
change, persistent and rebuild, five repetitions; the 20 Recon3D bound records
are `absent_operation` placeholders, because Recon3D has no bound
intervention; the 30 base solves are not next answers):

```bash
cd data/archive/results/strata/benchmark/publication_panel/raw_fig2
jq -s '[.[] | select((.arm=="cobra" or .arm=="strata_compact") and .error==null
                     and (.op|test("_(persistent|rebuild)$")))]
  | {next_answer: length,
     optimal: (map(select(.evidence.status_code==2 and .evidence.accepted_optimal)) | length),
     max_persistent_vs_rebuild: (group_by([.arm, .case, (.op|sub("_(persistent|rebuild)$";"")), .block])
       | map(select(length==2) | (.[0].evidence.objective - .[1].evidence.objective)
             | if . < 0 then -. else . end) | max)}' *.json
```

## 6. Re-running the measurements

These commands write new records under `results/strata/` with the code of
this release; the figure scripts read them with `--data-root .`. They need
Gurobi with a full licence and
`python -m pip install ".[gurobi,sbml,scripts]" -c constraints/strata-measured.txt`.
pyTFA 0.9.4 (the pyTFA comparator arms) is installed in a separate, last
step, because pip 24.1 and later refuse its package metadata:

```bash
python -m pip install "pip<24.1"
python -m pip install ".[pytfa-comparator]" -c constraints/strata-measured.txt
```

Keep pip 24.0 in that environment (a newer pip's `pip check` reports that it
cannot parse pyTFA's metadata).

The harnesses read iJO1366's two thermodynamic databases from the supporting
records archive (section 1) under `data/archive/`
(`data/equilibrator_thermo/iJO1366.json`,
`results/strata/compact_fba_and_native_tfa/DB_AlbertyUpdate.json`). `run_physiology.py` also needs the Perrenoud and Sauer
2005 article page, which is not deposited (save it at the path its NOTICE
gives).

**A re-run measures this release's problems.** From the same input database
(`data/equilibrator_thermo/iJO1366.json`), this release's engine builds a
smaller eQuilibrator TFA problem for `PUB_EC` than the engine of states D and
E: the first-answer `strata_tfba` problem has 17,102 rows, 3,709 of them Gibbs
rows, and 50,010 nonzeros, against 20,144 rows, 4,733 Gibbs rows and 130,513
nonzeros in the records; the eQuilibrator arm of `strata_measure_tfa_strata.py`
has 1,280 Gibbs rows against 1,652. The optimal objective agrees to 7.5e-14. A
re-run of Fig. S3 or Table S7 with this release therefore times a different
problem from the archived records. The `source_etfl_alberty` arm of
`strata_measure_tfa_strata.py` ends in `CompartmentPotentialError`, as it does
in the archived `matched_strata` records. `strata_measure_first_answer.py` and
`strata_measure_tfa_strata.py` book their calls in the ledger the drivers use
(`--ledger fig123`, the default); `--ledger phase` names the closed
publication-panel ledger and fails without that phase's clock file.

| records | command | settings |
|---|---|---|
| `benchmark/construction` (Fig. 2, Tables S2, S10, S15) | `python scripts/strata/benchmark/arch_campaign.py` | `scripts/strata/benchmark/README.md` |
| `benchmark/solve_and_extraction` (Fig. S11 C-D, extraction ratio) | `scripts/strata/benchmark/arch_registry.py <case> <lp\|milp>` for each problem first (writes the registry the gate reads), then `arch_gate.py`, `arch_bench.py` | `scripts/strata/benchmark/README.md` |
| `edit_routes/edit_routes` (Fig. 4) | `python scripts/strata/benchmark/run_edit_routes.py` | defaults |
| `benchmark/publication_panel/raw_ladder`, `raw_fig2`, `raw_variability`, `raw_parallel`, `raw_dynamic` (Figs S3-S7, Tables S7-S9, S2.5) | `scripts/strata/benchmark/strata_run_ladder.py`, `strata_run_next_answer.py`, `strata_run_variability.py`, `strata_run_parallel.py`, `strata_run_dynamic.py` | `scripts/strata/benchmark/README.md` |
| `cohort`, `cohort/query_budget` (Fig. 3, Table 1, Figs S16, S18, S19) | `python scripts/strata/cohort/run_cohort.py` | `scripts/strata/cohort/README.md` |
| `edit_routes/physiology`, `cohort/respiratory` (Figs S14, S17) | `scripts/strata/cohort/run_physiology.py`, `run_respiratory.py` | `scripts/strata/cohort/README.md` |

The six exported problems (Table S2) are written by
`scripts/strata/benchmark/arch_registry.py`. The harnesses of the yeast and
guardrail studies (Figs S8, S10, S13) and of the extension panel (Fig. S9) are
not part of this release.

## 7. Historical code states

`strata_code_states.tar.gz` unpacks to `strata_code_states/`:

| path | content |
|---|---|
| `e3db1c10/tree/`, `08e3c157/tree/` | the two commits, filtered (below) |
| `<commit>/FILE_LIST_SHA256.tsv` | every file of the commit: path, original SHA-256, deposited SHA-256 or `withheld`, and the reason |
| `patches/` | the change records of states B, C and D (with D's three untracked files) and the two benchmark runs' snapshot manifests |
| `STATES.json` | states A-E: base commit, change record, recorded hashes, version label, result folders |
| `check_comment_only_edits.py` | proves that the 20 edited files of each tree differ from the originals only in comments and docstrings |
| `verify_code_states.py` | checks every deposited file against the lists and the change records against the recorded hashes; `--apply` rebuilds state D and compares it with `08e3c157` |

**What was withheld, and why.** The trees keep what STRATA runs and measures:
the engine (`src/pytfa_next/`), `scripts/strata/` and `configs/strata/`, the
STRATA tests, the packaging files and the licence. Withheld: the files of a
confidential collaboration (its workflow folders, their tests and every path
named after it; their rows give the file's SHA-256 and the
SHA-256 of the path instead of the path; one unpublished workflow is listed the
same way), the other chapters and projects of
the working repository (except 16 modules the deposited engine imports, which
are deposited unchanged), manuscripts, notebooks, data, results and
documentation. In 20 shared files per tree, the comment and docstring lines
that this release rewords (task identifiers and model file names of the
collaboration, references to working notes, a few words) carry this release's
wording; no code line changed (`comment_only_edits.json`). Five frozen cohort
policies at `08e3c157` inventoried files of the collaboration and are
deposited as redactions (`pilot_policy.redacted.json`, same rule as above).

**How to verify.**

```bash
cd data/archive/strata_code_states
python verify_code_states.py --apply        # needs git (git apply only)
python check_comment_only_edits.py
```

The records also store `engine_source_tree_sha256`, a digest over every
engine file on disk. Withheld files enter it, so it cannot be recomputed from
the deposit; the authors recomputed it from the working repository for all
five states and obtained every recorded value (`STATES.json`).

## 8. Paths named in the supplement

The supplement names files by the working repository's layout. In this
release and in the data archive they are:

| supplement | here |
|---|---|
| `run_edit_routes.py` in `scripts/strata/` + `pi_revision_v9/` | `scripts/strata/benchmark/run_edit_routes.py` |
| `run_physiology.py` in `scripts/strata/` + `pi_revision_v9/` | `scripts/strata/cohort/run_physiology.py` |
| records under `results/strata/` + `pi_revision_v9/` | `results/strata/edit_routes/` |
| records under `results/strata/` + `pi_revision_v10/` | `results/strata/cohort/` |
| `models/e_coli/e_coli_core/model.json` | `models/e_coli/e_coli_core/model.json` |
| the `e3db1c10` change record "retained with the benchmark data" | `results/strata/benchmark/solve_and_extraction/source_snapshot/src_dirty.diff` (`8ecdff56c44c539da1c7bacf559834fc8ffdfb07a321c8938e6413b41bdace43`) and `strata_code_states/patches/e3db1c10_local_changes/` |

Every other recorded folder name is mapped in
`scripts/strata/figures/_lib/recorded_paths.json`.
