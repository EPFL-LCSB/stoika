# CENSUS data archive

The CENSUS figure and table scripts read recorded results, which are not
tracked in this repository. They are in the CENSUS data archive on Zenodo
([Zenodo DOI pending]):

```bash
python scripts/strata/fetch_data_archive.py https://zenodo.org/records/<id> --extract --chapter census
```

downloads every archive file into `data/archive/`, checks it against the
SHA-256 in `scripts/census/data_archive_manifest.json`, unpacks it there and
checks every member against the size and SHA-256 the manifest lists.
`census_records.tar.gz` holds exactly the records the figure and table scripts
read (taken from their read logs) and the frozen curation-pilot protocol; the
harnesses regenerate everything else. `census_fba_tfa_benchmark.tar.gz` holds
the complete record of the controlled FBA/TFA benchmark
(`scripts/census/benchmark/README.md`) and the frozen inputs its manifest
hashes; its pilot, probe, smoke and test-run folders and the review records of
its reports are not part of it.

| archive file | content | files | size (unpacked) |
|---|---|---|---|
| `census_fba_tfa_benchmark.tar.gz` | the controlled FBA/TFA benchmark (Additional file 1, Section 11): protocol and specification, manifests, campaign plans and ledgers, every run's events, calls, witnesses, saved queries, CPC proofs and Ethos checker outputs, the analysis tables, reports and figures, the final diagnostic, the pinned Ethos and CPC signatures (proof_tools/), and the frozen inputs the benchmark manifest hashes | 2023 | 1753.7 MB |
| `census_records.tar.gz` | the measurement records every CENSUS figure and table script reads, and the frozen curation-pilot protocol (results/census/) | 65 | 24.7 MB |

## Folder names

The records were measured in the authors' working repository, where the
folders had dated names; the paths recorded inside the records use those
names. The scripts and this archive use the names on the left as folders.
Where code compares a name with the contents of a record (a phase name, a
campaign id, a key) it uses the recorded name on the right, and
`scripts/census/recorded_names.json` maps it to its folder.

| folder here | name inside the records |
|---|---|
| `results/census/ceiling_series/` | `ceiling_series_20261008` |
| `results/census/curation_pilot/` | `curation_pilot_20261103` |
| `results/census/exact_biology_reduced/` | `exact_biology_reduced_20261004b` |
| `results/census/exact_summary/` | `exact_publication_20261004b` |
| `results/census/fba_tfa_benchmark/` | `fba_tfa_benchmark_20261126` |
| `results/census/first_figures/` | `first_figures` |
| `results/census/genome_closure/` | `genome_closure_20261008` |
| `results/census/glcd_minimum/` | `glcd_minimum_20261008` |
| `results/census/maintenance_summary/` | `plos_publication_20261005` |
| `results/census/membership_baseline/` | `membership_baseline_20261008` |
| `results/census/method_pilot/` | `census_pilot_20260925` |
| `results/census/organism_prediction/` | `census_organism_o_20260928` |
| `results/census/organisms/` | `census_organisms_20260927` |
| `results/census/participation_followup/` | `publication_followup_20261004` |
| `results/census/participation_study/` | `publication_20261003` |
| `results/census/probe_transport/` | `probe_transport_20260914` |
| `results/census/scale_series/` | `census_scale_s_20260928b` |
| `results/census/slack_sweep/` | `census_slack_k_20260928` |
| `results/census/soundness_followup/` | `soundness_followup_20261008` |
| `results/census/soundness_replay/` | `soundness_replay_20260914` |
| `results/census/support_count/` | `support_count_20261008` |
| `results/census/union_direct/` | `union_direct_20260930` |
| `results/census/union_thermo/` | `union_thermo_20260930` |
| `results/census/validation_campaign/` | `validation_campaign_20261005` |
| `results/census/validation_summary/` | `validation_publication_20261005` |
