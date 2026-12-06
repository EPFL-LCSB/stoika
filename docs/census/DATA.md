# CENSUS data archive

The CENSUS figure and table scripts read recorded results, which are not
tracked in this repository. They are in the CENSUS data archive, the Zenodo
record of release `v0.3.0`:
*CENSUS: Identifying reactions across alternative minimal and near-minimal metabolic networks (software and reproducibility materials)*,
DOI [10.5281/zenodo.24893663](https://doi.org/10.5281/zenodo.24893663) (https://zenodo.org/records/24893663). The record holds
15 files: the 5 archives below and, under "Other files of the
record", 7 further data and support files and the 3 files that are not data
(the source archive of the tag, `REPRODUCE.md` and `SHA256SUMS`).

```bash
python scripts/strata/fetch_data_archive.py --chapter census --extract
```

downloads the data and support files into `data/archive/` from
`https://zenodo.org/records/24893663/files/<name>?download=1`, checks each against the size and SHA-256 in
`scripts/census/data_archive_manifest.json`, unpacks the archives there and
checks every member listed in the manifest against its size and SHA-256. `census_proof_artifacts.tar.gz` (6.8 GB of saved SMT-LIB queries, CPC proofs, Ethos outputs and VIPR certificates of the supporting records; no figure or table script reads it) is downloaded only when asked for, with `--include census_proof_artifacts.tar.gz` or `--all`.
It stops without writing anything if the record cannot be reached.

## Which archive files you need

| archive file | content | members | unpacked | download | SHA-256 |
|---|---|---|---|---|---|
| `census_fba_tfa_benchmark.tar.gz` | the controlled FBA/TFA benchmark (S1 Appendix, Section 6): protocol and specification, manifests, campaign plans and ledgers, every run's events, calls, witnesses, saved queries, CPC proofs and Ethos checker outputs, the analysis tables, reports and figures, the final diagnostic, the erratum of 4 December 2026 (final/ERRATUM_20261204.md) with final/october_exact_exclusions.json, the pinned Ethos and CPC signatures (proof_tools/), and the frozen inputs the benchmark manifest hashes | 2,032 | 1,756.0 MB | 187.5 MB | `95065c379ba2421c…` |
| `census_proof_artifacts.tar.gz` | the saved SMT-LIB queries, cvc5 CPC proofs, Ethos outputs and SCIP VIPR certificates of the phases in census_supporting_records.tar.gz (4.88 GB of it are the 41 compressed VIPR certificates of S1 Appendix Section 5.10) | 10,142 | 18,161.3 MB | 6,828.7 MB | `33fac7cc2d97efe7…` |
| `census_records.tar.gz` | the measurement records every CENSUS figure and table script reads, and the frozen curation-pilot protocol (results/census/) | 67 | 29.7 MB | 3.9 MB | `a062711b62d58fdf…` |
| `census_supporting_records.tar.gz` | the records behind Tables 1 and 2 of the article and S1 Appendix Sections 2, 3.12-3.13, 4, 5 and 7-10 that no figure script reads: protocols, configurations, summaries, ledgers, witnesses, settings and costs of every study phase (results/census/); their bulk proof files are in census_proof_artifacts.tar.gz; and models/e_coli/iML1515_split.xml, the SBML file of the S1 Appendix Section 5.4 cross-check (BiGG licence) | 32,766 | 3,484.8 MB | 1,593.9 MB | `31ca8cb41c0403db…` |
| `census_validation_and_audit.tar.gz` | the October 2026 targeted exact queries behind the Table N dagger cells and S1 Appendix Sections 6.3 and 10.11 (results/census/validation_targeted/: saved queries, SMT files, CPC proofs, Ethos logs, protocol, proof_tools/ with the Ethos and cvc5 licences), the proof-verification logs of results/census/validation_summary/release/, and the S1 Appendix Section 5.9 reanalysis record (results/census/numerical_reliability/) with those of its 392 inputs that the other archives do not hold | 751 | 316.0 MB | 149.7 MB | `f1a16ed69d58cad8…` |

The figure and table scripts, the S1 Appendix Section 5.9 reanalysis, the
benchmark analysis and the Table N proof re-checks read only
`census_fba_tfa_benchmark.tar.gz`, `census_records.tar.gz`, `census_validation_and_audit.tar.gz` (about 2.1 GB unpacked). To fetch only
those, download them from the record into `data/archive/`, compare each with
the SHA-256 above (or `sha256sum -c` with the record's `SHA256SUMS`), unpack
them there with `tar -xzf <file> -C data/archive` and run

```bash
python scripts/strata/fetch_data_archive.py --chapter census --verify-only
```

which checks the 2,850 members of those three
archives that the manifest lists. The members of all five archives
(45,758) are listed, with size, SHA-256 and recorded path,
in `census_records_manifest.json` (SHA-256
`8ad5d5ed661f3157…`), a file of the record. Checking
against it needs all five archives unpacked in `data/archive/` (the members of
an archive that is not unpacked are reported missing):

```bash
python scripts/strata/fetch_data_archive.py --chapter census --verify-only --manifest data/archive/census_records_manifest.json
```

`docs/census/REPRODUCE.md` says which archive member each claim of the paper
rests on.

## Other files of the record

| file | role | size | SHA-256 |
|---|---|---|---|
| `census_fba_tfa_benchmark.NOTICE.md` | licence and attribution notice of census_fba_tfa_benchmark.tar.gz (also packed inside it) | 4,767 B | `8718eff503f2ee2b…` |
| `census_proof_artifacts.NOTICE.md` | licence and attribution notice of census_proof_artifacts.tar.gz (also packed inside it) | 6,001 B | `bad848c5a708f8a5…` |
| `census_records.NOTICE.md` | licence and attribution notice of census_records.tar.gz (also packed inside it) | 5,795 B | `723063ee7a9dd61e…` |
| `census_records_manifest.json` | every member of the five archives with size, SHA-256, recorded path and, for members changed by the documented substitutions, the recorded SHA-256 | 19,872,923 B | `8ad5d5ed661f3157…` |
| `census_supporting_records.NOTICE.md` | licence and attribution notice of census_supporting_records.tar.gz (also packed inside it) | 8,679 B | `6704316fcda6b34c…` |
| `census_validation_and_audit.NOTICE.md` | licence and attribution notice of census_validation_and_audit.tar.gz (also packed inside it) | 5,776 B | `11d5eb65916ae04e…` |
| `path_scrub_map.json` | for every member changed by the documented substitutions: recorded path, recorded and deposited SHA-256 and sizes, substitution counts (also the member results/census/path_scrub_map.json of census_records.tar.gz) | 5,048,637 B | `74dc85af66401420…` |
| `REPRODUCE.md` | docs/census/REPRODUCE.md of release v0.3.0 | - | in `SHA256SUMS` |
| `SHA256SUMS` | SHA-256 of the other fourteen files of the record | - | - |
| `stoika-v0.3.0-source.tar.gz` | git archive of tag v0.3.0 of https://github.com/EPFL-LCSB/stoika | - | in `SHA256SUMS` |

## Changes made for publication

The records are deposited as measured, with documented substitutions in
6,925 text members: the authors' home, working-repository, worktree and
temporary paths (absolute or relative) are replaced by placeholders
(`<pytfa_next>`, `<toolchain>`, `<home>`, `<tmp>`), and Gurobi licence lines
are removed. The generic toolchain folders under `/tmp` that the runs recorded
and the build paths inside the deposited Ethos binaries identify no person and
are kept as recorded, as are the research branch names in the provenance
records. No proof, SMT-LIB query, CPC signature, VIPR certificate or
binary member was changed. `results/census/path_scrub_map.json` (a member of
`census_records.tar.gz`, also a file of the record) gives, for every changed
member, the SHA-256 of the deposited bytes, the SHA-256 the records pin and
the substitutions applied. A script that compares a recorded digest with a
deposited file therefore sees a different digest for these members; the
scrub map links the two (the S1 Appendix Section 5.9 reanalysis reports 59 of its 392 inputs with changed digests and unchanged counts, `docs/census/REPRODUCE.md`), and the figure scripts accept a deposited
copy that the scrub map links to the pinned digest
(`scripts/census/figures/_lib/kit.py`, `published_copy_of`).

## Not deposited

Each withheld file is listed with its path, size, SHA-256 and the reason in
`docs/census/WITHHELD.md`; no retained claim needs one of them as an input:

* the RB-TnSeq Fitness Browser database (third-party, CC BY 4.0): retrieve it
  from figshare, doi:10.6084/m9.figshare.34741677.v1, file 70472373
  (`feba.db.gz`, MD5 8f0a294b5f76c69530a1a88b0d44041f); the deposited
  acquisition record of `results/census/curation_pilot/` pins it. It is needed
  only to re-run the held-out evaluation (Fig 6c, S1 Appendix Section 4.5);
* raw cvc5 proof outputs (the normalised `.proof.cpc` files that Ethos checks
  are deposited) and the locally built SCIP/SoPlex/VIPR tool tree (obtain
  SCIP 10.0.2 with VIPR from its upstream release);
* Gurobi solver logs (they carry licence lines; every status, objective and
  bound a claim uses is in the deposited JSON records and ledgers);
* copyrighted literature texts and third-party downloads used while designing
  the curation pilot (cited in the S1 Appendix, Section 4.6);
* Python pickle caches, process lists and process inventories (lists of
  running processes and process identifiers recorded while campaigns ran), the
  study release bundles (their records are deposited one by one) and seven
  inventories and notes that name unrelated unpublished projects.

## Folder names

The records were measured in the authors' working repository, where the
folders had dated names; the paths recorded inside the records use those
names. The scripts and this archive use the names on the left as folders.
Where code compares a name with the contents of a record (a phase name, a
campaign id, a key) it uses the recorded name on the right, and
`scripts/census/recorded_names.json` maps it to its folder.

| folder here | name inside the records |
|---|---|
| `results/census/biology_insight/` | `biology_insight_20261008` |
| `results/census/boolean_validation_qualification/` | `boolean_validation_qualification_20261005` |
| `results/census/brave_comparison/` | `brave_comparison_20261004` |
| `results/census/ceiling_series/` | `ceiling_series_20261008` |
| `results/census/cofactor_absolute/` | `cofactor_absolute_20261004` |
| `results/census/cofactor_union/` | `cofactor_union_20261004` |
| `results/census/curation_pilot/` | `curation_pilot_20261103` |
| `results/census/curation_pilot_design/` | `curation_pilot_design_20261030` |
| `results/census/ecoli_floor_1e-3/` | `ecoli_floor_1e-3_20261008` |
| `results/census/ecoli_native_floor_1e-3/` | `ecoli_native_floor_1e-3_20261008` |
| `results/census/ecoli_unrestricted_bound/` | `ecoli_unrestricted_bound_20261008` |
| `results/census/edd_growth_check/` | `edd_growth_check_20261008` |
| `results/census/exact_biology/` | `exact_biology_20261004b` |
| `results/census/exact_biology_reduced/` | `exact_biology_reduced_20261004b` |
| `results/census/exact_counterexample/` | `exact_counterexample_20261004` |
| `results/census/exact_proof_extension/` | `exact_proof_extension_20261004b` |
| `results/census/exact_summary/` | `exact_publication_20261004b` |
| `results/census/fba_tfa_benchmark/` | `fba_tfa_benchmark_20261126` |
| `results/census/first_figures/` | `first_figures` |
| `results/census/floor_qualification/` | `floor_qualification_20261004` |
| `results/census/genome_closure/` | `genome_closure_20261008` |
| `results/census/glcd_minimum/` | `glcd_minimum_20261008` |
| `results/census/gurobi_floor_1e-3/` | `gurobi_floor_1e-3_20261008` |
| `results/census/maintenance_application/` | `plos_application_20261005` |
| `results/census/maintenance_refinement/` | `plos_application_refinement_20261005` |
| `results/census/maintenance_summary/` | `plos_publication_20261005` |
| `results/census/membership_baseline/` | `membership_baseline_20261008` |
| `results/census/method_pilot/` | `census_pilot_20260925` |
| `results/census/mixed_validation_qualification/` | `mixed_validation_qualification_20261005` |
| `results/census/mixed_validation_qualification_final/` | `mixed_validation_qualification_v3_20261005` |
| `results/census/numerical_qualification/` | `numerical_qualification_20261004` |
| `results/census/numerical_reliability/` | `numerical_reliability_20261008` |
| `results/census/organism_prediction/` | `census_organism_o_20260928` |
| `results/census/organisms/` | `census_organisms_20260927` |
| `results/census/participation_benchmark/` | `publication_benchmark_v2_20261003` |
| `results/census/participation_conditioned/` | `publication_conditioned_20261003` |
| `results/census/participation_followup/` | `publication_followup_20261004` |
| `results/census/participation_linear/` | `publication_linear_20261003` |
| `results/census/participation_study/` | `publication_20261003` |
| `results/census/probe_transport/` | `probe_transport_20260914` |
| `results/census/rational_qualification_final/` | `rational_qualification_v3_20261004b` |
| `results/census/rational_qualification_reduced/` | `rational_qualification_reduced_20261004b` |
| `results/census/scale_calibration/` | `census_scale_20260927` |
| `results/census/scale_series/` | `census_scale_s_20260928b` |
| `results/census/scip_exact_pilot/` | `scip_exact_pilot_20261008` |
| `results/census/slack_sweep/` | `census_slack_k_20260928` |
| `results/census/soundness_followup/` | `soundness_followup_20261008` |
| `results/census/soundness_replay/` | `soundness_replay_20260914` |
| `results/census/support_count/` | `support_count_20261008` |
| `results/census/union_direct/` | `union_direct_20260930` |
| `results/census/union_thermo/` | `union_thermo_20260930` |
| `results/census/validation_campaign/` | `validation_campaign_20261005` |
| `results/census/validation_summary/` | `validation_publication_20261005` |
| `results/census/validation_targeted/` | `validation_targeted_20261005` |
