# Reproducing the CENSUS paper

This page maps every figure, table and quantitative statement of the CENSUS
paper (Joly D, Hatzimanikatis V; PLOS Computational Biology submission, main
text and S1 Appendix) to the recorded data it rests on, the script or
documented assembly that produces it, its verification level and the route by
which it can be reproduced. The guide to the method is `docs/census/README.md`;
the data archive is described in `docs/census/DATA.md`; the exact toolchain in
`docs/census/TOOLCHAIN.md`. The same map, one row per figure or claim with every
cited archive member and its deposited SHA-256, is `docs/census/CLAIM_TO_EVIDENCE.tsv`;
the files of the records that were not deposited are listed, with size,
SHA-256 and reason, in `docs/census/WITHHELD.md`.

**Release and record.** This page belongs to release `v0.3.0` of
https://github.com/EPFL-LCSB/stoika (2026-12-06). The release is archived on
Zenodo as *CENSUS: Identifying reactions across alternative minimal and near-minimal metabolic networks (software and reproducibility materials)*,
version-specific DOI 10.5281/zenodo.24893663
(https://doi.org/10.5281/zenodo.24893663, record
https://zenodo.org/records/24893663), which the paper cites. STRATA's release `v0.2.0` has its own
record (`docs/strata/REPRODUCE.md`). The software is under the Apache License
2.0; the authors' records and documentation are under CC BY 4.0; third-party
files keep their own licences (the `NOTICE.md` of each archive).

## Terms used on this page

**Verification level** (the paper's levels; S1 Appendix, Sections 6.2-6.4 and
10.11):

* **W**: a witness, a feasible flux distribution checked exactly against every
  constraint of the saved problem; it confirms that its active reactions can
  participate.
* **Q**: a certified infeasibility: Z3 and cvc5 both report infeasibility on
  the same saved query and Ethos accepts the cvc5 proof (for the curation
  corrections, also an exact Farkas certificate). Only Q excludes a reaction.
* **U**: unresolved: a time or memory limit, a disagreement, a failed proof
  check, or an infeasibility reported by Z3 alone.
* **N**: a floating-point solver result (Gurobi or SCIP status, optimum or
  bound) without an exact check. A solver's infeasibility status is never
  promoted to an exclusion.

S1 Appendix Sections 7-10 keep earlier analyses with their original evidence
levels ("historical" below); no main-text conclusion depends on Figs A-G.

**Reproduction route**:

* **R**: redrawn or recomputed from the retained records without solving.
* **P**: the certified step can be re-checked by running Ethos on the saved
  query and proof (no solver).
* **S**: recomputing the value itself needs a new optimisation or solver run
  (Gurobi, Z3/cvc5 or exact SCIP), which this release supports but which is not
  needed to reproduce the reported number from the records.

## 1. Install and fetch the records

```bash
git clone --branch v0.3.0 https://github.com/EPFL-LCSB/stoika.git && cd stoika
python3.11 -m venv .venv && source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install ".[gurobi,plot]" -c scripts/strata/figures/constraints.txt
python scripts/strata/fetch_data_archive.py --chapter census --extract
```

Instead of the clone, the source archive of the record can be used: download
`stoika-v0.3.0-source.tar.gz`, then `tar -xzf stoika-v0.3.0-source.tar.gz && cd stoika-v0.3.0`
and continue with the second line. `fetch_data_archive.py --chapter census`
downloads the data and support files of record 24893663
(`https://zenodo.org/records/24893663/files/<name>?download=1`) into `data/archive/`,
checks each against the size and SHA-256 in
`scripts/census/data_archive_manifest.json`, unpacks the archives and checks
the members the manifest lists; it does not download the source archive,
`REPRODUCE.md` or `SHA256SUMS`, and stops without writing anything if the
record is not reachable. The proof archive `census_proof_artifacts.tar.gz`
(6.8 GB) is optional: no figure or table script reads it, and the command
above leaves it out unless it is asked for with
`--include census_proof_artifacts.tar.gz` (or `--all`). Files downloaded by
hand into one folder are checked with `sha256sum -c --ignore-missing SHA256SUMS`
(it skips record files you did not download).

Python 3.11. The figure scripts, the S1 Appendix Section 5.9 reanalysis, the
benchmark analysis and the proof re-checks need no solver licence; `gurobipy` is
imported by the engine but no solver is called. Proof re-checks need the pinned
Ethos (`docs/census/TOOLCHAIN.md`; the archive holds the binary used, under
`results/census/validation_targeted/proof_tools/` and
`results/census/fba_tfa_benchmark/proof_tools/`). `docs/census/DATA.md`
explains how to fetch only the three archives that the scripts read
(`census_records.tar.gz`, `census_fba_tfa_benchmark.tar.gz`,
`census_validation_and_audit.tar.gz`, about 2.1 GB unpacked). The other two
(`census_supporting_records.tar.gz`, `census_proof_artifacts.tar.gz`) hold the
records behind the manually assembled tables and their proof files.

Files of the Zenodo record (fifteen; `SHA256SUMS` lists the SHA-256 of the
other fourteen):

| file | content | bytes | SHA-256 |
|---|---|---|---|
| `census_records.tar.gz` | the records every figure and table script reads | 3,907,348 | `a062711b62d58fdf7a38592ba221afd74f90761478233575b842374892bdf43c` |
| `census_fba_tfa_benchmark.tar.gz` | the controlled FBA/TFA benchmark (S1 Appendix, Section 6) | 187,484,226 | `95065c379ba2421cf5c9c108726d7fdf6ed0aa93fee5d802154421de2ccf31de` |
| `census_validation_and_audit.tar.gz` | the targeted exact queries behind the Table N † cells (S1 Appendix Sections 6.3 and 10.11), proof-verification logs and the Section 5.9 reanalysis records | 149,734,687 | `f1a16ed69d58cad832b31fcb47c0a238523ad3ea1a87a3b9c81aa54ca648532a` |
| `census_supporting_records.tar.gz` | the records behind Tables 1 and 2 of the article and the manually assembled S1 Appendix tables | 1,593,911,575 | `31ca8cb41c0403dbebec88535a9198a8682b0a7ce422d8e985161fc08b78e223` |
| `census_proof_artifacts.tar.gz` | optional (6.8 GB): saved queries, proofs and certificates of the supporting records; no figure or table script reads it | 6,828,705,558 | `33fac7cc2d97efe77e43bae98c55457cafe11e9013ace24c0a02393a8d04c340` |
| `census_records.NOTICE.md` | licence and attribution notice of `census_records.tar.gz` | 5,795 | `723063ee7a9dd61e9bdecd733d0cb02867be036dad6ad330ad19803d3821a974` |
| `census_fba_tfa_benchmark.NOTICE.md` | licence and attribution notice of `census_fba_tfa_benchmark.tar.gz` | 4,767 | `8718eff503f2ee2bcaf0556c69c4b0dab989e60b6d2ab0478db1e4d831bab23c` |
| `census_validation_and_audit.NOTICE.md` | licence and attribution notice of `census_validation_and_audit.tar.gz` | 5,776 | `11d5eb65916ae04e7a5f3a13a696ba97eec5aa7619bf0a757cd501ab2715900d` |
| `census_supporting_records.NOTICE.md` | licence and attribution notice of `census_supporting_records.tar.gz` | 8,679 | `6704316fcda6b34c090b0a3934101d494bebf8a8adf0ad3e872b1afec865534e` |
| `census_proof_artifacts.NOTICE.md` | licence and attribution notice of `census_proof_artifacts.tar.gz` | 6,001 | `bad848c5a708f8a526e679c30645a033a7fa4eb5b292baf68db89925d8c4d9b9` |
| `census_records_manifest.json` | every member of the five archives with size, SHA-256 and recorded path | 19,872,923 | `8ad5d5ed661f3157e30a44fb43463e270a40f3be7d04675d7de1b6a3841c0f7c` |
| `path_scrub_map.json` | the members changed for publication, with the SHA-256 the records pin | 5,048,637 | `74dc85af664014207ccc25be87b3264061d9437ab6a671c0a52564a32fd5815b` |
| `stoika-v0.3.0-source.tar.gz` | source archive of tag `v0.3.0` (`git archive`) | - | in `SHA256SUMS` |
| `REPRODUCE.md` | this page as of `v0.3.0` | - | in `SHA256SUMS` |
| `SHA256SUMS` | SHA-256 of the other fourteen files | - | - |

The benchmark tests
(`tests/census/test_fba_tfa_*.py`) read the records from `results/census/` of
the checkout, not from `data/archive/`: copy the unpacked folder there
(`mkdir -p results && cp -a data/archive/results/census results/`) to run them
with the records; without it they skip the tests that need records.

## 2. Figures

Every figure script reads only recorded results, writes `<Name>.png`, `.pdf`,
`_source_map.tsv` (every drawn value with its source key) and `.inputs.tsv`
(every file read, with its SHA-256), and accepts `--reference <png>` to compare
with a published image. With matplotlib 3.10.6, Pillow 11.3.0 and NumPy 2.3.3
(the constraints file above) each PNG is byte-identical to the image in the
Word masters; the SHA-256 of the expected image is given.

| figure | command | level | expected PNG (SHA-256) | note |
|---|---|---|---|---|
| Fig 1 (Main) | `python scripts/census/figures/fig1_counted_object.py --data-root data/archive --out-dir <new folder>` | W+Q | Fig1.png `86337129c80678b0…` | constructed networks with known answers; S1 Fig K holds the larger example |
| Fig 2 (Main) | `python scripts/census/figures/fig2_maintenance_alternatives.py --data-root data/archive --out-dir <new folder>` | W+Q | Fig2.png `1cd3023008d8ac26…` | complete unions with checked proofs through C = 22; network counts at C = 23 and 24 rest on Z3 alone (not Q) |
| Fig 3 (Main) | `python scripts/census/figures/fig3_cofactor_exact.py --data-root data/archive --out-dir <new folder>` | W+Q | Fig3.png `be6cacfd6bf36bda…` | GLCDpp available / unavailable; thresholds 1e-7 and 1e-3 |
| Fig 4 (Main) | `python scripts/census/figures/fig4_thermo_sensitivity.py --data-root data/archive --out-dir <new folder>` | W+Q+U | Fig4.png `2cd83b6b57073dc9…` | loopless FBA and TFA (delta = 0 and delta > 0); PFK, FBA and PYK unresolved at C = 16 |
| Fig 5 (Main) | `python scripts/census/figures/fig5_edd_requirement.py --data-root data/archive --out-dir <new folder>` | W+Q | Fig5.png `ea32d3c3c29c84f8…` | EDD required at 22-29 (witness with EDD plus proof with EDD off), optional at 30 |
| Fig 6 (Main) | `python scripts/census/figures/fig6_curation_pilot.py --data-root data/archive --out-dir <new folder>` | W+Q (+held-out statistics) | Fig6.png `5f2c8adfcaa721cf…` | panel c is the held-out RB-TnSeq evaluation; re-running it needs the Fitness Browser database (figshare 10.6084/m9.figshare.34741677.v1) |
| Fig 7 (Main) | `python scripts/census/figures/fig7_search_verification.py --data-root data/archive --out-dir <new folder>` | W+Q+U | Fig7.png `acef39409c9e5cac…` | matched comparison, proof-check times and the 1,201-reaction closure |
| Fig A (S1) | `python scripts/census/figures/figA_exact_closure.py --data-root data/archive --out-dir <new folder>` | historical (S1 7-10 levels) | FigA.png `c49f38e3047886d6…` | earlier exploratory record; no main-text conclusion depends on it |
| Fig B (S1) | `python scripts/census/figures/figB_pipeline_coverage.py --data-root data/archive --out-dir <new folder>` | historical | FigB.png `86e393eec61ed754…` | earlier exploratory record |
| Fig C (S1) | `python scripts/census/figures/figC_cost_object.py --data-root data/archive --out-dir <new folder>` | historical | FigC.png `66f757a97fc42401…` | earlier exploratory record |
| Fig D (S1) | `python scripts/census/figures/figD_mechanisms.py --data-root data/archive --out-dir <new folder>` | historical | FigD.png `ddefbc80d0639c9f…` | earlier exploratory record |
| Fig E (S1) | `python scripts/census/figures/figE_scale_results.py --data-root data/archive --out-dir <new folder>` | historical (N) | FigE.png `7aee1be4e99f90bf…` | earlier exploratory record |
| Fig F (S1) | `python scripts/census/figures/figF_slack_organism.py --data-root data/archive --out-dir <new folder>` | historical (N) | FigF.png `5692336c1cfa3100…` | earlier exploratory record |
| Fig G (S1) | `python scripts/census/figures/figG_numerical_diagnostics.py --data-root data/archive --out-dir <new folder>` | historical (N) | FigG.png `0325ae37363111ca…` | earlier exploratory record |
| Fig H (S1) | `python scripts/census/figures/figH_direct_union.py --data-root data/archive --out-dir <new folder>` | historical | FigH.png `f8c79efa32f4cae9…` | initial direct-search analysis |
| Fig I (S1) | `python scripts/census/figures/figI_union_thermo.py --data-root data/archive --out-dir <new folder>` | N (panel a archived floating-point statuses at 1e-5) + Q note | FigI.png `3d930e9c374d07b7…` | panel a shows the archived floating-point analysis; exact queries at 1e-6 later certified FRD7 and SUCDi (S1 10.11), FUM unresolved |
| Fig J (S1) | `python scripts/census/figures/figJ_numerical_robustness.py --data-root data/archive --out-dir <new folder>` | historical (N) | FigJ.png `4469ae8632b916e9…` | declared numerical and biochemical families |
| Fig K (S1) | `python scripts/census/figures/figK_union_comparison.py --data-root data/archive --out-dir <new folder>` | W+Q | FigK.png `d6b347d5efb81c1c…` | constructed benchmark with known answer (65,536 networks, 32 reactions) |
| Fig L (S1) | `python scripts/census/figures/figL_whole_network_tasks.py --data-root data/archive --out-dir <new folder>` | historical | FigL.png `2c0b0bc6b361cbfc…` | task qualification |
| Fig M (S1) | `python scripts/census/figures/figM_counterexample.py --data-root data/archive --out-dir <new folder>` | W | FigM.png `67d01ab170a8c6c7…` | exact substitution verified the cytochrome bd alternative |
| Fig N (S1) | `python scripts/census/figures/figN_cofactor_routes.py --data-root data/archive --out-dir <new folder>` | W | FigN.png `3f83c4f218778ee1…` | cofactor-sensitive witnesses; no minimum or closed union |
| Fig O (S1) | `python scripts/census/figures/figO_fba_tfa_benchmark.py --data-root data/archive --out-dir <new folder>` | W+Q (FBA); W+Q+U (TFA: Q only for the primary-family FRD7 and SUCDi exclusions at C = 36 and 37) | figa_completion_status.png `882026060e1154d1…`; figb_union_sizes.png `4994090d6e921acc…`; figc_cost_decomposition.png `e36def648f59db7e…`; figd_support_counts.png `d3689512601b2db0…` | PRIMARY (frozen) family only; panels b and d include the October Q exclusions of FRD7 and SUCDi (erratum of 4 Dec 2026) |
| Fig P (S1) | `python scripts/census/figures/figP_fba_tfa_sensitivity.py --data-root data/archive --out-dir <new folder>` | W+Q+U (Q: FRD7 and SUCDi in the primary family at C = 36 and 37, and in the sensitivity family at C = 36) | figa_debris0_status.png `253902d7ec928f84…`; figb_debris0_confirmed_reactions.png `142a1fee5cbb71fc…`; figc_debris0_time_and_cost.png `17f9ace74f54cdf6…`; figd_debris0_water_oxygen.png `0ffa122e66e0b420…` | SENSITIVITY family core_glucose_floor_1e-06_debris0 only; matched pairs compare it with the primary family |

S1 Table A: `python scripts/census/figures/tableA_maintenance_unions.py --data-root data/archive --out-dir <new folder>`
writes the twelve rows of the table, which match the S1 Appendix row by row.

Figs O and P keep the two benchmark families apart: Fig O shows the frozen
(primary) family `core_glucose_floor_1e-06`, Fig P the declared sensitivity
family `core_glucose_floor_1e-06_debris0`, in which only the float debris of the
water (H2Ot) and acetaldehyde (ACALDt) transport energies is set to exact zero.
A result of one family is never reported for the other.

## 3. Tables and quantitative statements

Paths are inside the unpacked archive (`data/archive/`); a path ending in `/`
names a folder. "Documented assembly" means that the value was written in the
manuscript from the named records (no script draws it); each record named is
in the archive. The per-file SHA-256 of every input, the archive that holds it
and, for members changed for publication, the SHA-256 the records pin are in
`census_records_manifest.json` and `path_scrub_map.json` of the record.

| id | where | claim | family | inputs | script or assembly | level | route |
|---|---|---|---|---|---|---|---|
| C01 | Abstract; Results 'Many subnetworks'; Fig 2b; S1 Table B | P. putida ATP maintenance (iJN1462, 125 allowed, 114 after zero-flux checks): all 42 reactions of 1,825 subnetworks at C = 16 found in 18 searches + one completeness proof; 56,422 subnetworks at C = 21 with the same 42; 79 reactions at C = 24; 270,828 subnetworks at 24 | iJN1462 glucose ATP FBA, eps 1e-7 | `results/census/ceiling_series/summary.json`, `results/census/membership_baseline/summary.json`, `results/census/support_count/summary.json`, `results/census/ceiling_series/`, `results/census/support_count/` | python scripts/census/figures/fig2_maintenance_alternatives.py --data-root data/archive --out-dir <new folder> | W+Q (C <= 22); Z3-only counts at 23-24 | R |
| C02 | Results 'Many subnetworks'; Fig 2c | 11 reactions available at the minimum of ten; EDD/EDA and 10 others enter at size 22; 35 eligible reactions cannot participate at size <= 24 | iJN1462 glucose ATP FBA | `results/census/ceiling_series/summary.json` | python scripts/census/figures/fig2_maintenance_alternatives.py --data-root data/archive --out-dir <new folder> | W+Q | R |
| C03 | Results 'Many subnetworks' | 17 of the 1,825 subnetworks at C = 16 are inclusion-minimal and use 24 reactions; all 15 unions identical from threshold 1e-7 to 1e-3 | iJN1462 glucose ATP FBA | `results/census/ceiling_series/summary.json`, `results/census/ceiling_series/floor_1e-3/` | documented assembly: values written in the manuscript from the named records | W+Q | R |
| C04 | Results 'Many subnetworks'; Fig 2d; S1 Table D, 5.8 | individual testing at C = 16: 179 feasibility attempts and 72 checked proofs vs CENSUS 19 problems and one proof | iJN1462 glucose ATP FBA | `results/census/membership_baseline/summary.json`, `results/census/membership_baseline/` | python scripts/census/figures/fig2_maintenance_alternatives.py --data-root data/archive --out-dir <new folder> | W+Q | R |
| C05 | Abstract; Results 'Cofactor availability'; Fig 3; Table 1; S1 Table C | E. coli iML1515, 163 allowed: minimum 10 with GLCDpp, 15 without (proof of no solution <= 14); 16 reactions at 15, 24 at 16; with GLCDpp 52 and 57 reactions over 212 and 406 subnetworks at C = 15, 16; 36 and 33 removed | iML1515 glucose ATP FBA (GLCDpp on/off) | `results/census/glcd_minimum/summary.json`, `results/census/glcd_minimum/protocol.json`, `results/census/support_count/summary.json`, `results/census/exact_summary/summary.json`, `results/census/membership_baseline/ecoli_glcd_unavailable_C15/summary.json` | python scripts/census/figures/fig3_cofactor_exact.py --data-root data/archive --out-dir <new folder> | W+Q | R+P |
| C06 | Results 'Cofactor availability'; S1 5.5-5.7 | unrestricted model without GLCDpp: verified 15-reaction DHA-export subnetwork; confirmed set >= 18 at 15 and >= 27 at 16; minimum 15 numerical only | iML1515 unrestricted, GLCDpp off | `results/census/ecoli_unrestricted_bound/summary.json`, `results/census/ecoli_unrestricted_bound/`, `results/census/ecoli_floor_1e-3/summary.json`, `results/census/ecoli_native_floor_1e-3/summary.json` | documented assembly: values written in the manuscript from the named records | W + N | R |
| C07 | Results 'Thermodynamic assumptions'; Fig 4 | GLCDpp off: loopless FBA and TFA (delta = 0) keep minimum 15 and set 16 at 1e-7 and 1e-6; EDD/EDA excluded at 15, confirmed at 16; at 16, 21 confirmed and <= 24 participating; PFK, FBA, PYK unresolved | iML1515 163, loopless and TFA delta = 0 | `results/census/validation_campaign/`, `results/census/validation_summary/summary.json`, `results/census/exact_biology_reduced/`, `results/census/soundness_followup/` | python scripts/census/figures/fig4_thermo_sensitivity.py --data-root data/archive --out-dir <new folder> | W+Q+U | R+P |
| C08 | Results 'Thermodynamic assumptions' | with GLCDpp: two tested ten-reaction FBA flux distributions cannot be extended to TFA (delta = 0); verified 15-reaction TFA solution; TFA minimum between 10 and 15 | iML1515 163, TFA delta = 0, GLCDpp on | `results/census/soundness_followup/`, `results/census/validation_campaign/` | documented assembly: values written in the manuscript from the named records | W+Q (extension refutations) + U (minimum) | R+P |
| C09 | Results 'Thermodynamic assumptions'; Table 1 row 5; S1 5.11 | delta > 0 (1e-3 or 1 kJ/mol): minimum 18 with complete set 19; EDD/EDA excluded at 18, in the complete 27-reaction set at 19; three zero-energy water/proton transports blocked | iML1515 163, TFA delta > 0, GLCDpp off | `results/census/soundness_followup/` | python scripts/census/figures/fig4_thermo_sensitivity.py --data-root data/archive --out-dir <new folder> (panel values); S1 5.11 from the A_strict_tfa_margin records | W+Q | R+P |
| C10 | Results 'Task and size'; Fig 5; Table 1 row 2 | pyruvate export >= 0.1 raises the P. putida minimum from 10 to 22; EDD required at sizes 22-29 (FBA and loopless), optional at 30; maintenance admits EDD-free alternatives from 22 | iJN1462 125, FBA and loopless | `results/census/ceiling_series/summary.json`, `results/census/maintenance_summary/summary.json`, `results/census/soundness_followup/` | python scripts/census/figures/fig5_edd_requirement.py --data-root data/archive --out-dir <new folder> | W+Q | R+P |
| C11 | Results 'Task and size'; S1 5.12 | unrestricted iJN1462 admits verified EDD-free solutions with 12 (maintenance) and 39 (export) counted reactions; a 35-reaction export solution is loopless | iJN1462 unrestricted | `results/census/soundness_followup/`, `results/census/maintenance_application/` | documented assembly: values written in the manuscript from the named records | W | R |
| C12 | Results 'Task and size'; S1 5.13, Table E | iJN1462 growth on glucose: dedd, deda and dgapA dgapB dedd at 97.8 % of wild type (0.959 vs 0.980 1/h); loopless the same; exactly checked >= 0.862; succinate 0.529 for both | iJN1462 Core2 biomass | `results/census/edd_growth_check/results.json`, `results/census/edd_growth_check/README.md`, `results/census/biology_insight/README.md` | documented assembly: values written in the manuscript from the named records | N (optima) + W (checked points) | R |
| C13 | Abstract; Results 'Verified bypasses'; Table 2; Fig 6a,b; S1 4.3-4.4, Tables G-I | minimum bypass sizes 9 (gpsA), 9 (folD), 10 (prs), 6 (carA/carB control), 12 (carAB); proB <= 22 (proof below 22 hit the memory limit); five of six corrections remove every route (Farkas certificate + checked proof); three fixes leave verified routes (10, 22, 42 reactions) | curation pilot, full models, eps 1e-3, compartment counting rule | `results/census/curation_pilot/frozen_protocol.json`, `results/census/curation_pilot/summarize/summary.json`, `results/census/curation_pilot/` | python scripts/census/figures/fig6_curation_pilot.py --data-root data/archive --out-dir <new folder>; Table 2 by documented assembly | W+Q | R+P |
| C14 | Abstract; Results 'Verified bypasses'; Fig 6c; S1 4.5, Table J | held-out: carAB correction fixes 146 false growth predictions (132 robust), no new false non-growth on robust labels, MCC +0.021, Holm-adjusted p = 0.005 against 1,000 matched random edits; proB no change | iJN1462 RB-TnSeq, 96 conditions, 107,974 pairs | `results/census/curation_pilot/summarize/summary.json`, `results/census/curation_pilot/heldout/data_manifest.json`, `results/census/curation_pilot/` | python scripts/census/figures/fig6_curation_pilot.py --data-root data/archive --out-dir <new folder> | statistics on W/Q-certified models | R (redraw); S (re-evaluation) |
| C15 | Results 'Verified bypasses'; S1 4.6, Table K | design-time literature tests (previewed): 8/8 prs, 4/4 gpsA, 3/6 folD after correction vs 1, 2, 2 before | curation pilot design | `results/census/curation_pilot_design/` | documented assembly: values written in the manuscript from the named records | literature (previewed) | R |
| C16 | Results 'Exact checks'; Fig M; S1 3.12, 10.5 | acetate-to-lysine: an earlier numerical search excluded every reaction outside a 39-reaction network; exact substitution verified a cytochrome bd alternative | iML1515 acetate lysine FBA | `results/census/participation_followup/summary.json`, `results/census/exact_counterexample/`, `results/census/participation_study/` | python scripts/census/figures/figM_counterexample.py --data-root data/archive --out-dir <new folder> | W (refutes an N exclusion) | R |
| C17 | Results 'Exact checks'; S1 5.3, Table C | Gurobi formulation at 1e-7: union smaller than the exact reference in 9 of 16 combinations; at 1e-3 correct in 16/16, every returned network passed the exact check; indicator formulation matched all 16 | 16 model-condition x size combinations | `results/census/gurobi_floor_1e-3/summary.json`, `results/census/gurobi_floor_1e-3/README.md`, `results/census/gurobi_floor_1e-3/` | documented assembly: values written in the manuscript from the named records | N compared with W+Q references | R |
| C18 | Results 'Exact checks'; S1 4.7 | curation pilot complete models: the linear formulation reported six incorrect infeasibility results at 1e-3; the indicator formulation agreed with every decided exact result | curation pilot | `results/census/curation_pilot/` | documented assembly: values written in the manuscript from the named records | N compared with Q | R |
| C19 | Results 'Discovery and verification'; Fig 7a,b; S1 5.14, 10.11 | core model C = 34 and 37: CENSUS and a clingo-lpx Meneco/Fluto-style reference find the same complete FBA sets; 71 reactions at 37 in 31-41 s vs 19-22 searches and 23-53 s; proof checks 206-232 s or > 240 s vs about 6 s | e_coli_core FBA (frozen core family) | `results/census/validation_summary/summary.json`, `results/census/validation_campaign/` | python scripts/census/figures/fig7_search_verification.py --data-root data/archive --out-dir <new folder> | W+Q | R+P |
| C20 | Results 'Discovery and verification' | no TFA solution within 120 s in that comparison; a separate exact calculation verified a 36-reaction TFA solution at C = 37 | core_tfa (frozen) | `results/census/validation_campaign/`, `results/census/validation_targeted/` | documented assembly: values written in the manuscript from the named records | W (+U for the timeouts) | R |
| C21 | Results 'The benchmark certifies FBA'; S1 6.3, 6.6, Tables M-N, Fig O | 6 h limit after 17 of 45 planned runs: 6 completed, 11 censored; FBA unions 65 and 71 at C = 36, 37 (A and E) with 508 and 3,208 supports; C = 39: CENSUS 71, enumeration >= 45,893 supports; CENSUS 38.6 s and 13.2 s, enumeration 93.6 s and 282.0 s (n = 1) | PRIMARY core_glucose_floor_1e-06 (FBA) | `results/census/fba_tfa_benchmark/analysis/run_table.json`, `results/census/fba_tfa_benchmark/analysis/timing_ratios.json`, `results/census/fba_tfa_benchmark/final/final_table.csv`, `results/census/fba_tfa_benchmark/main/`, `results/census/fba_tfa_benchmark/manifest.json` | python scripts/census/benchmark/analysis/analyse_campaign.py --data-root data/archive --out-dir <new folder>; python scripts/census/figures/figO_fba_tfa_benchmark.py --data-root data/archive --out-dir <new folder> | W+Q | R+P |
| C22 | Results 'TFA searches'; S1 6.3, Table N (primary rows), Fig O b/d | PRIMARY family TFA (delta = 0): no union complete within 1,800 s; 49, 49, 58 confirmed at C = 36, 37, 39; FRD7 and SUCDi excluded by the October direct queries; valid outer sets 63, 69, 71; TFA support upper bounds 506 and 3,155 | PRIMARY core_glucose_floor_1e-06 (TFA delta = 0) | `results/census/fba_tfa_benchmark/final/ERRATUM_20261204.md`, `results/census/fba_tfa_benchmark/final/october_exact_exclusions.json`, `results/census/fba_tfa_benchmark/final/final_table.csv`, `results/census/fba_tfa_benchmark/analysis/biochemistry.json` | python scripts/census/benchmark/analysis/october_exact_exclusions.py --data-root data/archive --out-dir <new folder>; python scripts/census/benchmark/analysis/final_table.py --data-root data/archive --out-dir <new folder> | W (confirmed) + Q (FRD7, SUCDi via S1 10.11) + U (rest) | R+P |
| C23 | Results 'TFA searches'; S1 6.5, Table P | each of the 14 censored direct TFA enumeration and CENSUS runs stopped on one discovery query (85-99 % of the budget primary, about 91-99.8 % sensitivity); all 14 rebuilt queries admit a feasible solution by exact evaluation of other runs' witnesses | PRIMARY and SENSITIVITY (separate rows in Table P) | `results/census/fba_tfa_benchmark/final/satisfiable_recheck.json`, `results/census/fba_tfa_benchmark/analysis/stuck_queries.json`, `results/census/fba_tfa_benchmark/sensitivity_debris0/analysis/stuck_queries_debris0.json`, `results/census/fba_tfa_benchmark/analysis/inflight_queries.json` | python scripts/census/benchmark/analysis/satisfiable_recheck.py --data-root data/archive --out-dir <new folder> | W (satisfiable by exact evaluation) | R |
| C24 | Results 'TFA searches' | FBA-then-filter ran out of time after 264 of 508 and 118 of 3,208 supports (primary) | PRIMARY (arm B) | `results/census/fba_tfa_benchmark/analysis/run_table.json`, `results/census/fba_tfa_benchmark/main/` | python scripts/census/benchmark/analysis/analyse_campaign.py --data-root data/archive --out-dir <new folder> | W+U | R |
| C25 | Results 'Sensitivity'; S1 Fig P d | O2t active in 160 of 257 sensitivity witness records and in none of 186 primary records; establishes aerobic feasibility in the sensitivity family; edits made jointly, no attribution | SENSITIVITY core_glucose_floor_1e-06_debris0 vs PRIMARY | `results/census/fba_tfa_benchmark/sensitivity_debris0/analysis/witness_markers_debris0.json`, `results/census/fba_tfa_benchmark/sensitivity_debris0/ADDENDUM.md` | python scripts/census/benchmark/analysis/analyse_debris0.py --data-root data/archive --out-dir <new folder>; python scripts/census/figures/figP_fba_tfa_sensitivity.py --data-root data/archive --out-dir <new folder> | W | R |
| C26 | Results 'Sensitivity'; S1 6.4, Table O | SENSITIVITY minimum TFA (delta = 0) support size is 34 (P399 witness + certified FBA enumeration at C = 36 + nesting); PRIMARY minimum between 34 and 35 | SENSITIVITY (34) and PRIMARY ([34, 35]) - separate families | `results/census/fba_tfa_benchmark/final_diagnostic_debris0/DONE.json`, `results/census/fba_tfa_benchmark/final_diagnostic_debris0/runs/`, `results/census/fba_tfa_benchmark/final/final_table.csv`, `results/census/fba_tfa_benchmark/final/final_checks.json` | python scripts/census/benchmark/analysis/final_table.py --data-root data/archive --out-dir <new folder> | W + Q (FBA exhaustion a31eee41) | R+P |
| C27 | Results 'Sensitivity'; S1 6.4, Table O | SENSITIVITY C = 36: FRD7 and SUCDi excluded (P454, P455 Z3 + cvc5 infeasible, Ethos correct, the only 2 of 508 supports containing them); 58 confirmed of 63; AKGDH, ME2, SUCCt2_2, SUCCt3, SUCOAS unresolved; no certificate at C = 37 | SENSITIVITY core_glucose_floor_1e-06_debris0 only | `results/census/fba_tfa_benchmark/final_diagnostic_debris0/runs/`, `results/census/fba_tfa_benchmark/final/final_table.csv`, `results/census/fba_tfa_benchmark/final/final_checks.json` | python scripts/census/benchmark/analysis/final_table.py --data-root data/archive --out-dir <new folder> | Q (P454, P455) + U (P407, P298, P394) | R+P |
| C28 | Abstract; Results 'Genome-scale'; Fig 7c; Table 1 row 6 | 1,201 allowed iML1515 reactions: minimum 10 (proof at size 9) and complete set 11; final proof excluded 883 remaining candidates, 7,667 s to produce, 432 s to check | iML1515 glucose ATP FBA, 1,201 allowed | `results/census/genome_closure/summary.json`, `results/census/genome_closure/` | python scripts/census/figures/fig7_search_verification.py --data-root data/archive --out-dir <new folder> | W+Q | R+P |
| C29 | Results 'Genome-scale'; Table 1 rows 7-8 | unrestricted iML1515: Gurobi and SCIP report the same 11-reaction set; exact procedure leaves 11-2,193 and the minimum unresolved; lysine: verified 38-reaction solution in the 595-reaction selection and the unrestricted model, union open | iML1515 unrestricted / 595 | `results/census/genome_closure/summary.json`, `results/census/ecoli_unrestricted_bound/summary.json`, `results/census/validation_targeted/`, `results/census/scip_exact_pilot/` | documented assembly: values written in the manuscript from the named records | N + W + U | R |
| C30 | Table 1 | minimum sizes and reaction sets (eight rows; threshold 1e-7) | as per row | `results/census/ceiling_series/summary.json`, `results/census/glcd_minimum/summary.json`, `results/census/soundness_followup/`, `results/census/genome_closure/summary.json`, `results/census/ecoli_unrestricted_bound/summary.json`, `results/census/maintenance_summary/summary.json` | documented assembly: values written in the manuscript from the named records (S1 3.13, Table F holds the full matrix) | per row (W+Q complete; W+U incomplete) | R |
| C31 | Table 2 | smallest verified routes and model corrections (six cases) | curation pilot | `results/census/curation_pilot/summarize/summary.json`, `results/census/curation_pilot/frozen_protocol.json` | documented assembly: values written in the manuscript from the named records | W+Q | R+P |
| C32 | Table 3 | comparison with related methods | - | none | literature | - | - |
| C33 | Methods 'Software and recorded evidence'; S1 5.4 | COBRApy and python-libsbml confirmed the saved stoichiometric coefficients against the source model files (10,575 and 11,642 coefficients) | frozen families vs SBML | `results/census/gurobi_floor_1e-3/sbml_crosscheck/result.json`, `results/census/gurobi_floor_1e-3/sbml_crosscheck/README.md` | documented assembly: values written in the manuscript from the named records | exact comparison | R |
| S01 | S1 2.1-2.4 (exact verification, costs) | proof formats, solver roles, cost of exact checks in matched and broader models | core and genome families | `results/census/validation_summary/summary.json`, `results/census/validation_campaign/`, `results/census/exact_summary/summary.json` | documented assembly: values written in the manuscript from the named records | W+Q | R+P |
| S02 | S1 3.13, Table F | full minimum-size and reaction-set matrix (thresholds, loopless, TFA) | restricted, 1,201 and unrestricted sets | `results/census/ceiling_series/summary.json`, `results/census/glcd_minimum/summary.json`, `results/census/membership_baseline/summary.json`, `results/census/soundness_followup/`, `results/census/genome_closure/summary.json`, `results/census/ecoli_unrestricted_bound/summary.json`, `results/census/ecoli_floor_1e-3/summary.json` | documented assembly: values written in the manuscript from the named records | per cell (W, Q, U, N) | R |
| S03 | S1 4.1-4.2, Table G | protocol, freeze, amendments A1 and A2; cases and correction basis | curation pilot | `results/census/curation_pilot/frozen_protocol.json`, `results/census/curation_pilot/` | documented assembly: values written in the manuscript from the named records; docs/census/curation_pilot_protocol.md | - | R |
| S04 | S1 4.3, Table H | minimum subnetwork sizes in the curation pilot (six-hour retry proofs) | curation pilot | `results/census/curation_pilot/summarize/summary.json`, `results/census/curation_pilot/` | documented assembly: values written in the manuscript from the named records | W+Q (proB U below 22) | R+P |
| S05 | S1 4.4, Table I | corrected and counterfactual mutant families (Farkas certificates, checked proofs, residual routes) | curation pilot | `results/census/curation_pilot/summarize/summary.json`, `results/census/curation_pilot/` | documented assembly: values written in the manuscript from the named records | W+Q | R+P |
| S06 | S1 4.5, Table J | blind held-out evaluation | curation pilot held-out | `results/census/curation_pilot/summarize/summary.json`, `results/census/curation_pilot/heldout/data_manifest.json` | documented assembly: values written in the manuscript from the named records | statistics | R (reported); S (re-evaluation) |
| S07 | S1 4.6, Table K | case-specific literature tests (previewed) | curation pilot design | `results/census/curation_pilot_design/` | documented assembly: values written in the manuscript from the named records | literature | R |
| S08 | S1 5.1, Table B | closed participation unions and exact network counts, P. putida maintenance FBA, floor 1e-7 | iJN1462 glucose ATP FBA | `results/census/ceiling_series/summary.json`, `results/census/support_count/summary.json`, `results/census/ceiling_series/` | documented assembly: values written in the manuscript from the named records (Fig 2b draws the same values) | W+Q (counts at 23-24 Z3 only) | R+P |
| S09 | S1 5.2-5.3, Table C | exact network counts and the Gurobi comparator at floors 1e-7 and 1e-3 | iML1515 and iJN1462 families | `results/census/support_count/summary.json`, `results/census/gurobi_floor_1e-3/summary.json`, `results/census/gurobi_floor_1e-3/` | documented assembly: values written in the manuscript from the named records | W+Q vs N | R |
| S10 | S1 5.5-5.7 | unrestricted E. coli analysis; GLCDpp-unavailable minimum and budget-16 union; results at floor 1e-3 | iML1515 | `results/census/ecoli_unrestricted_bound/summary.json`, `results/census/ecoli_floor_1e-3/summary.json`, `results/census/ecoli_native_floor_1e-3/summary.json`, `results/census/glcd_minimum/glcd_unavailable_minimum.json`, `results/census/membership_baseline/ecoli_glcd_unavailable_C15/summary.json` | documented assembly: values written in the manuscript from the named records | W+Q+N | R |
| S11 | S1 5.8, Table D | one exact query per candidate reaction versus CENSUS on the same targets | iJN1462, iML1515 | `results/census/membership_baseline/summary.json`, `results/census/membership_baseline/` | documented assembly: values written in the manuscript from the named records (Fig 2d draws the C = 16 row) | W+Q | R |
| S12 | S1 5.9 (overall population A: 722 = 621 confirmed + 94 contradicted + 7 unresolved) | numerical negative decisions tested exactly or against analytical truth: 532 controls + 96 core + 94 genome-scale | 11,275 questions from 392 records (11 Sep - 5 Oct 2026) | `results/census/numerical_reliability/summary.json`, `results/census/numerical_reliability/table.tsv`, `results/census/numerical_reliability/README.md` | python scripts/census/analyze_numerical_reliability.py --data-root data/archive --out-dir <new folder> --questions; python scripts/census/summarise_numerical_reliability.py <new folder> (populations_summary.json, populations.tsv, genome_min_infeasibility_questions.tsv) | per question: W/Q (confirmed or contradicted), U | R |
| S13 | S1 5.9 (population B: 771 any independent route; genome scale 108 = 1 + 103 + 4) | any independent route: 771 = 649 confirmed + 112 contradicted + 10 unresolved; whole genome 108 = 1 + 103 + 4; 26 genome-scale minimum/infeasibility questions, 13 checked (8 contradicted, 4 unresolved, 1 second-solver only); 9 closed unions tested exactly | same 392 records | `results/census/numerical_reliability/summary.json`, `results/census/numerical_reliability/table.tsv` | python scripts/census/analyze_numerical_reliability.py --data-root data/archive --out-dir <new folder> --questions; python scripts/census/summarise_numerical_reliability.py <new folder> (populations_summary.json, populations.tsv, genome_min_infeasibility_questions.tsv) | per question | R |
| S14 | S1 5.10 | exact MILP replay with certificates (SCIP 10.0.2 exact, 41 VIPR certificates) | iJN1462 / iML1515 queries | `results/census/scip_exact_pilot/README.md`, `results/census/scip_exact_pilot/protocol.json`, `results/census/scip_exact_pilot/` | documented assembly: values written in the manuscript from the named records | Q (VIPR-checked) where stated | R (P with the VIPR checker) |
| S15 | S1 5.11-5.12 | positive driving-force margin; EDD-free export, floor-free refutations and the loop law | iML1515 / iJN1462 | `results/census/soundness_followup/`, `results/census/maintenance_application/`, `results/census/maintenance_refinement/` | documented assembly: values written in the manuscript from the named records | W+Q | R+P |
| S16 | S1 5.13, Table E | predicted growth of iJN1462 (Core2 biomass) | iJN1462 | `results/census/edd_growth_check/results.json`, `results/census/edd_growth_check/README.md` | documented assembly: values written in the manuscript from the named records | N + W | R |
| S17 | S1 5.14-5.15 | matched comparison replay; study phases and cost accounting | core and organism families | `results/census/validation_summary/summary.json`, `results/census/validation_campaign/`, `results/census/soundness_replay/` | documented assembly: values written in the manuscript from the named records | W+Q | R |
| S18 | S1 6.1, Table L (PRIMARY row) | frozen primary family core_glucose_floor_1e-06: fingerprints, J = 75, eps = binary double of 1e-6, TFA nests in FBA (944 variables, 399 rows, 433 indicators added) | PRIMARY | `results/census/fba_tfa_benchmark/manifest.json`, `results/census/fba_tfa_benchmark/family/`, `results/census/validation_campaign/frozen/core_tfa.json.gz`, `results/census/validation_campaign/frozen/core_fba.json.gz` | documented assembly: values written in the manuscript from the named records (hashes from the benchmark manifest) | - | R |
| S19 | S1 6.1, Table L (SENSITIVITY row) | declared sensitivity family core_glucose_floor_1e-06_debris0: H2Ot and ACALDt float debris set to exact zero together, nothing else | SENSITIVITY | `results/census/fba_tfa_benchmark/sensitivity_debris0/manifest_debris0.json`, `results/census/fba_tfa_benchmark/sensitivity_debris0/ADDENDUM.md`, `results/census/fba_tfa_benchmark/sensitivity_debris0/family/` | documented assembly: values written in the manuscript from the named records | - | R |
| S20 | S1 6.2, Table M (PRIMARY campaign) | run matrix and completion status, primary campaign | PRIMARY | `results/census/fba_tfa_benchmark/analysis/run_table.json`, `results/census/fba_tfa_benchmark/main/` | python scripts/census/benchmark/analysis/analyse_campaign.py --data-root data/archive --out-dir <new folder> | W+Q / U per cell | R |
| S21 | S1 6.2, Table M (SENSITIVITY campaign) | run matrix and completion status, sensitivity campaign | SENSITIVITY | `results/census/fba_tfa_benchmark/sensitivity_debris0/analysis/run_table_debris0.json`, `results/census/fba_tfa_benchmark/sensitivity_debris0/main/` | python scripts/census/benchmark/analysis/analyse_debris0.py --data-root data/archive --out-dir <new folder> | W / U per cell | R |
| S22 | S1 6.3, Table N (PRIMARY rows, incl. dagger cells) | FBA endpoints (Q) and TFA bounds; FRD7, SUCDi excluded at C = 36, 37 (dagger: October certificates) | PRIMARY | `results/census/fba_tfa_benchmark/final/october_exact_exclusions.json`, `results/census/fba_tfa_benchmark/final/ERRATUM_20261204.md`, `results/census/validation_targeted/protocol.json`, `results/census/validation_targeted/queries/core_tfa_C37_FRD7.json.gz`, `results/census/validation_targeted/queries/core_tfa_C37_SUCDi.json.gz`, `results/census/validation_targeted/proof_tools/`, `results/census/validation_summary/release/` | python scripts/census/benchmark/analysis/october_exact_exclusions.py --data-root data/archive --out-dir <new folder> | W+Q (FBA); W+Q+U (TFA) | R+P |
| S23 | S1 6.3, Table N (SENSITIVITY rows) | TFA bounds in the sensitivity family: 58/63 at C = 36 (Q exclusions FRD7, SUCDi), 60/71 at 37, 63/71 at 39 | SENSITIVITY | `results/census/fba_tfa_benchmark/final/final_table.csv`, `results/census/fba_tfa_benchmark/final/final_checks.json`, `results/census/fba_tfa_benchmark/sensitivity_debris0/analysis/identity_debris0.json` | python scripts/census/benchmark/analysis/final_table.py --data-root data/archive --out-dir <new folder> | W+Q (C = 36) / W+U | R+P |
| S24 | S1 6.4, Table O | final targeted diagnostic on six certified FBA supports (P399 W; P454, P455 Q; P407, P298, P394 U) | SENSITIVITY only | `results/census/fba_tfa_benchmark/final_diagnostic_debris0/MANIFEST.json`, `results/census/fba_tfa_benchmark/final_diagnostic_debris0/DONE.json`, `results/census/fba_tfa_benchmark/final_diagnostic_debris0/runs/`, `results/census/fba_tfa_benchmark/final/final_checks.json` | python scripts/census/benchmark/analysis/final_table.py --data-root data/archive --out-dir <new folder> | W / Q / U per row | R+P |
| S25 | S1 6.5, Table P | exact satisfiability recheck of the 14 stalled discovery queries | PRIMARY and SENSITIVITY rows | `results/census/fba_tfa_benchmark/final/satisfiable_recheck.json` | python scripts/census/benchmark/analysis/satisfiable_recheck.py --data-root data/archive --out-dir <new folder> | W | R |
| S26 | S1 6.6 | costs (shared machine, n = 1 per condition) | PRIMARY and SENSITIVITY | `results/census/fba_tfa_benchmark/analysis/costs_long.csv`, `results/census/fba_tfa_benchmark/analysis/timing_ratios.json`, `results/census/fba_tfa_benchmark/sensitivity_debris0/analysis/costs_long_debris0.csv` | python scripts/census/benchmark/analysis/analyse_campaign.py --data-root data/archive --out-dir <new folder>; python scripts/census/benchmark/analysis/analyse_debris0.py --data-root data/archive --out-dir <new folder> | - | R |
| S27 | S1 6.7, Table Q | unmet completion targets (28 primary runs not started, declared diagnostics not run, every censored run) | PRIMARY and SENSITIVITY | `results/census/fba_tfa_benchmark/main/`, `results/census/fba_tfa_benchmark/sensitivity_debris0/main/`, `results/census/fba_tfa_benchmark/final/FINAL_REPORT.md`, `results/census/fba_tfa_benchmark/final/ERRATUM_20261204.md` | documented assembly: values written in the manuscript from the named records | U | R |
| S28 | S1 7-8, Table A | earlier P. putida protocol; earlier maintenance and export analyses; maintenance unions in the predeclared family | iJN1462 | `results/census/maintenance_summary/summary.json`, `results/census/probe_transport/`, `results/census/maintenance_application/` | python scripts/census/figures/tableA_maintenance_unions.py --data-root data/archive --out-dir <new folder> | historical (as stated) | R |
| S29 | S1 9 (9.1-9.10) | earlier computational protocols (participation target, certificates, bounds, matched comparisons, whole-network tasks, exact refutation, rational queries, broader pools) | historical | `results/census/participation_study/`, `results/census/participation_benchmark/`, `results/census/participation_linear/`, `results/census/participation_conditioned/`, `results/census/rational_qualification_reduced/`, `results/census/rational_qualification_final/`, `results/census/brave_comparison/` | documented assembly: values written in the manuscript from the named records | historical (as stated) | R |
| S30 | S1 10.1-10.10, 10.12-10.14 | earlier results and their verification | historical | `results/census/participation_study/`, `results/census/participation_followup/summary.json`, `results/census/exact_summary/summary.json`, `results/census/exact_biology/`, `results/census/exact_proof_extension/`, `results/census/cofactor_union/`, `results/census/cofactor_absolute/`, `results/census/numerical_qualification/`, `results/census/floor_qualification/` | documented assembly: values written in the manuscript from the named records (Figs K-N draw the figures) | historical (as stated) | R+P |
| S31 | S1 10.11 | matched exact reasoning comparison: SCIP floating-point statuses at 1e-5 (N) for FRD7, FUM, SUCDi; exact queries at the stored binary 1e-6 certify FRD7 and SUCDi (Q), FUM unresolved | core_tfa (= PRIMARY benchmark family) | `results/census/validation_targeted/protocol.json`, `results/census/validation_targeted/queries/core_tfa_C37_FRD7.json.gz`, `results/census/validation_targeted/queries/core_tfa_C37_SUCDi.json.gz`, `results/census/validation_targeted/artifacts/`, `results/census/validation_summary/release/`, `results/census/validation_campaign/frozen/core_tfa.json.gz` | python scripts/census/benchmark/analysis/october_exact_exclusions.py --data-root data/archive --out-dir <new folder> | Q (FRD7, SUCDi), U (FUM), W (PFK) | R+P |

Notes on individual rows:

* **C01.** counts through C = 22 have checked exhaustion proofs; 23 and 24 rely on Z3 alone
* **C03.** floor_1e-3 records are in census_supporting_records
* **C04.** CPU times in S1 Table D come from the same ledgers
* **C05.** 1e-6 follows from agreement at 1e-7 and 1e-3 (monotone in eps), as the text states
* **C06.** Gurobi logs withheld (licence lines); statuses are in the JSON records
* **C08.** excludes those distributions only
* **C09.** records under soundness_followup/A_strict_tfa_margin/ (census_supporting_records, proofs in census_proof_artifacts)
* **C12.** Gurobi logs withheld; values are in results.json
* **C13.** transport and other multicompartment reactions constrained but uncounted (protocol, Amendment A1 also leaves demand reactions uncounted)
* **C14.** the database (13.6 GB) is not redistributed; pickled caches withheld and regenerable
* **C15.** copyrighted texts withheld; citations in S1 4.6
* **C16.** Gurobi logs of the counterexample withheld (licence lines)
* **C17.** Gurobi logs withheld; verdicts in the JSON records
* **C18.** comparator records under curation_pilot/comparator/
* **C19.** timings on a shared machine
* **C21.** timings on a shared machine; no general speedup claimed
* **C22.** EVIDENCE TRANSFER: the October queries (validation_targeted, core_tfa_C37_FRD7/SUCDi) are on the identical primary problem: frozen bundle 'data' equals 'original_data' in variables, constraints and indicators, the zero-elimination certificate makes 0 deductions and the benchmark's build_spec regenerates the identical 5,383 assertions; exclusion at C <= 37 implies exclusion at C = 36. The erratum (final/ERRATUM_20261204.md) supersedes the reports' 'no certified exclusion' statements
* **C23.** queries were reconstructed post hoc and tied to their runs by the recorded base SHA-256, cut counts and cut code; no query bytes were saved by the runs
* **C25.** counts from search pools that differ in classification and throughput, not rates
* **C26.** TRANSFER: the sensitivity family uses the frozen FBA family itself, so the certified FBA enumeration applies; TFA nests structurally in FBA (verified)
* **C27.** never transferred to the primary family; the primary exclusions come from the October certificates (C22)
* **C28.** proof files in census_proof_artifacts
* **C30.** not scripted in this release
* **C31.** see C13, C14
* **C32.** reads no record
* **C33.** the cross-check script reads iML1515_split.xml, which stoika does not ship
* **S02.** not scripted in this release
* **S03.** frozen protocol hash in curation_pilot/frozen_protocol.sha256
* **S06.** see C14
* **S07.** see C15
* **S10.** Gurobi variant logs withheld (licence lines)
* **S12.** the 392 inputs: 368 in census_validation_and_audit, 18 in census_records, 6 in census_fba_tfa_benchmark
* **S13.** the split of population A by scale (532/96/94) groups table.tsv rows by question and best route (Phase 1 review tables); the '21 decisions' of an earlier draft were runs, 26 is the question count
* **S14.** 4.88 GB of compressed VIPR certificates in census_proof_artifacts
* **S16.** see C12
* **S17.** ledgers per phase in census_supporting_records
* **S18.** never regenerate under another numerical stack; the frozen serialized coefficients are the reference
* **S19.** the change set is recorded and checked; FBA family shared with the primary
* **S22.** see C22 for the transfer argument; FUM at C = 37 stays unresolved (Z3 UNSAT only, cvc5 stopped at 45 s, no proof)
* **S23.** no October certificate exists for this family; FRD7, SUCDi unresolved at C = 37 there
* **S24.** manifest frozen before launch
* **S25.** satisfiable_recheck.json differs from a rerun only in its recorded run time
* **S27.** absence of runs documented by the ledgers and RUNNING/DONE markers
* **S29.** protocol documents: docs/census/publication_protocol.md
* **S31.** floating-point SCIP statuses are never promoted to exclusions

## 4. Commands that recompute values from the records

```bash
# S1 Appendix Section 5.9 (solver-free; 392 recorded inputs, 11,275 questions)
python scripts/census/analyze_numerical_reliability.py --data-root data/archive --out-dir <new folder> --questions
# its populations (722 and 771), by scale and decision type, and the 26 genome-scale questions
python scripts/census/summarise_numerical_reliability.py <new folder>
# Table N dagger cells: re-run Ethos on the two saved October proofs (about 6 s)
python scripts/census/benchmark/analysis/october_exact_exclusions.py --data-root data/archive --out-dir <new folder>
# benchmark analysis, Tables M, O, P and Figs O, P (order in scripts/census/benchmark/README.md)
python scripts/census/benchmark/analysis/final_table.py --data-root data/archive --out-dir <new folder>
```

Section 5.9, run on the deposited records: once the public folder names in its
three evidence columns are mapped back to the recorded names
(`scripts/census/recorded_names.json`), the new `table.tsv` equals the
recorded one except one cell, which names the replay contract under its
public configuration folder (`configs/census/soundness_replay/`) instead of the
recorded dated folder; all counts reproduce exactly, and all 1,366 numbers of
`summary.json` are unchanged. The other differences in `summary.json` are its
`generated_utc`, the script name, folder names inside path strings and the
SHA-256 of 59 of the 392 inputs: those 59 members carry the documented path
substitutions (`docs/census/DATA.md`), and `path_scrub_map.json` maps each
deposited SHA-256 to the recorded one. `--questions` adds `questions.tsv`, one
row per question with its outcome per evidence route, and
`summarise_numerical_reliability.py` turns it into the populations of the S1
Appendix text (`populations_summary.json`): A, exact or analytic evidence, 722
checked (532 constructed controls, 96 core-model and 94 whole-genome
questions); B, any independent route, 771; the 49 questions in B and not in A;
and the 26 whole-genome minimum and infeasibility questions, 13 of them
checked. Its four tables are identical to the tables the S1 Appendix numbers
were checked against. The same populations are also sums of recorded keys: 722 = 621 + 94 + 7 is
`questions_by_decision_type_and_best_route` `ALL|exact` plus `ALL|analytic`;
771 = 649 + 112 + 10 adds every other route except `ALL|none`; the 108
genome-scale questions (1 + 103 + 4) are `questions_by_scale_and_decision_type`
`whole genome|ALL`; the 26 genome-scale minimum or infeasibility questions
are its `whole genome|infeasibility` (16) and `whole genome|minimum_bound` (10).

Table N dagger: FRD7 and SUCDi are certified excluded from every TFA
(δ = 0) support of size at most 37 of the primary family by the October direct
queries (`results/census/validation_targeted/`, S1 Appendix Section 10.11).
These queries were posed on the same problem as the benchmark's primary family:
the frozen bundle's `data` equals its `original_data` in variables, constraints
and indicators, the zero-elimination certificate makes no deduction and the
benchmark's own construction regenerates the identical 5,383 assertions
(`final/october_exact_exclusions.json`). The certificate at C = 37 therefore
also covers C = 36. It is not transferred to the sensitivity family, whose
C = 36 exclusions rest on their own fixed-support certificates (P454, P455).
FUM at C = 37 remains unresolved (Z3 infeasible only; cvc5 stopped at 45 s,
no proof). The benchmark's earlier reports are corrected by
`final/ERRATUM_20261204.md`, which takes precedence.

Benchmark analysis, run on the deposited records (5 December 2026, the eleven
scripts in the order of `scripts/census/benchmark/README.md`, a fresh
`--out-dir`): every script returns 0 and 33 of the 45 products are byte-identical
to the deposited ones. The other twelve differ only in dates (the eight PDF
files), a recorded run time (`final/satisfiable_recheck.json`), one note string
(`analysis/run_table.json`), one source string that names the release's folder
(`analysis/biochemistry.json`) and, in `final/october_exact_exclusions.json`,
time stamps, Ethos run times, path strings, the digest of the shipped script
and the digests of four `events.jsonl` inputs that carry the documented path
substitutions. Every number, status and verdict is identical.

Other transfers of evidence used by the paper: an exclusion in FBA remains an
exclusion under loopless or TFA constraints when the constrained family nests
structurally in the FBA family (checked before reuse; for the benchmark, every
FBA row and bound is present verbatim in the TFA family); an exclusion at size
limit C holds at every smaller limit and at every larger activity threshold on
the same problem; a witness must be re-checked after constraints are added.
Exclusions within a restricted allowed set are never transferred to a larger
set.

## 5. What needs a solver or a download

* **Gurobi licence** (a free academic or a commercial one; the size-limited
  licence bundled with `gurobipy` 12.0.3 expired on 23 November 2026): the
  numerical comparator (S1 Appendix 5.3, Table C), the growth predictions
  (S1 Table E), the curation-pilot growth checks, the example, tutorials 01
  and 02, and every new enumeration or union run. Gurobi logs are not deposited (they carry
  licence lines); every status and bound a claim uses is in the JSON records.
* **Z3, cvc5, Ethos** (open source, `docs/census/TOOLCHAIN.md`): any new exact
  query, including the unresolved FUM query at C = 37 and the benchmark
  campaigns (up to 6 h each). Re-running a benchmark campaign also needs the
  numerical stack its family was frozen with (NumPy 2.3.3 with its default BLAS
  threading), because each run rebuilds the family and compares it with the
  frozen one bit for bit; never regenerate a frozen family under another stack.
* **Exact SCIP 10.0.2 with VIPR**: re-solving or re-checking the 41 VIPR
  certificates of S1 Appendix Section 5.10 (the certificates are deposited).
* **RB-TnSeq Fitness Browser database** (figshare
  doi:10.6084/m9.figshare.34741677.v1, file 70472373, MD5
  8f0a294b5f76c69530a1a88b0d44041f, CC BY 4.0): re-running the held-out
  evaluation (Fig 6c, S1 Table J). The reported values are in the records.
* **`models/e_coli/iML1515_split.xml`** (BiGG; not shipped): re-running the
  SBML cross-check of S1 Appendix Section 5.4; its result is deposited.

## 6. Code that produced the records and this release

The records were produced in the authors' working repository between
September and November 2026. Each record names the scripts it ran with their
SHA-256 (`source_sha256` and similar fields). The release copies were compared
with those recorded states, file by file, for 50 record groups
(521 pairs of record group and recorded file):

| relation of the release file to the recorded bytes | pairs |
|---|---|
| equivalent wording-only | 263 |
| identical | 118 |
| equivalent output | 51 |
| not shipped | 49 |
| producing bytes not preserved | 20 |
| not recorded | 17 |
| changed text | 1 |
| changed behaviour | 1 |
| equivalent output (I/O options added) | 1 |

"identical" means the same bytes; "equivalent wording-only" means the
recorded bytes with only the release's folder, file and package names changed;
"equivalent output" means a different state that produces the same outputs on
the records. "Changed behaviour" is one file: the benchmark's witness
validator, whose recorded hash is its preparation-stage version, while the
release ships the state committed before the main campaign, which uses the
frozen binary value of the activity threshold for queries, proofs and level W
alike. "Changed text" is the curation-pilot protocol, which ships with its
amendment A2 and the frozen held-out plan added after the recorded state.
"Producing bytes not preserved" marks scripts that were edited between runs
before their first commit, so the recorded hash names bytes that no longer
exist; "not recorded" marks record groups that name no code hash; "not
shipped" marks recorded files that this release does not include (drivers and
one-off probes of earlier phases). None of these affects a figure or table
script, which redraws from records and was checked against the Word masters
image by image.

After that comparison (4 December 2026) the release changed recorded code in
three ways, none of which touches a computation. The run scripts that load
Z3, cvc5, clingo or PySCIPOpt (`census_series.py`, both
`census_validation_worker*.py`, `run_cofactor_union_study.py`,
`run_curation_pilot.py`, `run_exact_biology.py`, `run_exact_biology_reduced.py`,
`run_genome_closure.py`, `run_glcd_minimum.py`, `run_support_count.py` and the
benchmark's `bench_common.py`) find these packages through
`scripts/census/census_toolchain.py` instead of the authors' `/tmp` folders,
and `configs/census/support_count.json` and `genome_closure.json` name the
toolchain folder (`exact-deps`, `scip-deps`) instead of a path, so their
SHA-256 differs from the one their records name. The S1 Appendix Section 5.9
reanalysis gained `--questions` and refuses inputs that are not deposited
records; its recorded outputs are reproduced unchanged. The figure library
accepts a deposited copy that the archive's scrub map links to a pinned file.
