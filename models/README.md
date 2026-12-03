# Bundled models and data

The stoika licence (Apache-2.0) covers the software. The files below are
third-party data or derived from it and keep their own terms; `NOTICE` carries
the attribution texts. SHA-256 digests are of the files as bundled.

Each model has its own folder, `models/<organism>/<model>/`, holding
everything that model needs: `model.json` (COBRApy JSON) or `model.xml`
(SBML), its thermodynamic
data, `compartments.json` (pH, ionic strength, membrane potential and
concentration bounds per compartment), its metabolite lexicon and
`PROVENANCE.json` (the acquisition record: upstream URLs, versions and
digests). Media are in `data/media/` (`data/media/README.md` says which models
each one fits); test fixtures are in `tests/data/`. Models, thermodynamic and
compartment data, lexicons and media are bundled byte for byte as curated by
the authors; only the text records (`PROVENANCE.json`, `*_doc.md`) were
edited (local paths removed, paths updated to this layout). iCHO3K's
`model.xml` is the published SBML with BiGG and MetaNetX 4.5 identifiers
added to its species and nothing else changed; its `PROVENANCE.json` and
`README.md` are generated. "Licence not
recorded" means that no licence for that specific file was found in the
provenance records.

| file | what | source | version | licence | sha256 |
|---|---|---|---|---|---|
| `data/media/diets/manifest.json` | acquisition manifest (URLs, digests) of the cohort media | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `48571f4107634dd6c38961d50985b2b6c89a1f4111a1639f6502fafe6b01fb23` |
| `data/media/e_coli/m9_glucose.json` | M9 glucose medium for iJO1366 | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `33e65b2a3eb443ad4dbf823826bc49b14d1e6ca2dc737e9f1e761a85c3b7f3a6` |
| `data/media/e_coli/m9_glucose_doc.md` | its sources | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `0c3cb51ef48e301e9b355750a3ea795a41b421830b45addee08361f48593bd27` |
| `data/media/human/rpmi1640.json` | RPMI-1640 medium for Recon3D | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `4531e93919d40f2b2de5979f68c1d635ead92a8ffb969732bb75a683ca7b628e` |
| `data/media/pseudomonas/minimal.json` | P. putida minimal medium (CENSUS) | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `4bbddd4f8da59399fbf668b11e655e9f70cffae5e5abaef8dc6cabf10b96176a` |
| `data/media/pseudomonas/minimal_doc.md` | its sources | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `5b02851c268c10a6e8673d5c5da8874c4df533a602c6b37cfda8aecb8b386fd9` |
| `data/media/shewanella/minimal.json` | S. oneidensis minimal medium (CENSUS) | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `30e5143c8da8d78aef43f45dd1f92eeb94684af20127d01984f3d04a05d804cf` |
| `data/media/shewanella/minimal_doc.md` | its sources | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `7c5983358b5f65f68facb8401f9b3f188d868d3336e6909eee70629e1c69400f` |
| `data/media/yeast/yeast9_shipped_bounds.json` | the 16 uptake bounds shipped with yeast-GEM yeast9, transcribed | yeast-GEM https://github.com/SysBioChalmers/yeast-GEM (yeast9 model file) | yeast9 | CC-BY-4.0 (yeast-GEM repository licence, checked 2026-12-03) | `83a40f75983d3e9a9533edccf9f2525e434d141a2c340bd87e89f666d7ad5863` |
| `models/cho/iCHO3K/PROVENANCE.json` | acquisition record for iCHO3K | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `6f64a814d25187d491a7260bb6c37d2242bc5f16860c0110dbb531182e47dbbf` |
| `models/cho/iCHO3K/README.md` | what the iCHO3K folder holds and how to load it | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `b6024ef4d2186051039ebb2bceb1988c4b8f400d1dd0de6e02f77b171d85794b` |
| `models/cho/iCHO3K/compartments.json` | CHO compartment data (nine compartments, with im) | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `512931f451d65d0bc97a790d4658cdf79f45c81b3f5f7094d435e1f9653d37e5` |
| `models/cho/iCHO3K/model.xml` | iCHO3K, published generic unblocked model (SBML), with BiGG and MetaNetX 4.5 identifiers added | https://github.com/LewisLabUCSD/iCHO3K, iCHO3K/Model/iCHO3K_cho_generic_unblocked.xml (Di Giusto et al. 2026, doi:10.1016/j.cels.2026.101574); annotations added with libsbml (MetaNetX 4.5, CC-BY-4.0) | commit ec770bf2cef78df8a0cce427265db11273eba967 | CC-BY-4.0 | `cd9efba08e68048eec8e36dbc5c41f0c666a3e4235dc7c71dc19c1ff79e4953d` |
| `models/cho/iCHO3K/thermo.json` | eQuilibrator-derived thermodynamic data for iCHO3K (resolver v4 + MetaNetX 4.5) | generated in the authors' working repository with eQuilibrator (Beber et al. 2022, doi:10.1093/nar/gkab1106); identifiers from MetaNetX 4.5 (CC-BY-4.0) | resolver v4, commit dc93157a | values derived by the authors with eQuilibrator, whose software (equilibrator-api, equilibrator-cache, component-contribution) is MIT-licensed (PyPI metadata, checked 2026-12-03); identifiers from MetaNetX 4.5 (CC-BY-4.0); see NOTICE | `55b3c73b17ef6d06181dd83305a3d3352fd8460aa07f6c6443ea4ccf48bb9827` |
| `models/e_coli/e_coli_core/compartments.json` | E. coli compartment data | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `8260cd57c8426668e6402797bb9fa8e4cbd692bba095fc2521852f61ca5dd935` |
| `models/e_coli/e_coli_core/lexicon.csv` | E. coli core metabolite lexicon | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `32509914dd2088212918095e691d405403068a2dfd26327410638e4cf126e83f` |
| `models/e_coli/e_coli_core/model.json` | E. coli core model (Listing S1) | BiGG Models, https://bigg.ucsd.edu (exact download not recorded) | not recorded | BiGG Models terms (educational, research and non-profit use; https://bigg.ucsd.edu/license, checked 2026-12-03; see NOTICE) | `97c6e9116d0f7d3be1c41fe14e5741a702e875be3ff26ed41e2a2a062d5db5da` |
| `models/e_coli/e_coli_core/thermo.json` | eQuilibrator-derived thermodynamic data for the E. coli core model | generated in this repository with eQuilibrator (Beber et al. 2022, doi:10.1093/nar/gkab1106) by stoika-build-thermodb-from-equilibrator | not recorded | values derived by the authors with eQuilibrator, whose software (equilibrator-api, equilibrator-cache, component-contribution) is MIT-licensed (PyPI metadata, checked 2026-12-03); see NOTICE | `b9ebd565f6e312234e0ac6d7a1f7f9655aa96621221f6b408beffa816d4fba55` |
| `models/e_coli/iJO1366/PROVENANCE.json` | acquisition record for PUB_EC | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `156fcae3cd08ab3f4943a7db0afe3dbd8a39045fc1afbd898a587e98101b7e0a` |
| `models/e_coli/iJO1366/compartments.json` | iJO1366 compartment data as published with ETFL | ETFL repository https://github.com/EPFL-LCSB/etfl, commit accb0325 (Salvy and Hatzimanikatis 2020, doi:10.1038/s41467-019-13818-7) | commit accb032560c71904f526b3fa27601a6f1f91a4ad | Apache-2.0 (licence of the ETFL repository that holds the data; no separate data licence found, checked 2026-12-03) | `021227f679712eda741d9d417e9e39409088c7d98ed1829bfe6cddffcbb83747` |
| `models/e_coli/iJO1366/lexicon.csv` | iJO1366 metabolite lexicon as published with ETFL | ETFL repository https://github.com/EPFL-LCSB/etfl, commit accb0325 (Salvy and Hatzimanikatis 2020, doi:10.1038/s41467-019-13818-7) | commit accb032560c71904f526b3fa27601a6f1f91a4ad | Apache-2.0 (licence of the ETFL repository that holds the data; no separate data licence found, checked 2026-12-03) | `504dd789f439739cd95cb60449e17c16bd026714d285f79c321b3b24e91c7a1b` |
| `models/e_coli/iJO1366/model.json` | iJO1366 as published with ETFL, canonical JSON | ETFL repository https://github.com/EPFL-LCSB/etfl, commit accb0325 (Salvy and Hatzimanikatis 2020, doi:10.1038/s41467-019-13818-7) | commit accb032560c71904f526b3fa27601a6f1f91a4ad | Apache-2.0 (licence of the ETFL repository that holds the data; no separate data licence found, checked 2026-12-03) | `60f4f6b87bbed1289441818069ef316339544314fe42508bd4905d3892ccc193` |
| `models/e_coli/iJO1366/thermo.thermodb` | thermodynamic database DB_AlbertyUpdate (pyTFA format) | ETFL repository https://github.com/EPFL-LCSB/etfl, commit accb0325 (Salvy and Hatzimanikatis 2020, doi:10.1038/s41467-019-13818-7) | commit accb032560c71904f526b3fa27601a6f1f91a4ad | Apache-2.0 (licence of the ETFL repository that holds the data; no separate data licence found, checked 2026-12-03) | `5cebea39ce102a16c750ee0c613099a1ad274d3293ee83b1203428df2d41eef0` |
| `models/e_coli/iML1515/lexicon.csv` | E. coli metabolite lexicon (byte-identical to the iJO1366 one) | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `504dd789f439739cd95cb60449e17c16bd026714d285f79c321b3b24e91c7a1b` |
| `models/e_coli/iML1515/model.json` | iML1515 (CENSUS: E. coli genome-scale model) | BiGG Models, https://bigg.ucsd.edu (Monk et al. 2017, doi:10.1038/nbt.3956; exact download not recorded) | not recorded | BiGG Models terms (educational, research and non-profit use; https://bigg.ucsd.edu/license, checked 2026-12-03; see NOTICE) | `5f3584011a2c0dc0355885c86fb27e1e4614ba56e371efc279b78e3c0eafc922` |
| `models/e_coli/iML1515/thermo.json` | eQuilibrator-derived thermodynamic data for iML1515 (the digest the CENSUS records name) | generated in this repository with eQuilibrator (Beber et al. 2022, doi:10.1093/nar/gkab1106) by stoika-build-thermodb-from-equilibrator | not recorded | values derived by the authors with eQuilibrator, whose software (equilibrator-api, equilibrator-cache, component-contribution) is MIT-licensed (PyPI metadata, checked 2026-12-03); see NOTICE | `e716f2f91de0b720b2dec060c4abf0c5ecc820497ffa2dfeb84e43e4a08b436c` |
| `models/human/recon3d/PROVENANCE.json` | acquisition record for PUB_HS | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `1c748d1a11e5ad3aa29435858eee40081a084e1369cf7e3f10d921e6c83f2589` |
| `models/human/recon3d/compartments.json` | redHUMAN compartment data, converted | redHUMAN https://github.com/EPFL-LCSB/redhuman, commit 323b0032 (Masid et al. 2020, doi:10.1038/s41467-020-16549-2); Recon3D (Brunk et al. 2018) | commit 323b00324d697e6df120f127ca55ca0cf0386aea | Apache-2.0 | `39da6b9fe5bf9af1003184c8f8f5bcfaba786bd17bfc994eac3900d961eba1a7` |
| `models/human/recon3d/lexicon.csv` | Recon3D lexicon (metSEEDID), converted | redHUMAN https://github.com/EPFL-LCSB/redhuman, commit 323b0032 (Masid et al. 2020, doi:10.1038/s41467-020-16549-2); Recon3D (Brunk et al. 2018) | commit 323b00324d697e6df120f127ca55ca0cf0386aea | Apache-2.0 | `b4c263b4f0dd94dad13830242c54d11ffbd12a50f67ebd8a1a188f76e8514523` |
| `models/human/recon3d/model.json` | thermodynamically curated Recon3D (redHUMAN), canonical JSON | redHUMAN https://github.com/EPFL-LCSB/redhuman, commit 323b0032 (Masid et al. 2020, doi:10.1038/s41467-020-16549-2); Recon3D (Brunk et al. 2018) | commit 323b00324d697e6df120f127ca55ca0cf0386aea | Apache-2.0 | `0926a84bd72f5a49b27f0cc9976b7b7858670ae98fa48e2e839845dfeacc066b` |
| `models/human/recon3d/thermo.json` | redHUMAN Recon3D thermodynamic data (thermoData_Recon3.mat), converted | redHUMAN https://github.com/EPFL-LCSB/redhuman, commit 323b0032 (Masid et al. 2020, doi:10.1038/s41467-020-16549-2); Recon3D (Brunk et al. 2018) | commit 323b00324d697e6df120f127ca55ca0cf0386aea | Apache-2.0 | `ba67299d87f89cc76932c9247d21b48da184093150b17b115432c9e7fade63fd` |
| `models/pseudomonas/iJN1462/PROVENANCE.json` | acquisition record for iJN1462 | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `17ed0152d086f1bd7124cb27060a758ec3e1d12c65f5ee6aa4db215cd11d39ac` |
| `models/pseudomonas/iJN1462/compartments.json` | P. putida compartment data | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `bf4fcaee3dcc69da88b811ef849a37d6a4037d96878cbbfaf104132ff62f5259` |
| `models/pseudomonas/iJN1462/model.xml` | iJN1462 (CENSUS: P. putida KT2440), SBML as acquired; also the CENSUS working copy | Nogales et al. 2020, doi:10.1111/1462-2920.14843, supporting information EMI-22-255-s003.xml (open-access mirror PMC7078882); see PROVENANCE.json | as published (2020) | CC BY-NC (licence of Nogales et al. 2020, PMC7078882, as recorded by Europe PMC, checked 2026-12-03; non-commercial use with attribution; see NOTICE) | `e8a3f46b207763b40188ee64bcc7fc9da0043c2b226a39ec3be268567ccc5b38` |
| `models/pseudomonas/iJN1462/model_curated.xml` | iJN1462 curated by scripts/census/_curate_ijn1462.py: two species given their compartment, BiGG annotations patched, compartments remapped to c/p/e (read by the CENSUS organism series; the thermodynamic data were built from it) | derived in this repository from iJN1462.xml | - | CC BY-NC (licence of Nogales et al. 2020, PMC7078882, as recorded by Europe PMC, checked 2026-12-03; non-commercial use with attribution; see NOTICE); the curation is an adaptation under the same terms | `9c1459d7d6af54e6983c436045a9645255b55fde83980d5c1fb3bcd795cddf7c` |
| `models/pseudomonas/iJN1462/thermo.json` | eQuilibrator-derived thermodynamic data for iJN1462 | generated in this repository with eQuilibrator (Beber et al. 2022, doi:10.1093/nar/gkab1106) | not recorded | values derived by the authors with eQuilibrator, whose software (equilibrator-api, equilibrator-cache, component-contribution) is MIT-licensed (PyPI metadata, checked 2026-12-03); see NOTICE | `317add2db9e82c35b83806af18e5195375765741292b8581cff2499e6a48037c` |
| `models/shewanella/iSO783/compartments.json` | S. oneidensis compartment data | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `8239aef2c26309076d6d932300ed776f156fe76f7069e043aa214cebbf675d8c` |
| `models/shewanella/iSO783/model.xml` | iSO783 (CENSUS organism series: Shewanella oneidensis MR-1), BiGG ids patched | opencobra/m_model_collection (Pinchuk et al. 2010, doi:10.1371/journal.pcbi.1000822); annotations added in this repository by stoika-annotate-model | not recorded | CC BY (licence of Pinchuk et al. 2010, PMC2891590, as recorded by Europe PMC, checked 2026-12-03; m_model_collection redistributes it under the model's original licence; see NOTICE) | `b23caaa62cac5410ea34518fcdc278021405bffd5eed43ef759cf795d5ae5f7c` |
| `models/shewanella/iSO783/thermo.json` | eQuilibrator-derived thermodynamic data for iSO783 | generated in this repository with eQuilibrator (Beber et al. 2022, doi:10.1093/nar/gkab1106) | not recorded | values derived by the authors with eQuilibrator, whose software (equilibrator-api, equilibrator-cache, component-contribution) is MIT-licensed (PyPI metadata, checked 2026-12-03); see NOTICE | `7dde8452da69f5d37b828cd89f7db114fdb18c748e50b329e80af827ae57bea1` |
| `models/yeast/yeast8.3.4/PROVENANCE.json` | acquisition record for PUB_SC | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `5028111e07b52b9fffc721cc59f7facfed8ca505b91b1fc27d4f9d2ccc1f8eea` |
| `models/yeast/yeast8.3.4/compartments.json` | yETFL compartment data, potentials resolved | yETFL dataset, Zenodo doi:10.5281/zenodo.4778047 (Oftadeh et al. 2021); parent yeast-GEM v8.3.4 | dataset v2; Yeast8.3.4 | CC-BY-4.0 | `cfb3c43e7c77c7965cf2deb31f40a5a78bd742653780ee0a359a6ecf0288a5b5` |
| `models/yeast/yeast8.3.4/model.json` | Yeast8.3.4 as curated for yETFL, canonical JSON | yETFL dataset, Zenodo doi:10.5281/zenodo.4778047 (Oftadeh et al. 2021); parent yeast-GEM v8.3.4 | dataset v2; Yeast8.3.4 | CC-BY-4.0 | `377cc14c0868f981baad67886f40bcc063f8c718c8af89fdc40f65d00180651a` |
| `models/yeast/yeast8.3.4/thermo/compartment_data_as_deposited.json` | yETFL compartment data as deposited | yETFL dataset, Zenodo doi:10.5281/zenodo.4778047 (Oftadeh et al. 2021); parent yeast-GEM v8.3.4 | dataset v2; Yeast8.3.4 | CC-BY-4.0 | `3b96940ad301622309758d501ac1276cfa90e1c6063d77d0d328868318e99dcb` |
| `models/yeast/yeast8.3.4/thermo/lexicon.csv` | yETFL metabolite lexicon as deposited | yETFL dataset, Zenodo doi:10.5281/zenodo.4778047 (Oftadeh et al. 2021); parent yeast-GEM v8.3.4 | dataset v2; Yeast8.3.4 | CC-BY-4.0 | `fa6ee9f37f17483ed833f4808243e47b928b09731e423f077cf0bb89a198ba7a` |
| `models/yeast/yeast8.3.4/thermo/thermo.json` | yETFL thermodynamic database, converted to JSON | yETFL dataset, Zenodo doi:10.5281/zenodo.4778047 (Oftadeh et al. 2021); parent yeast-GEM v8.3.4 | dataset v2; Yeast8.3.4 | CC-BY-4.0 | `4b3db186507233d0a1f8f91366fd3987110822e3c8c78caaff89af73167dbd87` |
| `models/yeast/yeast8.3.4/thermo/thermo_data.thermodb` | yETFL thermodynamic database (pyTFA format) | yETFL dataset, Zenodo doi:10.5281/zenodo.4778047 (Oftadeh et al. 2021); parent yeast-GEM v8.3.4 | dataset v2; Yeast8.3.4 | CC-BY-4.0 | `85e71dff3da5276faad09ea2cf11ef755235a3a389b0c9c425ab3e3e819c4dcc` |
| `tests/data/compartment_data/cho.json` | CHO compartment data (tests) | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `f0c05701029e648bb654a01cb845df8183e7c861356ada2ec97c4812f16e034c` |
| `tests/data/compartment_data/human.json` | human compartment data | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `6b400faceea3779622a148dc3be5cfde223b72c4bc1d9b3d1d58f94879281ade` |
| `tests/data/compartment_data/yeast.json` | yeast compartment data | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `07984230b964a92928699e966983c9d33b36a887571570d7cfe2b3b7ebf36051` |
| `tests/data/e_coli_core.json` | E. coli core model, test copy (COBRApy JSON) | BiGG Models, https://bigg.ucsd.edu (exact download not recorded) | not recorded | BiGG Models terms (educational, research and non-profit use; https://bigg.ucsd.edu/license, checked 2026-12-03; see NOTICE) | `035dd9f377bcfaf4a2420cdba009c6e3213e0bef67e9da365e968a6de7b60390` |
| `tests/data/e_coli_core.xml` | E. coli core model, test copy (SBML) | BiGG Models, https://bigg.ucsd.edu (exact download not recorded) | not recorded | BiGG Models terms (educational, research and non-profit use; https://bigg.ucsd.edu/license, checked 2026-12-03; see NOTICE) | `b4db506aeed0e434c1f5f1fdd35feda0dfe5d82badcfda0e9d1342335ab31116` |
| `tests/data/lexicon_matching_no_metabolite.csv` | test fixture | this repository (authors' curation, cited sources in the file's documentation) | - | Apache-2.0 (stoika) | `baf696635192493b34cac3de7e78b668acd18ac1af483c85bd0da390669d8b93` |

## Compartment data

pH, ionic strength, membrane potential and concentration bounds per
compartment, curated by the authors from the literature. The DOIs below are
the sources cited for each file (the human file reuses the mammalian pH,
ionic-strength and concentration values documented for CHO):

* `models/e_coli/e_coli_core/compartments.json`: doi:10.1016/0022-2836(91)90212-O, doi:10.1038/nchembio.186, doi:10.1128/JB.00615-07
* `tests/data/compartment_data/yeast.json`: doi:10.1016/j.bbabio.2017.06.005, doi:10.1021/cr500448t, doi:10.1089/ars.2009.2996, doi:10.1091/mbc.e04-11-0973, doi:10.1099/mic.0.022038-0, doi:10.1111/j.1742-4658.2009.07517.x, doi:10.1146/annurev.biochem.73.011303.074134, doi:10.1152/physrev.2001.81.1.1, doi:10.1186/1475-2859-10-S1-S6
* `tests/data/compartment_data/human.json`: doi:10.1016/j.bbrc.2004.11.105, doi:10.1016/j.ceca.2008.01.005, doi:10.1073/pnas.95.12.6803, doi:10.1146/annurev-physiol-012110-142317, doi:10.1529/biophysj.107.122762
* `models/cho/iCHO3K/compartments.json`: doi:10.1016/j.bbamem.2011.12.026, doi:10.1016/j.bbrc.2004.11.105, doi:10.1016/j.ceca.2008.01.005, doi:10.1073/pnas.95.12.6803, doi:10.1146/annurev-physiol-012110-142317, doi:10.1529/biophysj.107.122762

The publication models use the compartment table of their deposit
(`models/*/*/compartments.json`); the yeast deposit's table as published is
kept next to its thermodynamic data.

## Not bundled

* The 100 AGORA2 reconstructions of the cohort (VMH AGORA2 version 2.01;
  Heinken et al. 2023; the AGORA2 repository is MIT-licensed, Copyright (c)
  2022 VirtualMetabolicHuman). They are in the data archive
  (`data/archive/README.md`); the acquisition scripts in
  `scripts/strata/cohort/` can also download and convert them, and the
  registries in `configs/strata/cohort/{pilot,original,scale}/cohort_registry.json` pin every
  entry.
* The AGORA2 diet files (`WesternDietAGORA2.txt`, `HighFiberDietAGORA2.txt` and
  their 2017 versions, opencobra/COBRA.papers commit 66cd3db6), the COBRA
  Toolbox `useDiet.m` and its diet tutorial (GPL-3.0-or-later): recorded by URL
  and SHA-256 in `data/media/diets/manifest.json` and downloaded by
  `scripts/strata/cohort/acquire_conditions.py`.
* Raw upstream deposits (MATLAB files, publisher supplements); their URLs and
  digests are in the bundled `PROVENANCE.json` files.
