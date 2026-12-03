# Media

Each medium file is listed with the models it was curated for and is applied
to. Bounds are by exchange-reaction id; `*_doc.md` files give the sources and
the judgement calls.

| file | fits | applied by |
|---|---|---|
| `e_coli/m9_glucose.json` (sources: `e_coli/m9_glucose_doc.md`) | iJO1366 (`models/e_coli/iJO1366/`) and other genome-scale E. coli models with BiGG exchange ids | `scripts/strata/benchmark/arch_medium.py` |
| `yeast/yeast9_shipped_bounds.json` | Yeast8.3.4 as curated for yETFL (`models/yeast/yeast8.3.4/`): the 16 uptake bounds shipped with yeast-GEM, transcribed | `scripts/strata/benchmark/arch_medium.py` |
| `human/rpmi1640.json` | Recon3D (`models/human/recon3d/`) | `scripts/strata/benchmark/arch_medium.py` |
| `diets/manifest.json` | the 100 AGORA2 models of the cohort (Western and high-fibre diets) | `scripts/strata/cohort/acquire_conditions.py` downloads the files it lists into `diets/` and checks each SHA-256; the diet files are not distributed |

The E. coli core model of Listing S1 and the tutorials sets its bounds in code
(`examples/strata/medium_bounds.py`).
