# CENSUS curation pilot

The pre-registered model-curation pilot on *P. putida* iJN1462 (Fig 6, Table 2,
Tables G–K). The protocol is `docs/census/curation_pilot_protocol.md`
and the results are summarised in `docs/census/curation_pilot_results.md`.
Commands run from the repository root and write under
`results/census/curation_pilot/`.

1. Design (candidate tasks, minimum sizes, corrections):
   `python scripts/census/pilot_design_putida.py <stage>` with the stages
   `prepare`, `growth`, `task`, `kstar-all`, `correction`, `scan` in that order.
2. The frozen protocol (`frozen_protocol.json` and its `.sha256`) fixes the cases.
   For each case id it lists, run the declared stage chain (wild type, minimum,
   union, corrected and counterfactual mutants, comparator, the single extended
   minimum retry), each stage in its own process:
   `bash scripts/census/run_curation_pilot_pipeline.sh <case_id>`
   (it calls `scripts/census/run_curation_pilot.py` per stage and stops
   on any unexpected exit code; exit 75 means the pilot wall limit was reached
   and the item is recorded as unresolved).
3. Blind held-out evaluation: `python scripts/census/heldout_curation_pilot.py`.

Fig 6 is redrawn from these records by
`python scripts/census/figures/fig6_curation_pilot.py`.
