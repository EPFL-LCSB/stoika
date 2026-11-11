# CENSUS model-curation pilot: results (4 November 2026)

**Pre-registration.** Protocol: `docs/census/curation_pilot_protocol.md`, approved 3 November 2026, with amendments A1 and A2. The frozen protocol has sha256 `ac46b87e…` and was pushed in commit `a0a10115` before any run. The held-out plan has sha256 `2ed29fdc…`, pushed in `4bd1b13c` before unblinding. Amendment A2 was pushed in `189e4dd5` before the relaunch.

**Evidence:** `results/census/curation_pilot/`, in particular `summarize/summary.json`, `monitor/digest.json`, `heldout/eval/decision_condition4.json` and `heldout/case_tests/case_tests.json`.

**Run summary.** Eight pipelines (six primary, two secondary) finished in 20.0 h of the 48 h clock, counting the stopped first run. There were no incidents: 4,619 witness–refutation pairs and 38 Z3-only verdicts were checked, with no contradiction and no disagreement between engines.

## 1. Decision under §7

No case meets all four conditions, so the pre-registered rule points to its second option: the pilot is reported within the existing paper.

| Case | 1. supported correction | 2. not reported for this model | 3. completeness changes the decision | 4. blind held-out improvement |
|---|---|---|---|---|
| *E. coli* gpsA | yes (GLYK off on glucose) | yes | no: every tested fix is certified | not testable (no Keio mutant) |
| *E. coli* folD | yes (FTHFLi off, GARFT forward) | partly (Weaver 2014) | **yes**: the first-found fix leaves an exact 10-reaction methylglyoxal bypass | not testable |
| *E. coli* prs | yes (R1PK off) | flagged for older models | no | not testable |
| *P. putida* carAB | yes (CBMKr catabolic) | yes for iJN1462 (mechanism known in *E. coli* models) | no: the first-found fix (CBMKr) is the same and is certified | **yes**: 146 false-viability pairs fixed, 0 new false lethals, ΔMCC +0.0212, above all 1,000 random edits (Holm p = 0.005) |
| *P. putida* proB | yes (ORNCD off, from the literature) | yes | **yes**: ORNCD off leaves an exact 22-reaction bypass through NACODA | no: the correction fixes nothing; the NACODA extension fixes 70 but creates 70 new false lethals on robust labels (79 on all labels) |
| *E. coli* carA/carB (control) | yes (CBMKr catabolic + OXAMTC off) | known (GrowMatch) | **yes**: the published single fix (CBMKr only; Orth & Palsson 2012) leaves an exact 42-reaction bypass through OXAMTC and the allantoin/purine pathway | control, not eligible |

## 2. Certified results per case (exact; floor 10⁻³; counted single-compartment reactions; full model)

| Case | k* (qualified) | Route at k* (exact witness) | Pre-registered correction | First-found fix | Corrected wild-type growth (exact lower bound) |
|---|---|---|---|---|---|
| gpsA | **9** | GAPP → ALCD19 → GLYK (+ ED, oxidative PPP, NADTRHD) | removes every network of any size | removes every network | ≥ 0.876962 (unchanged) |
| folD | **9** | gene-less FTHFLi fed by aerobic PFL (4 witnesses) | removes every network | **residual 10**: ACALD, F6PA, FTHFLi, GLYOX3, HEX7, LDH_D, MGSA, PFL, TPI, XYLI2 | ≥ 0.876962 |
| prs | **10** | PPM → R1PK (gene-less) → R15BPK | removes every network | removes every network | ≥ 0.876962 |
| carA/carB | **6** | CBMKr | removes every network | **residual 42** (OXAMTC/allantoin) | ≥ 0.872847 |
| *P. putida* carAB | **12** | CBMKr (+ ACALD from the pWW0 plasmid) | removes every network | removes every network | ≥ 0.974134 (wild type 0.980182) |
| *P. putida* proB | not qualified; at most 22 | two families: ACODA + ORNCD; NACODA → G5SADs → P5CR (both on argA/B/C) | **residual 22** (NACODA route) | removes every network, by deleting core arginine-biosynthesis steps | ≥ 0.980182 |

"Removes every network of any size" means both an exact rational Farkas certificate and a checked refutation of the task with no budget constraint (proofs 0.35–0.6 MB, checked in ≤ 1 s). Residual bypasses are exact witnesses audited at zero tolerance.

**Unions at k*, k*+1 and k*+2 did not close.** The exact inner sets grow from about 10 to about 150 reactions (for example gpsA 9 → 34 → 156; *P. putida* carAB 12 → 40 → 143). The closing refutations stay Z3-only within the limits, so the outer bound is the whole possible set (1,079–1,100 reactions).

## 3. Blind held-out evaluation

- **Blind sets:** *E. coli* Tong et al. 2020, 29 carbon sources, 37,526 pairs. *P. putida* RB-TnSeq, 96 conditions, 107,974 pairs.
- **P. putida carAB (CBMKr catabolic):**
  - 146 false-viability pairs fixed: 74 for carB and 72 for carA; 132 of them robust.
  - 0 new false lethals.
  - ΔMCC +0.0212, above all 1,000 matched random edits (Holm p = 0.005).
  - Robust to the lethality threshold and to the plasmid-free model.
- **New curation lead:** 42 carAB pairs remain falsely viable, all in conditions that supply arginine. Arginine catabolism appears to regenerate carbamoyl phosphate.
- **E. coli gpsA, folD, prs:** these genes have no Keio or Tong mutant, so the blind set only shows that their corrections change no other gene's prediction.
- **Case-specific literature tests (previewed):**

  | Case | Uncorrected | Corrected |
  |---|---|---|
  | prs | 1/8 | 8/8 |
  | gpsA | 2/4 | 4/4 |
  | folD | 2/6 | 3/6 |
  | carA (control) | 1/4 | 4/4 |

## 4. Scale and solver findings

- **What limited the minimum proofs.** Proof-producing refutations over the whole model were limited by proof export, not by solving. cvc5 solved the k*−1 queries in 10–50 min but needed 1.2–5.8 h for the full process, with proofs of 70–190 MB checked by Ethos in 11–37 min. Running six at once on a loaded machine had caused the first-run timeouts at 45 min.
- **Z3-only verdicts** took 21–166 s. Every one later checked by a proof was confirmed.
- **The proB minimum** (k* ≈ 22) exhausted memory: cvc5 `std::bad_alloc` at the 40 GB cap.
- **Numerical comparator, at floor 10⁻³:**
  - The Gurobi indicator formulation agreed with every exact verdict.
  - The linear big-M formulation returned **6 wrong INFEASIBLE verdicts** where exact witnesses exist: 5 in the carA/carB union residuals at C = 8 and 1 in the plasmid-free carAB case. So numerical failure is not confined to the 10⁻⁷ floor.

## 5. Secondary (plasmid-free iJN1462; outside §7)

- **carAB:** the correction and the first-found fix are both certified to remove every network; k* is not qualified (at most 13).
- **proB:** ORNCD off again leaves an exact 22-reaction residual through NACODA.
- **Model finding:** iJN1462 carries 17 genes of the TOL plasmid pWW0, which KT2440 lacks. The minimal *P. putida* carAB route uses one of them (ACALD).

## 6. What this means for the manuscript

The pilot supports a substantial new section of the paper:
1. **Certified correction:** every pre-registered correction is certified to remove every network of any size, with exact wild-type growth retained.
2. **Completeness changes decisions:** an FBA-traced fix (folD), a literature fix (proB) and a published single fix (carA/carB) each leave exact residual bypasses that the complete analysis exposes.
3. **Blind validation:** a correction for iJN1462 carAB fixes 146 blind false-viability predictions with no new false lethals.
4. **Scale limit:** proof export, not solving, sets the limit at genome scale.

The strongest held-out case (carAB) and the cases where completeness changes the decision (folD, proB, carA/carB) are different cases. That is why the pre-registered rule points to its second option. Arguing for the first option from the combined picture would be an author decision that overrides the rule.
