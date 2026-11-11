# CENSUS model-curation pilot: proposed protocol (30 October 2026)

**Status: APPROVED by the author on 3 November 2026** (panel §3, counting rule §4, floor 10⁻³, limits §6). No CENSUS run had been made at approval. Every number below comes from design-level numerical probes: Gurobi, Presolve 0, under 2 min each, labelled NUMERICAL. They are not results.

Design sources, under `results/census/curation_pilot_design/`:
- `ecoli/`: *E. coli* candidates and probes.
- `putida/`: *P. putida* candidates and probes.
- `prior_work_and_data.md`: prior art and held-out datasets.
- `literature/`: downloaded sources (126 MB).

## 1. Question and claim

**Question.** When a genome-scale model wrongly predicts that a mutant grows, which compact alternative routes let it bypass the deleted gene? Is the set of such routes complete within a declared reaction budget? Does a biochemically supported correction remove all of them, and does it improve predictions it was not chosen for?

**What CENSUS adds.** It gives a certified, complete answer to "which reactions can participate in any network of at most C counted reactions". A correction is accepted only when it is proved, not just searched, to leave no qualifying network. The proof is either an exact Farkas certificate, if the corrected task becomes infeasible outright, or a Z3 + cvc5 + Ethos-checked refutation at the declared budget.

**Scope of the conclusion.** Every conclusion is conditional on the model, the medium, the activity floor and the budget. A complete union is the set of participating reactions, not a list of separate routes. Route-level statements come from the exact witnesses and from refutations of corrected families.

## 2. Selection rule (declared before any CENSUS run)

A case enters the panel only if all of the following hold:
1. **False-positive viability.** The model predicts growth for the mutant on the matching medium (FBA, biomass free), while the published phenotype for the matching strain, medium and phenotype definition is no growth.
2. **Biochemical interpretation.** The phenotype has a supported interpretation, preferably supplementation or rescue evidence that identifies the metabolite the mutant cannot make. That metabolite defines a precursor task.
3. **Held-out data.** Data exist to test a correction on conditions or mutants not used to choose it.
4. **Tractability.** k* under the counting rule of §4 is at most about 20 (numerical estimate).
5. **Prior work checked.** Earlier diagnoses in this model and its predecessors are recorded, and are used to classify each case as novel, partly known or a positive control.

Excluded: the cases already in the paper (GLCDpp/PQQ, Entner–Doudoroff), lethality with a non-metabolic cause (adk energy charge, toxic intermediates), gene-rule-only errors (no reaction-level bypass) and ill-posed tasks.

## 3. Proposed panel

| # | Organism / gene | Precursor task | Phenotype evidence (strain, medium) | Supplementation / biochemistry | Model bypass (numerical preview) | Prior diagnosis | k* (§4 rule), mut/WT | Held-out tests |
|---|---|---|---|---|---|---|---|---|
| 1 | *E. coli* **gpsA** (b3608) | glycerol-3-phosphate (glyc3p_c) | Bell 1974, Hsu & Fox 1970 (K-12 lab strains, glucose minimal) | G3P rescues; glycerol does **not** rescue on glucose, because glycerol kinase is inhibited by FBP (Bell 1974; Holtman 2001) | GAPP (YniC, no EC number) → ALCD19 → GLYK | **None found**; Monk 2017 SD12 only "alternative pathways may not be active" | 9 / 8 | glycerol + glucose (no growth), G3P + glucose (growth), glycerol alone (growth); FBP-insensitive *glpK* allele (Cronan & Bell 1974). These discriminate "GlpK off on glucose" (supported) from "GAPP removed" (contradicted) |
| 2 | *E. coli* **folD** (b0529) | formyl transfer (10fthf_c → thf_c) | Sah 2015 (TG1, M9-glc; folD rescued only by heterologous *fhs*); Goodall 2018 essential | purines + glycine needed; formate alleviates the purine need | ≥2 families: gene-less FTHFLi fed by aerobic PFL/OBTFL formate; GARFT reversed with PurT | **Partial**: Weaver 2014 (PurN reversal); no paper names FTHFLi with aerobic PFL/OBTFL | 9 / 9 | Sah's *fhs*-complemented Δ*folD* ± purines, glycine, formate (6 conditions). The preview corrected model gets only 3/6 right, exposing a further family |
| 3 | *E. coli* **prs** (b1207) | PRPP | Hove-Jensen 1989 (K-12 Δprs, glucose minimal); Goodall essential | needs guanosine, uridine, histidine, tryptophan and NMN; R1PK "remains to be identified" (Hove-Jensen 2003) | PPM → R1PK (gene-less) → R15BPK (PhnN, Pho-repressed) | **Known in older models** (GrowMatch 2009 Table 3; Weaver 2014); unrepaired in iML1515 | 10 / 9 | 5 leave-one-out supplement conditions, Δ*adk*, Pho-derepressed (*pst*/*phoU*) Δ*prs*. Preview: 7/7 with one change |
| 4 | *P. putida* **carAB** (PP_4723/4) | carbamoyl phosphate (cbp_c) | Nogales 2020 BarSeq (KT2440, glucose / acetate / p-coumarate; fitness −3.4 to −4.2 for both subunits) | Arg + uracil auxotrophy in *P. aeruginosa* (car locus) and *P. syringae* Δ*carA*; not shown in KT2440 | CBMKr (carbamate kinase) run in the synthesis direction (+20.9 ± 4.0 kJ/mol standard) | **Same error known in *E. coli* models** (Orth & Palsson 2012; GrowMatch; Hädicke 2018); none found for iJN1462 | 12 / 12 | acetate and p-coumarate BarSeq (held-out carbon sources); genome-wide BarSeq scan |
| 5 | *P. putida* **proB** (PP_0691) | proline | BarSeq (fitness −4.4 to −6.1); Molina-Henares 2010 proline auxotrophs (exact gene not verified) | D-amino-acid bypass of L-Pro auxotrophy (Molina-Henares 2010) | **2 families**: argA/B/C + NACODA (argE) deacetylation; ORNCD. Removing ORNCD, the obvious fix, leaves NACODA (preview) | None found | 22 / 19 | acetate and p-coumarate BarSeq; genome-wide scan |
| C | *E. coli* **carA/carB** (control) | carbamoyl phosphate | Patrick 2007 (Keio, M9-glc); Tong 2020 (no growth 28–30/30 conditions) | Arg + uracil (Alcántara 2000) | **2 families**: CBMKr; OXAMTC (gene-less, anaerobic) | **Known** (GrowMatch suppressed both; Orth & Palsson 2012 CBMKr) | 6 / 6 | Arg only, uracil only, Arg + uracil; Tong 30 conditions. Also tests whether the strict TFA layer removes CBMKr on its own |

**Alternates**, used only if a core case fails a precondition before any CENSUS run:
- *E. coli* serine group (*serA/B/C*, *glyA*): k* 18; would adjudicate between Bernstein 2023 (GHMT2r irreversible) and Ravnikar 1987 supplementation.
- *P. putida* *thrB*: k* 16, but only with the model's TOL-plasmid genes, which the KT2440 strain lacks. In the plasmid-free background k* is 44. Its single-mutant evidence is one transposon mutant.

**Novelty classes.** gpsA is novel. folD is partly known. prs, *P. putida* carAB and proB are unrepaired in the current models. carA/carB is a positive control.

## 4. Counting rule, budgets and floor (needs approval)

**Recommended rule.** Count every single-compartment, non-exchange reaction. Transports, and anything spanning two compartments (including respiration and ATP synthase), stay fully constrained but uncounted. There is no candidate-pool restriction: the full model is used after an FVA-based exact zero elimination. Counted pools are about 1,084 reactions for *E. coli* and about 1,100 for *P. putida*. For *E. coli*, GLCDpp is blocked, the paper's PQQ correction for K-12.

**Why this rule:**
- It is the same for both organisms.
- It is defined mechanically, so no pool is drawn after seeing witnesses.
- It reads as "number of biochemical conversion steps".
- Counting everything gives k* of 17–55: intractable for most cases.
- Leaving the central "anchor" reactions uncounted (k* 1–14 for *P. putida*) makes the claim "given free central metabolism", and that anchor list was chosen by hand.

**Budgets.** C = k*, k* + 1, k* + 2 for every case (declared now).

**Floor.** ε = 10⁻³ mmol gDW⁻¹ h⁻¹ is primary, because every earlier union was unchanged between 10⁻⁷ and 10⁻³. A 10⁻⁷ sensitivity run is made only where it is cheap.

## 5. Procedure for each case

1. **Freeze inputs.** Model sha256, medium, task, floor, counting rule, budgets and the correction hypothesis, with its literature basis, all go into a protocol that is committed before any CENSUS run. Held-out labels are not consulted when choosing a correction.
2. **Mutant analysis.** Find the exact k* (qualified) and exact unions A(C) for the declared budgets. Record first-participation budgets. Exact witnesses then identify the bypass routes.
3. **Corrections.** Apply each predeclared correction; corrections are listed in `ecoli/pilot_probe.py` and `putida/candidates.json` and are copied into the frozen protocol. Also apply the naive "first-found-bypass" fix that FBA tracing would give, as a counterfactual.
4. **Certify the corrected mutant.** Use an exact Farkas certificate if the task is infeasible at every budget. Otherwise use a checked Z3 + cvc5 + Ethos refutation that no network of at most C reactions exists. If neither applies, report the residual exact witness: this is how completeness changes the decision.
5. **Corrected wild type.** Growth is retained and the task stays feasible, shown by an exact witness.
6. **Held-out evaluation:**
   - (a) the case-specific tests in §3;
   - (b) a genome-wide single-gene scan against held-out conditions: *E. coli* Tong 2020 (30 carbon sources, CC BY 4.0); *P. putida* BarSeq on acetate and p-coumarate. The metric, declared now, is false-positive viability fixed, new false lethals on robust labels (must be 0), and the change in MCC;
   - (c) a control of 1,000 random edits matched in number and type.
7. **Benchmark record.** For every query: the Gurobi comparator at 10⁻³ (indicator and linear formulations), CPU time for discovery, proof generation and proof checking, and whether the union closed.

## 6. Computational limits (declared)

- Per refutation: solver 1,800 s, checker 3,600 s.
- At most 64 discovery queries per union.
- Whole pilot: at most 48 h of wall time on at most 32 cores.
- New phase directory per stage, per-process ledgers, spawn-only Gurobi.
- A timeout leaves a case **unresolved**, and it is reported as such.
- Every selected case is reported, including failures.

## 7. Decision rule (declared)

Report the pilot as a main application of the paper only if **at least one** case meets all four conditions:
1. The correction is biochemically supported.
2. It was not previously reported for this model or its predecessors (§3 prior-work column).
3. Completeness changes the decision: the first-found fix leaves a certified residual bypass, or the complete union rules out a correction that FBA tracing would accept.
4. Held-out accuracy improves with zero new false lethals and beats the random-edit control.

Otherwise, report the pilot in the existing paper as a limitation or future work, or add it as a short positive-control section.

## 8. Main risks

- **Lethality labels:**
  - Keio "essential" can mean "no mutant recovered on LB".
  - Several defined-medium phenotypes come from older non-BW25113 strains.
  - BarSeq fitness is pooled, with a tuned threshold.
  - Guzmán 2018 found 11 of 20 false-viability strains grew after longer incubation.
- **Condition-dependent corrections.** GlpK, Tdh, PFL/OBTFL and Pho-regulated PhnN are present but conditionally inactive. Corrections must be declared per condition, or held-out conditions will break them.
- **Novelty.** Most mechanisms are known in older models, and the value lies in certified repair plus held-out testing in current models. This is the same model and journal as Mohammadbeygi 2026, although that study addresses the opposite error direction.
- **Tractability.** proB (k* 22) and the folD and prs unions at k* + 2 may not close within the limits.
- **Gene-rule errors.** Some errors sit in gene rules, which are outside CENSUS's reaction-level scope.
- **Model curation issue.** iJN1462 contains 17 TOL-plasmid (pWW0) genes absent from KT2440. This is reported as a finding in its own right.


## 9. Approval and freeze (3 November 2026)

**Approved:**
- the panel of §3 (five cases plus the carA/carB control; alternates only under §3's rule);
- the counting rule of §4;
- floor ε = 10⁻³;
- budgets C = k*, k* + 1, k* + 2;
- the limits of §6;
- the decision rule of §7.

**Freeze.** The machine-readable frozen protocol is `results/census/curation_pilot/frozen_protocol.json`. It holds model sha256s, media, tasks, counted sets, corrections with their literature basis, budgets, limits and held-out sets. Its sha256 is recorded in this repository in a commit pushed before the first CENSUS run. Any later change is an amendment with a date and a reason.

**Clarifications fixed before any run:**
1. **Exactness of eliminations.**
   - Only certified eliminations may fix reactions to zero. One kind is the existing exact zero elimination from homogeneous rows and literal bounds.
   - The other is a set of FVA-zero reactions certified by **one** residual refutation: "some reaction in the set has |v| ≥ ε" is UNSAT, with Z3 + cvc5 + Ethos, at the task's floor.
   - Numerical FVA zeros that are not certified are not fixed. They stay in the family; the elimination only saves time, so leaving them changes no conclusion.
2. **Proof route.** cvc5 may run with its internal proof checking switched off. It still produces the full CPC proof, and the qualification gate is unchanged: Z3 UNSAT, cvc5 UNSAT, and a complete Ethos check bound to the saved query. In the 8 October phases this setting was about 7 times faster with identical verdicts.
3. **Corrected tasks that are infeasible at every budget.** The certificate is a checked refutation of the task with no cardinality constraint. Optionally an exact rational Farkas certificate is added. Either one implies "no network ≤ C" for every C.
4. **Held-out sets: blind versus previewed.** The design probes of 30 October evaluated some held-out tests before approval, so those are **not blind**:
   - the *P. putida* genome-wide BarSeq scans on glucose, acetate and p-coumarate (`putida/probes/scan_*`, `correction_preview.json`);
   - the *E. coli* case-specific preview tests (`ecoli/probes/` probe_05: gpsA's three tests, prs 7/7, folD 3/6, carA, serine).
   
   They are reported, labelled "previewed". The **blind** held-out sets, not looked at for any correction, are:
   - *E. coli*: the genome-wide single-gene scan against Tong et al. 2020 (30 carbon sources, CC BY 4.0);
   - *P. putida*: KT2440 RB-TnSeq conditions other than glucose, acetate and p-coumarate, if they can be obtained (Price/Thompson/Schmidt releases on figshare). If they cannot, *P. putida* has no blind genome-wide set, and that is stated.
   
   The §7 decision uses only the blind sets for condition 4.
5. **Phases.** Results go to new folders `results/census/curation_pilot/<stage>/` with per-process ledgers, spawn-only Gurobi (numerical comparators only), and no writes into earlier phases.

## 10. Amendment A1 (3 November 2026, before any CENSUS run)

**Frozen protocol:** `results/census/curation_pilot/frozen_protocol.json`, sha256 `ac46b87e3fb0692d79e6933d5c491a9212f15e1e2c89be8c1d2ab95291374891`, with literature basis in `freeze/literature_basis.json` (59 quotes re-checked against the local sources).

**Driver:** `scripts/census/run_curation_pilot.py`, which pins the protocol sha256. Smoke test: it reproduces the archived *P. putida* budget-10 union of 11, with identical query digests.

The following implementation decisions were made before any case query; none changes a declared question or decision rule.
1. **The strict-TFA check of carbamate kinase in control row C is dropped.** The pilot has no TFA layer, so this check is outside its scope.
2. **Elimination (§9.1) applies only to counted reactions.** An activity floor does not bind uncounted reactions, so refuting |v| ≥ ε cannot certify them as zero. Uncounted FVA zeros are therefore kept in the family; keeping a reaction is always valid. Counted FVA zeros are fixed only after one checked refutation certifies them; otherwise they are kept as well.
3. **Model `DM_` pseudo-reactions are uncounted** under the frozen rule, along with `EX_`, `sink_` and biomass. The design probes counted them, so exact k* values may differ slightly from the §3 table.
4. ***P. putida* is analysed as distributed (iJN1462, including the 17 pWW0 plasmid genes).** A plasmid-free sensitivity run for carAB and proB is added as a **secondary** analysis. It is not used in the §7 decision.
5. **Literature-basis corrections, recorded in the frozen literature file:**
   - The gpsA rationale rests on fructose-1,6-bisphosphate inhibition of glycerol kinase; IIA^Glc is not required (Holtman 2001).
   - Bell 1974 used a different strain background, and Hsu & Fox 1970 is in partial tension with it.
   - The local Δprs source lists NAD among the required supplements, not NMN.
   - OXAMTC and CBMKr (gene b0521) both belong to the anaerobic allantoin pathway.
   - In Alcántara 2000, the limit on carbamate kinase's direction is regulatory, not absolute.
   - GrowMatch records ΔfolD as growing, which conflicts with Sah 2015. The folD lethality label is therefore contested, and this is reported.
6. **Additions outside the §7 decision:**
   - a comparator stage (Gurobi indicator and linear formulations on every exact query, §5.7);
   - corrections declared but not run by default: folD with PFL and OBTFL off; proB with ORNCD and NACODA off;
   - alternatives run for comparison: gpsA "GAPP removed"; carA "CBMKr direction only", the single published fix.
   
   The query cap of 64 counts exact queries only.
7. **Shared coordination files** that enforce the 32-core and 48-hour limits live in `curation_pilot/slots/` and `pilot_clock.json`. The 10⁻⁷ sensitivity run is not implemented.

**A1 implementation note (3 November 2026, 15:17, before the first case query).** The driver that runs is sha256 `f6cda2bf…`; the committed `24e2b227…` was frozen with the protocol. The changes before launch:
- a stage `amend-a1` that writes `freeze/amendment_A1_secondary.json`, defining the secondary plasmid-free cases `pp_carAB_kt2440` and `pp_proB_kt2440` (outside §7);
- enforcement of the 48-hour clock in the Gurobi helpers;
- merged, rather than overwritten, certify-elimination reports.

The frozen protocol is unchanged (sha256 `ac46b87e…`). The pipeline wrapper is `scripts/census/run_curation_pilot_pipeline.sh`.

**Held-out evaluation plan, frozen 3 November 2026, before any blind computation.** The plan is `results/census/curation_pilot/heldout/evaluation_plan.json`, sha256 `2ed29fdc286c4d154c676841e1b524d9f6a12aca9c5caff75b5f8d583beece16`. A superseded v0 (`ca4d6dde…`), written seconds earlier without the disclosure section, is kept. The code is `scripts/census/heldout_curation_pilot.py`; it refuses blind strata without `--unblind ac46b87e…`.
- **Blind sets.** *E. coli*: Tong 2020, 29 carbon sources (oxaloacetate excluded). *P. putida*: 96 RB-TnSeq conditions from the October 2026 Fitness Browser release, other than glucose, acetate and p-coumarate.
- **Consequence for §7.** gpsA, folD and prs have no Keio mutants, so the blind *E. coli* set cannot show a false positive fixed for them; it measures only collateral effects of their corrections. §7 condition 4 can therefore be met only by the *P. putida* cases. The *E. coli* cases keep their previewed and literature tests, reported as such.
- **Additions in the plan.** Holm correction over the five panel cases. BW25113 background deletions for the Keio comparison (7 reactions).
- **Disclosure.** Label-free model runs on blind conditions are listed in the plan.

## 11. Amendment A2 (3 November 2026, 17:45, after the minimum stage; outcome-neutral, method-level)

**What happened.** In all six primary cases the exact witness matched the design size: gpsA 9, folD 9, prs 10, carA/carB 6, *P. putida* carAB 12, proB 22. The refutation at k*−1 was decided UNSAT by Z3 in 22–171 s. cvc5, already running with its internal proof checking off (§9.2), reached its hard deadline of 2,700 s every time. With no CPC proof, no minimum is qualified. The driver then refused the union, corrected and counterfactual stages, because their budgets are defined relative to an exact k*, and the pipelines fell through to the wild-type stage. There, unrestricted exact growth queries also reached their deadlines. The runs were stopped (record: `pipeline/STOPPED_FOR_A2.md`). This is a computational-scale finding: proof-producing refutations over the whole model, with about 1,080–1,100 possible counted reactions and all transports free, do not finish within the declared limit. It is reported as a result.

**Changes.** None of these changes the questions, the panel, the corrections, the held-out plan or the §7 decision rule.
1. **Absolute budgets.** When k* is not qualified, budgets become absolute: C = U, U + 1, U + 2, where U is the exact-witness upper bound (the size above). k* is reported as the bracket [qualified lower bound, U]. The Z3 verdict is reported separately and labelled "Z3-decided, not proof-checked"; it is never used as a qualified negative.
2. **Stage independence.** The corrected and counterfactual stages first run the **task refutation with no budget constraint**. If it qualifies, the correction removes every network of any size, whatever k* is. They also run an exact search for a residual witness. Neither step needs k*. Per-budget refutations then use the absolute budgets of item 1. Union stages run at the absolute budgets: discovery uses exact witnesses, and the residual refutation is attempted within the limits. Unclosed unions are reported as brackets.
3. **Wild-type growth witness.** The exact witness for wild-type growth is obtained by restricting the exact search to the sign pattern of the numerical optimum. The point found is then audited at zero tolerance against the **unrestricted** problem. This is the method of `edd_growth_check_20261008`. Because only the search is restricted, the result is still an exact positive for the unrestricted model.
4. **One extended attempt at k*.** For each case, the k*−1 refutation may be retried once with a 6-hour cvc5 deadline and a 3-hour Ethos limit. This runs only on otherwise idle slots, after items 1–3 complete, and within the 48-hour clock. The outcome is reported whether it succeeds or not.
5. **Clock.** The 48-hour clock is unchanged (started 15:18 on 3 November, ends 15:18 on 5 November). Time lost to the stopped stages is not restored.

**A2 implementation (3 November 2026, before relaunch).**
- Driver sha256 `2fadcf79e9453a2b97ac612eb7ae08ab1408338e98dc8f3c460ef94059769b3e`.
- Pipeline wrapper `3ba97879…`.
- `freeze/amendment_A2.json` `36eb08ec847a8e43ce3f6e45d7dd2f771d383fb9668e5365a34953627851e5f4`.

**Additions accepted:**
- An exact Farkas certificate on the native rows is tried before the budget-free refutation; either one certifies a correction at every budget.
- The budget-free task refutation is posed without an activity floor. Infeasibility without a floor implies infeasibility at every floor, so this is sufficient.
- At most three extended k*−1 retries run at once, to protect memory.
- The wild-type growth witness is sought at floor₆(0.9999 μ), falling back to floor₆(0.9 μ), with the level reported.
- The pipeline stops a case's chain on any unexpected exit code.

The stage-2 records give these absolute budgets: gpsA 9–11, folD 9–11, prs 10–12, carA/carB 6–8, *P. putida* carAB 12–14, proB 22–24.
