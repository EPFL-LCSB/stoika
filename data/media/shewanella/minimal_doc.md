# `shewanella_minimal.json` — lactate minimal medium for *Shewanella oneidensis* MR-1

## 1. What this medium is

A defined, aerobic, **single-carbon-source** minimal medium for *Shewanella oneidensis* MR-1,
targeting the genome-scale model **iSO783** at
`models/shewanella/iSO783/model.xml` (870 reactions, 713 metabolites, 783 genes, **95 exchange
reactions**, legacy `_LPAREN_e_RPAREN_` exchange-ID style).

Carbon and energy source: **D-lactate** (one, and only one, organic substrate).
Electron acceptor: **O2** (aerobic).
Everything else is the inorganic salt + trace-metal base.

This file is the **low-degeneracy pole** of the minimal/rich pair used in the
MILP-tractability study: it offers the network a single point of carbon entry, so the number of
alternative carbon-routing solutions is as small as the network permits. Its partner file is
`shewanella_rich.json`, which shares the *identical* inorganic base and differs only in the
number of organic carbon sources offered (1 vs 34).

**Why lactate and not glucose.** Lactate is the canonical electron donor / carbon source for
*S. oneidensis*, and the point is not merely conventional here: **iSO783 has no glucose
exchange, no glucose transporter, and no extracellular glucose metabolite at all.** Verified
directly against the model: `glc__D_c` exists (as an intermediate of glycogen / UDP-glucose
metabolism) but `glc__D_e` does **not**, and neither do `fru_e`, `malt_e`, `sucr_e`, `xyl__D_e`,
`lcts_e`, or `rib__D_e`. There is no sugar uptake route in this model whatsoever. A
glucose-based minimal medium is not merely unrepresentative of the organism, it is
unrepresentable in this model.

## 2. Sources

### Primary (used to fix the composition) — verified

**Pinchuk GE, Hill EA, Geydebrekht OV, De Ingeniis J, Zhang X, Osterman A, Scott JH, Reed SB,
Romine MF, Konopka AE, Beliaev AS, Fredrickson JK, Reed JL. "Constraint-Based Model of
*Shewanella oneidensis* MR-1 Metabolism: A Tool for Data Analysis and Hypothesis Generation."
*PLoS Comput Biol* 2010 Jun 24;6(6):e1000822. doi:10.1371/journal.pcbi.1000822. PMID 20589080.**

This is the iSO783 publication itself (highest-priority source per the repo convention), and it
specifies its own defined medium. Verified by fetching the open-access full text
(https://pmc.ncbi.nlm.nih.gov/articles/PMC2891590/); the quoted composition is:

> "piperazine-N,N′-bis(2-ethanesulfonic acid) (30 mM and 3 mM for batch and chemostat
> cultivation, respectively), 28 mM NH4Cl, 4.35 mM NaH2PO4·H2O, 30 mM NaCl, 3 mM MgCl2·6H2O,
> 1.34 mM KCl, 6.8 µM CaCl2, 1 µM Na2SeO4, and 10 ml each of 10× Wolfe's vitamin solution and
> 10× mineral solution"

— i.e. **modified M1 medium**, supplemented for the chemostat work with "18 mM lactate and
10 µM ferric nitrilotriacetic acid [Fe(III)-NTA]". The paper's central experimental condition is
a **lactate-limited aerobic chemostat**, which is exactly the physiology this file encodes.

### Secondary — verified, used for the D- vs L-lactate choice

**Brutinel ED, Gralnick JA. "Preferential utilization of D-lactate by *Shewanella oneidensis*."
*Appl Environ Microbiol* 2012;78(23):8474–8476. doi:10.1128/AEM.02183-12. PMID 23001660.**
Verified via PubMed. Reports D-lactate inhibition of L-lactate utilization, "resulting in
preferential utilization of the D isomer"; cultures grown aerobically at 30 °C in Shewanella
basal medium (SBM) with 40 mM lactate.

### On SBM ("Shewanella Basal Medium") — partially verified, deliberately *not* used as the base

SBM is the community-standard *S. oneidensis* medium, and the task brief named it. I did not use
it as the compositional base, for a reason that is itself a finding:

**SBM as commonly used is not a single-carbon-source medium — it contains casamino acids.**
Verified verbatim from the Methods of Springthorpe SK, Dundas CM, Keitz BK, "Microbial reduction
of metal-organic frameworks enables synergistic chromium removal", *Nat Commun* 2019,
doi:10.1038/s41467-019-13219-w:

> "cultured in SBM buffered with 100 mM HEPES and supplemented with 0.05% casamino acids and
> 1x Wolfe's mineral mix… sodium lactate (20 mM) and sodium fumarate (40 mM) were added as the
> carbon source and an electron acceptor"

A 0.05 % casamino-acid supplement is a ~20-amino-acid organic complement — precisely the
degeneracy that the minimal pole of this study must *not* have. I therefore anchored the
composition on Pinchuk's fully-specified, casamino-acid-free modified M1.

**Explicit gap:** I could **not** verify the full SBM base-salt recipe (the individual phosphate /
ammonium / chloride concentrations) from any primary source reachable in this session — the papers
that use SBM state the buffer, the casamino acids and the Wolfe's mix and then cite onward. I am
recording that as an unresolved citation rather than reproducing a recipe I could not check.

### Not reachable

- **BiGG Models** (`bigg.ucsd.edu`) was **unreachable from this environment** (connection
  refused), so I could not check a BiGG entry for iSO783 or cross-check its exchange list there.
  All ID verification was therefore done against the shipped SBML itself, which is the
  authoritative object for this repo anyway. The model *does* carry
  `identifiers.org/bigg.metabolite/...` RDF annotations, so its namespace is BiGG.
- Searches run: `iSO783 Shewanella oneidensis MR-1 genome-scale model Pinchuk 2010
  constraint-based lactate`; `Shewanella Basal Medium SBM composition lactate defined minimal
  medium oneidensis MR-1`; `"Shewanella basal medium" SBM recipe "casamino acids" "Wolfe's"
  lactate HEPES composition g/L`.

### Model provenance note

The shipped file's dimensions (870 reactions / 713 metabolites / 783 genes) match the published
iSO783 and the BioModels entry `MODEL1507180036` ("Pinchuck2010 - Genome-scale metabolic network
of Shewanella oneidensis (iSO783)"). The copy in this repo was last rewritten by commit
`bebaaa8a` ("feat(annotator): BiGG-ID patcher + 5 fresh upstream model rebuilds"), which patched
BiGG RDF annotations into it.

## 3. Bound convention

- Uptake-available components: `lower_bound = -100.0`, `upper_bound = 0.0` (uptake-only).
- The three balancing species H2O, CO2, H+: `lower_bound = -100.0`, `upper_bound = 100.0`.
- Components not listed are left at the workflow default (closed to uptake, free to secrete);
  no entry has `lower_bound = 0`.

The −100 is deliberately permissive ("model-centric"): the medium should not bake a transport
ceiling into the problem, so that stoichiometry and thermodynamics — not an arbitrary uptake cap —
determine the achievable physiology. This matches the other media of the authors'
working repository so the two sets are comparable.

## 4. Component table

All 20 IDs below were checked against the runtime reaction set of `iSO783.xml` as loaded by
cobrapy (which strips the SBML `R_` prefix and leaves the legacy `LPAREN`/`RPAREN` encoding
intact). **All 20 are present**; the file contains no ID that the model does not have.

| Component | Role / medium ingredient | Exchange ID | In model? | Bounds | Note |
|---|---|---|---|---|---|
| D-lactate | carbon + energy source (the single one) | `EX_lac__D_LPAREN_e_RPAREN_` | yes | −100 / 0 | Pinchuk chemostat: 18 mM lactate; SBM: 20–40 mM |
| O2 | terminal electron acceptor (aerobic) | `EX_o2_LPAREN_e_RPAREN_` | yes | −100 / 0 | sole acceptor by design (§6) |
| Ammonium | N source; 28 mM NH4Cl | `EX_nh4_LPAREN_e_RPAREN_` | yes | −100 / 0 | **essential** in silico |
| Phosphate | P source; 4.35 mM NaH2PO4·H2O | `EX_pi_LPAREN_e_RPAREN_` | yes | −100 / 0 | **essential** in silico |
| Sulfate | S source; from Wolfe's minerals (MgSO4/FeSO4/MnSO4/CuSO4) | `EX_so4_LPAREN_e_RPAREN_` | yes | −100 / 0 | **essential** in silico; modified M1's own salts are chlorides, so sulfate enters via the mineral mix |
| Sodium | 30 mM NaCl + Na salts | `EX_na1_LPAREN_e_RPAREN_` | yes | −100 / 0 | drives Na+-symport transporters |
| Chloride | NH4Cl / MgCl2 / KCl / CaCl2 | `EX_cl_LPAREN_e_RPAREN_` | yes | −100 / 0 | |
| Potassium | 1.34 mM KCl | `EX_k_LPAREN_e_RPAREN_` | yes | −100 / 0 | |
| Magnesium | 3 mM MgCl2·6H2O | `EX_mg2_LPAREN_e_RPAREN_` | yes | −100 / 0 | |
| Calcium | 6.8 µM CaCl2 | `EX_ca2_LPAREN_e_RPAREN_` | yes | −100 / 0 | |
| Fe(II) | trace metal; Wolfe's FeSO4·7H2O | `EX_fe2_LPAREN_e_RPAREN_` | yes | −100 / 0 | Fe(II), **not** Fe(III) — see §6 |
| Manganese(II) | Wolfe's MnSO4 | `EX_mn2_LPAREN_e_RPAREN_` | yes | −100 / 0 | |
| Cobalt(II) | Wolfe's CoCl2 | `EX_cobalt2_LPAREN_e_RPAREN_` | yes | −100 / 0 | Co(II) only; `cobalt3` excluded |
| Copper(II) | Wolfe's CuSO4 | `EX_cu2_LPAREN_e_RPAREN_` | yes | −100 / 0 | |
| Nickel(II) | Wolfe's NiCl2 | `EX_ni2_LPAREN_e_RPAREN_` | yes | −100 / 0 | |
| Molybdate | Wolfe's Na2MoO4 | `EX_mobd_LPAREN_e_RPAREN_` | yes | −100 / 0 | |
| Tungstate | Wolfe's Na2WO4 | `EX_wo4_LPAREN_e_RPAREN_` | yes | −100 / 0 | |
| Water | balancing species | `EX_h2o_LPAREN_e_RPAREN_` | yes | −100 / **+100** | bidirectional; the +100 cap binds — see §7 |
| CO2 | balancing species | `EX_co2_LPAREN_e_RPAREN_` | yes | −100 / **+100** | bidirectional |
| H+ | balancing species | `EX_h_LPAREN_e_RPAREN_` | yes | −100 / **+100** | bidirectional |

## 5. Components that could NOT be mapped

Each of these is a real ingredient of the literature medium with **no corresponding exchange in
iSO783**. They are omitted from the JSON (per the brief: an absent component is a fact about the
model, not an error to paper over).

| Ingredient | Why unmapped |
|---|---|
| **ZnSO4** (Wolfe's minerals) | Zinc does **not exist in iSO783 at all** — no `zn2_e`, and no cytosolic `zn2_c` either. The model has no zinc-dependent chemistry to feed. |
| **H3BO3** (Wolfe's minerals) | No boron metabolite (`bo3_*`) anywhere in the model. |
| **Na2SeO4 / Na2SeO3** (1 µM selenate in modified M1; selenite in Wolfe's) | No selenium exchange. Selenium exists only as cytosolic `seln_c` / `selnp_c` (selenide / selenophosphate), which the model makes de novo; there is no uptake route. |
| **AlK(SO4)2** (Wolfe's minerals) | No aluminium metabolite. |
| **Wolfe's vitamin solution — biotin, riboflavin, nicotinate, pantothenate, 4-aminobenzoate, folate, pyridoxine, lipoate** | Biotin (`btn_c`), riboflavin (`ribflv_c`), nicotinate (`nac_c`), pantothenate (`pnto__R_c`) and 4-aminobenzoate (`4abz_c`) exist **only in the cytosol** — the model biosynthesises them and provides no extracellular form or exchange. Folate, pyridoxine and lipoate have no metabolite at all. Only thiamine (`EX_thm_...`) and cobalamin (`EX_cbl1_...`) of the Wolfe's vitamins have exchanges, and those two are excluded here by design (§6). |
| **PIPES / HEPES buffer** | Not a metabolite; a pH buffer with no metabolic role. |
| **Fe(III)-NTA (10 µM), EDTA** | Nitrilotriacetate / EDTA have no metabolites. Fe(III)-NTA is a *solubilised iron carrier*; the iron requirement is met here through `EX_fe2_...`. |

## 6. Judgement calls

Each of these is a decision I made, not something a source dictated.

1. **D-lactate rather than DL- or L-lactate.** The medium offers exactly one carbon source, so a
   choice between the isomers was forced. I chose D because Brutinel & Gralnick (2012, verified)
   show *S. oneidensis* preferentially consumes the D isomer. **iSO783 does not distinguish
   them**: I verified that D- and L-lactate as sole carbon source give *identical* optimal growth
   (1.54153 h⁻¹ each). So this choice is biologically motivated and numerically inert for FBA —
   but it is not inert for the study, because offering both would make the "minimal" medium a
   two-carbon-source medium.
2. **Vitamins (thiamine, cobalamin) excluded, despite being in the literature medium.**
   Pinchuk's modified M1 contains Wolfe's vitamin solution, and iSO783 does have
   `EX_thm_...` and `EX_cbl1_...`. I left them out for two reasons: (a) they are *organic*
   molecules, and at a −100 uptake bound they would inject extra carbon into a medium whose whole
   purpose is to offer exactly one carbon entry point; (b) they are demonstrably **not required**
   — leave-one-out testing (§7) shows growth is unchanged at 1.54153 h⁻¹ when either is removed.
   This is a deviation from the literature medium, made deliberately to keep the degeneracy axis
   clean. They *are* present in `shewanella_rich.json`.
3. **Fe(II) supplied, Fe(III) withheld.** Iron is a required trace nutrient, but in this organism
   Fe(III) is also a *terminal electron acceptor* — admitting `EX_fe3_...` at −100 would open an
   entire alternative respiratory mode and add electron-acceptor degeneracy on top of the carbon
   axis. Wolfe's mineral solution supplies iron as FeSO4 (Fe(II)) anyway, so `EX_fe2_...` is the
   faithful mapping. Note that in silico neither is needed: dropping `EX_fe2_...` leaves growth
   unchanged (the model has no iron-containing biomass sink).
4. **O2 is the only electron acceptor.** iSO783, being *Shewanella*, offers a large acceptor menu:
   `fe3`, `mn4o` (MnO2), `no3`, `no2`, `tmao`, `dmso`, `so3`, `tsul` (thiosulfate), `tttnt`
   (tetrathionate), `cro4` (chromate), `arsna` (arsenate), `urnyl` (uranyl), `Cr(OH)3`. All are
   excluded from **both** media so that the minimal↔rich contrast is a *carbon-source* contrast
   and nothing else. Anyone wanting the anaerobic metal-reducing physiology should make a third
   file rather than edit these two.
5. **Trace metals kept even though none is essential in silico.** Leave-one-out shows every
   trace metal (`fe2`, `mn2`, `cobalt2`, `cu2`, `ni2`, `mobd`, `wo4`) and every bulk ion
   (`na1`, `cl`, `k`, `mg2`, `ca2`) is dispensable for growth in this model — only NH4+, Pi and
   SO4²⁻ are strictly required besides carbon and O2. I kept them because the file is meant to be
   a faithful transcription of a real medium, and because their presence costs nothing (they add
   no carbon and no alternative flux route). This is a judgement call in favour of fidelity over
   minimality.
6. **Sulfate included although modified M1's named salts are chlorides.** The paper's explicit
   list (NH4Cl, NaH2PO4, NaCl, MgCl2, KCl, CaCl2) contains no sulfate; sulfate arrives via the
   10× Wolfe's mineral solution (MgSO4, FeSO4, MnSO4, CuSO4, ZnSO4). Since the model *requires*
   a sulfur source, this attribution had to be made explicit rather than assumed.

## 7. Verification performed

Done with the project venv (`.venv/bin/python`, cobrapy 0.29.1 + Gurobi 12.0.2) against
`models/shewanella/iSO783/model.xml`. Objective = `Biomass`.

- **ID existence:** all 20 `reaction_id`s present in the model's runtime reaction set; no
  duplicates. This matters more than usual here: `_apply_medium_dict` in
  `src/stoika/model_setup/medium_setup.py` applies a constraint only `if rxn_id and rxn_id in
  model.reactions` — an ID typo is **silently dropped**, not raised.
- **Feasibility:** with all other exchanges closed to uptake, FBA is `optimal`,
  **µ = 1.54153 h⁻¹**.
- **No free lunch:** the same base with O2 but **no carbon source** gives µ = 0; base with
  D-lactate but **no O2** (no acceptor at all) gives µ = 0.
- **Essentiality (leave-one-out over the 20 entries):** only `EX_nh4`, `EX_pi`, `EX_so4` are
  required (µ → 0 when removed). All other salts, trace metals and the balancing species are
  dispensable.
- **Degeneracy proxy:** FVA at 100 % of optimum gives **84 / 870** reactions with a non-zero flux
  range, versus 114 / 870 for `shewanella_rich.json`. This is a cheap proxy for alternative-optima
  richness, not an enumeration count, but it moves in the intended direction.
- **A consequence of the prescribed bound convention, recorded honestly:** the `+100` secretion
  cap on H2O **binds at the optimum** (`EX_h2o` = +100.000 exactly). Relaxing only that cap to
  +1000 raises growth from 1.54153 to 1.64527 h⁻¹, i.e. ~6.7 %. So the medium is, strictly, water-
  export-limited rather than purely substrate-limited. I kept the convention as specified because
  comparability with those media was an explicit requirement, and because the same
  cap applies identically to both Shewanella media — but anyone reading absolute growth rates off
  these files should know the cap is active.

## 8. Reproduce this

1. List the model's exchanges (they are the ground truth for IDs, and they use the legacy style):
   `grep -o 'id="R_EX_[^"]*"' models/shewanella/iSO783/model.xml | sed 's/id="R_//; s/"//' | sort -u`
   → exactly 95 IDs. The runtime ID is the SBML ID minus the leading `R_` (cobrapy's
   `read_sbml_model` strips `R_` and leaves `_LPAREN_e_RPAREN_` untouched — confirmed by loading
   the model and printing `r.id`).
2. Read the medium out of the iSO783 publication (Pinchuk et al. 2010, PMC2891590, Methods →
   "modified M1 medium") and the Wolfe's mineral/vitamin solutions it references.
3. Map each ingredient to an exchange ID from step 1. Anything with no match goes in §5, not in
   the JSON.
4. Restrict to one carbon source (D-lactate) and one electron acceptor (O2); apply the bound
   convention in §3.
5. Re-verify: close every exchange to uptake, apply the file, and confirm `model.optimize()` is
   `optimal` with µ > 0; then confirm µ = 0 with the carbon source removed. Leave-one-out over the
   entries reproduces the essentiality result in §7.
