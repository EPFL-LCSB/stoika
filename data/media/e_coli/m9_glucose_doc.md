# `m9_glucose`: M9 minimal medium, glucose as the sole carbon source

## 1. What it is and what it fits

M9 minimal medium with D-glucose as the **sole carbon source**, curated for the
genome-scale *Escherichia coli* K-12 MG1655 reconstructions iJO1366 (shipped:
`models/e_coli/iJO1366/model.json`, 2583 reactions) and iML1515 (not shipped
here). Every exchange id in `m9_glucose.json` exists in both models.
`scripts/strata/benchmark/arch_medium.py` applies it to iJO1366.

**27 entries**: 24 uptake-only components and 3 bidirectional balancing
species.

## 2. Sources of the composition

**(a) The bench recipe.** M9 salts are Na2HPO4, KH2PO4, NaCl and NH4Cl, plus
MgSO4, CaCl2 and a carbon source; SubtiWiki, protocols.io
(doi:10.17504/protocols.io.c6xmzfk6) and iGEM protocol sheets give concordant
formulations (5x M9 salts = 64 g/L Na2HPO4·7H2O, 15 g/L KH2PO4, 2.5 g/L NaCl,
5.0 g/L NH4Cl; supplemented with 1 M MgSO4, 1 M CaCl2 and 20 % glucose). This
fixes the element set {Na, P, K, Cl, N, Mg, S, Ca, C}.

**(b) The in-silico formulation (primary source).** The composition is the
default open-exchange set distributed with both reconstructions, which is
their published in-silico M9 glucose medium: in both model files, exactly the
exchanges in the table below carry `lower_bound < 0` as distributed (all at
-1000 except `EX_glc__D_e` at -10, and `EX_cbl1_e` at -0.01 in iJO1366 only).

- Orth JD, Conrad TM, Na J, Lerman JA, Nam H, Feist AM, Palsson BØ. A
  comprehensive genome-scale reconstruction of *Escherichia coli*
  metabolism—2011. *Mol Syst Biol* 7:535 (2011). doi:10.1038/msb.2011.65
  (iJO1366).
- Monk JM, Lloyd CJ, Brunk E, Mih N, Sastry A, King Z, Takeuchi R, Nomura W,
  Zhang Z, Mori H, Feist AM, Palsson BØ. iML1515, a knowledgebase that
  computes *Escherichia coli* traits. *Nat Biotechnol* 35:904-908 (2017).
  doi:10.1038/nbt.3956 (iML1515).

## 3. Components

`present`: **C** = E. coli core (`models/e_coli/e_coli_core/model.json`),
**J** = iJO1366, **M** = iML1515. Entries are `[-100, 0]` (uptake-only)
unless marked bidirectional.

| Component | Exchange id | Present | Note |
|---|---|---|---|
| D-Glucose | `EX_glc__D_e` | C J M | The sole carbon source. Capped at -10 in the distributed default; opened to -100 by the bound convention (section 5). |
| O2 | `EX_o2_e` | C J M | Aerobic. |
| Ammonium (NH4Cl) | `EX_nh4_e` | C J M | N source. |
| Phosphate (Na2HPO4/KH2PO4) | `EX_pi_e` | C J M | P source. |
| Sulfate (MgSO4) | `EX_so4_e` | – J M | S source. |
| Calcium (CaCl2) | `EX_ca2_e` | – J M | |
| Chloride (NaCl/NH4Cl/CaCl2) | `EX_cl_e` | – J M | |
| Potassium (KH2PO4) | `EX_k_e` | – J M | |
| Magnesium (MgSO4) | `EX_mg2_e` | – J M | |
| Sodium (NaCl/Na2HPO4) | `EX_na1_e` | – J M | |
| Fe2+ | `EX_fe2_e` | – J M | Trace metal; not a bench M9 salt (section 4). |
| Fe3+ | `EX_fe3_e` | – J M | Trace metal. |
| Manganese | `EX_mn2_e` | – J M | Trace metal. |
| Zinc | `EX_zn2_e` | – J M | Trace metal. |
| Copper | `EX_cu2_e` | – J M | Trace metal. |
| Cobalt | `EX_cobalt2_e` | – J M | Trace metal. |
| Nickel | `EX_ni2_e` | – J M | Trace metal. |
| Molybdate | `EX_mobd_e` | – J M | Trace metal; molybdopterin. |
| Selenate | `EX_sel_e` | – J M | Trace metal; selenocysteine. |
| Selenite | `EX_slnt_e` | – J M | Trace metal. |
| Tungstate | `EX_tungs_e` | – J M | Trace metal. |
| Biotin | `EX_btn_e` | – J M | Cofactor (section 4). |
| Cobalamin | `EX_cbl1_e` | – J M | Cofactor; required by the WT biomass reaction (section 4). |
| Thiamine | `EX_thm_e` | – J M | Cofactor (section 4). |
| Water | `EX_h2o_e` | C J M | Bidirectional `[-100, +100]`. |
| CO2 | `EX_co2_e` | C J M | Bidirectional `[-100, +100]`. |
| H+ | `EX_h_e` | C J M | Bidirectional `[-100, +100]`. |

Most components have no exchange in the E. coli core model, which therefore
does not use this file: Listing S1 and the tutorials set its bounds in code
(`examples/strata/medium_bounds.py`). The bench salts map onto ions (there is
no `EX_nacl_e`; NaCl enters as `EX_na1_e` + `EX_cl_e`), the usual convention
of constraint-based models.

## 4. Judgement calls

1. **Trace metals are included although the bench recipe has none.** At the
   bench, Fe, Mn, Zn, Cu, Co, Ni, Mo, Se and W arrive as reagent contaminants
   or from a separate trace-element solution. They are included because they
   are in both models' distributed default medium and because the biomass
   reaction requires them: without the trace-metal block, FBA growth is
   exactly 0 in both models.
2. **Selenate, selenite and tungstate are included but not required.**
   Removing `EX_sel_e`, `EX_slnt_e` and `EX_tungs_e` leaves the growth rate
   unchanged to the last digit (iJO1366 3.420125963307986 h-1, iML1515
   3.0521858557171124 h-1). They are kept for fidelity to the distributed
   default.
3. **Biotin, thiamine and cobalamin are included.** *E. coli* K-12 synthesises
   all three, and as organic molecules they are three extra carbon inputs.
   The WT biomass reaction, however, consumes adenosylcobalamin (`adocbl_c`,
   coefficient -0.000223) and neither model has a de-novo corrin route, so
   without `EX_cbl1_e` the WT objective is infeasible:

   | objective | without btn/cbl1/thm | with btn/cbl1/thm |
   |---|---|---|
   | iJO1366 WT | 0.0000 | 3.4783 |
   | iML1515 WT | 0.0000 | 3.0834 |
   | iJO1366 core | 3.4205 | 3.4205 |
   | iML1515 core | 3.0525 | 3.0525 |

   `EX_cbl1_e` alone causes the difference; `EX_btn_e` and `EX_thm_e` change
   nothing. All three are included so that the medium supports both biomass
   objectives. Their carbon contribution is immaterial (the growth rate on
   the core objective changes by about 0.01 %). A strictly carbon-clean
   variant drops `EX_btn_e` and `EX_thm_e` and keeps `EX_cbl1_e`, or uses the
   core biomass reaction.
4. **The -100 uptake bound replaces the distributed -10 on glucose** (section
   5). The growth rate is therefore far above measured values (3.42 h-1
   against about 0.65 h-1): the medium is deliberately permissive, so that
   the model, not the medium, sets the physiology.
5. **Aerobic.** O2 is open. Both models also grow anaerobically on this
   medium (growth rate 2.28 h-1 for iJO1366 and 1.74 h-1 for iML1515 without
   O2).

## 5. Bound convention

- Uptake-available components: `lower_bound = -100.0`, `upper_bound = 0.0`.
- The three balancing species H2O, CO2 and H+: `[-100.0, +100.0]`.
- Exchanges that are not listed are closed to uptake and free to secrete; no
  entry has `lower_bound = 0`.
- The -100 is deliberately permissive, so that stoichiometry and
  thermodynamics, not a transport ceiling in the medium definition, determine
  the achievable physiology.

## 6. Verification

1. **Ids**: every `reaction_id` was checked against the reaction lists of
   iJO1366 and iML1515.
2. **FBA growth**, with every exchange closed to uptake, secretions open to
   +100 and this file's bounds applied, maximising the model's objective:
   iJO1366 (`BIOMASS_Ec_iJO1366_core_53p95M`) 3.4201 h-1, iML1515
   (`BIOMASS_Ec_iML1515_core_75p37M`) 3.0522 h-1.
3. **Sole carbon source**: without `EX_glc__D_e` both models are infeasible,
   so glucose is the only carbon entry point.

The ids and the bound convention can be checked against the shipped iJO1366
from the repository root:

```python
import json

medium = json.load(open("data/media/e_coli/m9_glucose.json"))
model = json.load(open("models/e_coli/iJO1366/model.json"))
ids = {r["id"] for r in model["reactions"]}
balancing = {"EX_h2o_e", "EX_co2_e", "EX_h_e"}
for c in medium["exchange_constraints"]:
    assert c["reaction_id"] in ids, c["reaction_id"]
    expected = (-100.0, 100.0) if c["reaction_id"] in balancing else (-100.0, 0.0)
    assert (c["lower_bound"], c["upper_bound"]) == expected, c
print(len(medium["exchange_constraints"]), "entries checked")
```
