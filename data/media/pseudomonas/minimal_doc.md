# pputida_minimal — documentation

## 1. What this medium is

`pputida_minimal.json` is an **M9-style defined minimal salts medium with D-glucose as the single
organic carbon source**, targeting *Pseudomonas putida* KT2440 and the genome-scale model
**iJN1462** (`models/pseudomonas/iJN1462/model.xml`).

It is the **low-degeneracy pole** of the `pputida_minimal` / `pputida_rich` pair. The two media
share their inorganic base component-for-component and differ **only** in the number of organic
carbon sources opened: 1 here, 118 in the rich medium. That is the intended degeneracy axis.

- Entries: **23** (19 uptake-only minerals + 3 bidirectional balancing species + 1 carbon source)
- Organic carbon sources: **1** (D-glucose)
- Growth check (FBA, biomass `BiomassKT2440_WT3`, medium applied as written): **mu = 2.706 h^-1**

## 2. Source of the composition

### Primary source: the model file itself

The inorganic base is taken **verbatim from the exchange bounds distributed inside
`models/pseudomonas/iJN1462/model.xml`**. The SBML encodes its default medium as named
`<parameter>` elements (e.g. `R_EX_glc__D_e_lower_bound = -6.3`). Extracting every
`R_EX_*_lower_bound` with a negative value yields exactly 32 open uptakes, of which the
inorganic ones are the 19 minerals plus the 3 balancing species used here. This is the
authors' own minimal-medium condition, not a recipe I reconstructed, and it is verifiable
byte-for-byte from the file.

The shipped default is glucose-based: `EX_glc__D_e = -6.3`, `EX_nh4_e = -30`, `EX_o2_e = -100`,
`EX_pi_e/so4_e/k_e/... = -10`. Running FBA on the model exactly as distributed gives
**mu = 0.6156 h^-1** at 6.3 mmol gDW^-1 h^-1 glucose.

### Corroborating publication

> Nogales J, Mueller J, Gudmundsson S, Canalejo FJ, Duque E, Monk J, Feist AM, Ramos JL, Niu W,
> Palsson BØ (2020). "High-quality genome-scale metabolic modelling of *Pseudomonas putida*
> highlights its broad metabolic capabilities." *Environmental Microbiology* **22**(1):255–269.
> doi:10.1111/1462-2920.14843. PMID 31657101. PMCID PMC7078882.

Bibliographic details verified against the Europe PMC REST record for that DOI (searched
Europe PMC by DOI, then retrieved `PMC7078882/fullTextXML`). The paper's Table 2 reports glucose
uptake rates of **5.1–10.9 mmol gDW^-1 h^-1** and growth rates of **0.43–0.73 h^-1** *in vivo* /
**0.47–0.71 h^-1** *in silico*. The shipped default (6.3 mmol gDW^-1 h^-1 → mu = 0.6156 h^-1)
sits inside both ranges, which cross-validates the base condition I adopted.

**Verification gap, stated plainly:** I could **not** extract an explicit M9 salt-by-salt recipe
from the accessible full text. The mapping of the model's mineral set onto M9 salts in the table
below (Na2HPO4 / KH2PO4 / NaCl / NH4Cl / MgSO4 / CaCl2 + trace metals) is **my annotation of a
standard M9 formulation**, not a quotation from the paper. The exchange IDs and bounds are
verified; the salt names in the "Note" column are interpretive.

## 3. Why glucose and not succinate

Both are canonical for *P. putida*. I chose glucose:

1. **It is the model's own shipped condition.** `EX_glc__D_e = -6.3` is what the authors
   distributed, so glucose is the choice with a primary, verifiable source behind it.
2. **Cross-organism comparability.** The other media of the authors' working
   repository are M9-glucose. Holding the substrate identity
   fixed across organisms keeps the study's contrast on the medium axis rather than confounding
   it with substrate identity.
3. **It exercises the biology that motivated picking this organism.** Verified directly in the
   model: iJN1462 contains **no phosphofructokinase reaction at all** (`R_PFK*` returns nothing),
   contains `R_EDD` and `R_EDA` (Entner–Doudoroff), and retains `R_FBP`, i.e. the EMP span is
   gluconeogenic-only. Glucose is the substrate that forces flux through ED.

**Counter-argument I am recording rather than hiding.** Glucose is arguably the *wrong* choice for
a strict low-degeneracy pole. *P. putida* has **three convergent peripheral glucose routes**, all
present in the model — direct phosphorylation (`R_HEX1`), periplasmic oxidation to gluconate
(`R_GLCDpp`), and the 2-ketogluconate branch (`R_2DHGLCNkt_tpp`, `R_2DHGLCK`) — all converging on
6-phosphogluconate. So even the "one carbon source" medium carries real peripheral degeneracy.
Succinate enters directly at the TCA cycle with essentially one route and would be a *lower*-
degeneracy pole. **If the study wants the cleanest possible degeneracy floor, succinate is the
better substrate and this file should be re-cut with `EX_succ_e`** (verified present; mu = 0.529
h^-1 as sole carbon source at -10). I chose glucose for source fidelity and cross-organism
comparability, and I flag this as a judgement call, not a settled fact.

## 4. Component table

### Inorganic base (shared by both media)

| Component | Exchange ID | In model? | Bounds | Note |
|---|---|---|---|---|
| Calcium (Ca) | `EX_ca2_e` | yes | [-100, 0] | Ca2+ (CaCl2) |
| Chloride (Cl) | `EX_cl_e` | yes | [-100, 0] | Cl- (NaCl/CaCl2) |
| Co2 (Co) | `EX_cobalt2_e` | yes | [-100, 0] | Co2+ (trace) |
| Cu2 (Cu) | `EX_cu2_e` | yes | [-100, 0] | Cu2+ (trace) |
| Fe2 (Fe) | `EX_fe2_e` | yes | [-100, 0] | Fe2+ (trace) |
| Bicarbonate (CHO3) | `EX_hco3_e` | yes | [-100, 0] | inorganic carbon (buffer) |
| potassium (K) | `EX_k_e` | yes | [-100, 0] | K+ (KH2PO4) |
| magnesium (Mg) | `EX_mg2_e` | yes | [-100, 0] | Mg2+ (MgSO4) |
| Mn2 (Mn) | `EX_mn2_e` | yes | [-100, 0] | Mn2+ (trace) |
| Molybdate (MoO4) | `EX_mobd_e` | yes | [-100, 0] | MoO4 2- (trace) |
| Sodium (Na) | `EX_na1_e` | yes | [-100, 0] | Na+ (Na2HPO4/NaCl) |
| Ammonium (H4N) | `EX_nh4_e` | yes | [-100, 0] | nitrogen source (NH4Cl) |
| nickel (Ni) | `EX_ni2_e` | yes | [-100, 0] | Ni2+ (trace) |
| O2 (O2) | `EX_o2_e` | yes | [-100, 0] | terminal electron acceptor (aerobic) |
| Phosphate (HO4P) | `EX_pi_e` | yes | [-100, 0] | phosphorus source (phosphate buffer) |
| Selenate (O4Se) | `EX_sel_e` | yes | [-100, 0] | selenate (trace) |
| Sulfate (O4S) | `EX_so4_e` | yes | [-100, 0] | sulfur source (MgSO4) |
| tungstate (O4W1) | `EX_tungs_e` | yes | [-100, 0] | tungstate (trace) |
| Zinc (Zn) | `EX_zn2_e` | yes | [-100, 0] | Zn2+ (trace) |
| H2O (H2O) | `EX_h2o_e` | yes | [-100, +100] | water (balancing) |
| CO2 (CO2) | `EX_co2_e` | yes | [-100, +100] | CO2 (balancing) |
| H (H) | `EX_h_e` | yes | [-100, +100] | proton (balancing) |

### Carbon source

| Component | Exchange ID | In model? | Bounds | Note |
|---|---|---|---|---|
| D-Glucose (C6H12O6) | `EX_glc__D_e` | yes | [-100, 0] | sole organic carbon source; model default is -6.3 |

All 23 IDs were checked against the 348 `<reaction>` elements whose id starts with `R_EX_`
in `iJN1462.xml`. **No ID in this file is absent from the model.**

## 5. Components I could not map

**None.** Every component of a standard M9 formulation has a matching exchange in iJN1462.

Three components are present in the file that a textbook M9 recipe does *not* contain:

| Component | Exchange ID | Why it is here anyway |
|---|---|---|
| Selenate | `EX_sel_e` | In the model's shipped default (`-10`). Not an M9 salt. Retained for fidelity to the published condition. |
| Tungstate | `EX_tungs_e` | In the model's shipped default (`-10`). Not an M9 salt. Retained for fidelity to the published condition. |
| Bicarbonate | `EX_hco3_e` | In the model's shipped default (`-10`). Inorganic carbon, not a growth substrate — verified it cannot support growth (see §6). |

## 6. Judgement calls

Each of these is a decision I made, not something the sources dictated.

1. **Glucose over succinate** as the single carbon source — see §3, including the argument
   against my own choice.
2. **Adopted the model's shipped inorganic set verbatim** rather than a textbook M9 salt list.
   This keeps selenate, tungstate and bicarbonate, which standard M9 lacks. The alternative —
   hand-building an M9 mineral list — would have been my construction rather than the authors'.
3. **Excluded `EX_fe3_e`.** The model ships with only Fe(II) open. Real M9 trace mixes often
   supply Fe(III). Fe(III) exchange **does exist** in the model (`EX_fe3_e`, verified present) but
   is not in the published default, so I left it out. The base must stay identical between the
   minimal and rich media, so this choice propagates to both.
4. **Bicarbonate retained despite being carbon-containing.** It is inorganic C1 and the
   uptake-only CO2 convention already permits CO2 uptake, so it adds nothing conceptually.
   Verified: the inorganic base with no organic carbon source is **LP-infeasible**, not merely
   zero-growth — the model's maintenance reaction `R_ATPM` is *fixed* at 0.92 mmol gDW^-1 h^-1
   (lower bound = upper bound = 0.92), so a medium that cannot support maintenance is infeasible
   rather than returning mu = 0. Bicarbonate therefore does not function as a carbon source here.
5. **Bounds set to -100 uniformly**, per the repository convention, rather than the model's
   shipped -6.3 / -10 / -30. Consequence: mu rises from 0.6156 h^-1 (shipped bounds) to 2.706
   h^-1. At -100 the medium is no longer glucose-limited; something else in the network binds.
   This is the intended "model-centric" framing, but anyone comparing to the published growth
   rate must use the shipped -6.3, not this file.

## 7. Trap: this medium does not close anything on its own

`_apply_medium_dict` in `src/stoika/model_setup/medium_setup.py` **only sets the bounds of
reactions listed in the file**. It never closes anything else. Closing is a separate, earlier
step (`_apply_initial_arrangement`, Step 1) governed by `close_initial_exchanges`, whose default
is **`"none"`**.

iJN1462 ships with **32 exchanges already open for uptake**. If this medium is applied with the
default `close_initial_exchanges: "none"`, the shipped defaults leak straight through — including
`EX_glc__D_e` at -6.3 (harmless, it is overwritten) but also nine exchanges open at **-1000**:
`EX_d2one_e`, `EX_d3one_e`, `EX_d4one_e`, `EX_n2one_e`, `EX_und2one_e` (methyl ketones),
`EX_mtsoxin_e`, `EX_acmtsoxin_e`, `EX_pptrn_e`, `EX_acpptrn_e`.

**Apply this medium with `close_initial_exchanges: "all_exchanges"` or `"uptakes_only"`.**

Mitigating fact, verified: all nine of those -1000 exchanges are **non-growers** — none supports
growth as a sole carbon source — so they do not inflate growth rate. But they are open uptake
channels that would otherwise contribute spurious alternative routes, which is exactly the kind
of contamination a degeneracy study cannot afford.

## 8. Reproduce this

```bash
cd <repository root>

# 1. The model's shipped default medium = the inorganic base used here.
python3 - <<'EOF'
import re
s = open('models/pseudomonas/iJN1462/model.xml', encoding='utf-8').read()
for k, v in sorted(re.findall(
        r'id="R_(EX_[^"]*)_lower_bound"[^/]*value="([-0-9.e]+)"', s)):
    if float(v) < 0:
        print(f"{k:20s} {v}")
EOF

# 2. Confirm an exchange ID exists (runtime ID drops the leading R_).
grep -c 'id="R_EX_glc__D_e"' models/pseudomonas/iJN1462/model.xml

# 3. Confirm the ED / no-PFK biology.
grep -c 'id="R_PFK' models/pseudomonas/iJN1462/model.xml   # -> 0
grep -c 'id="R_EDD"' models/pseudomonas/iJN1462/model.xml  # -> 1
```

The growth numbers quoted here come from an FBA built directly from the SBML with
`scipy.optimize.linprog(method='highs')` — stoichiometric matrix from the `<reaction>` elements,
bounds resolved through the `<parameter>` table, objective `R_BiomassKT2440_WT3`. Deliberately
independent of the `stoika` loader, so it is a check *on* the pipeline rather than a
restatement of it.

To re-derive the file: take the negative-valued `R_EX_*_lower_bound` parameters, drop the nine
`-1000` entries (§7) and the glucose entry, rescale every remaining lower bound to -100 and set
upper bounds to 0, flip H2O/CO2/H+ to [-100, +100], then add back `EX_glc__D_e` at [-100, 0].

## 9. Honesty note on "verified"

"Verified" throughout this file means **verified against the model**: the ID exists in
`iJN1462.xml`, and the LP behaves as stated. It does **not** mean experimentally verified. The
publication reports ~79% accuracy for the model's carbon-source growth predictions against in vivo
screens of 48 carbon sources, so model-predicted growth and real growth are correlated but not
identical.
