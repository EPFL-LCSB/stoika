# ADR — the STRATA / GECKO / ETFL scope boundary

**Status:** accepted 2026-09-04. Binding on claim selection, experiment selection and manuscript wording for chapter 2.

**Decision owner:** thesis author, on director's amendment of 2026-09-03.

**Why this record exists.** STRATA sits underneath biological modelling frameworks that appear later in this thesis. Without an explicit boundary, a chapter about optimisation architecture drifts into claiming biology it did not contribute — and two of the most natural demonstrations of "advanced mathematical constructs in metabolic modelling" are exactly the defining contributions of GECKO and ETFL. This record fixes the boundary **before** a demonstration case is selected, so the selection cannot be rationalised after the fact.

---

## 1. Three conceptual levels

| Level | What it fixes | Examples | The question it answers |
|---|---|---|---|
| **1 — biological model / formulation** | which biological assumptions are asserted | TFA; GECKO; ETFL; a user-supplied kinetic, inhibition or regulatory assumption; a medium; a biomass definition | *What biology is represented?* |
| **2 — mathematical representation** | how those assumptions become a mathematical object | LP / MILP / QP; indicator constraints; SOS1; SOS2; piecewise-linear general constraints; semi-continuous variables; quadratic objectives; explicit binary segment formulations; big-M encodings | *How is that biological assumption encoded mathematically?* |
| **3 — numerical execution** | how the mathematical object is solved and what evidence returns | backend; tolerances; presolve; scaling; threads; seed; solution pools; IIS; stopping rules; live parameter read-back; termination status and bounds | *How is the problem executed, and what evidence comes back?* |

**STRATA's claim belongs to Levels 2 and 3, and to the explicit, inspectable transformation from Level 1 into them.** It does not belong to Level 1.

This is the same decomposition as the experiment identity used throughout chapter 2:

```
Omega = (theta, phi, s, rho)
        L1     L2   L3 L3
```

---

## 2. The claim boundary

> **STRATA does not prescribe an enzyme-capacity, expression, kinetic or regulatory model family. It provides the optimization architecture through which supplied biological assumptions can be represented as explicit mathematical objects and executed using supported solver-native capabilities.**

This sentence is the canonical form. Use it, or a faithful paraphrase, wherever the boundary needs restating.

### 2.1 The two claims this ADR governs

```
STRATA-S2a  biologically supplied advanced constraints can be mapped to appropriate
            mathematical objects and solver-native execution, without making STRATA
            itself a new biological-model class

STRATA-S2b  numerical policy can be represented as a named, versioned object selected
            according to the scientific inference being requested
```

S2a is a Level-1 → Level-2 → Level-3 transformation claim. S2b is a Level-3 claim. Neither is a Level-1 claim, and neither may be written as one.

### 2.2 What may not be claimed

STRATA does **not** invent, and the chapter must not imply it invents:

- SOS1 or SOS2 constraints
- piecewise-linear approximation of non-linear relations
- enzyme-capacity constraints
- growth-dependent macromolecular composition
- solver tuning, or problem-specific optimisation strategy
- kinetic genome-scale modelling

Forbidden sentence forms, recorded verbatim so they can be grepped for:

```
STRATA introduces kinetic GEMs
STRATA introduces SOS2 to metabolic modelling
STRATA extends GECKO with kinetics
STRATA improves ETFL
STRATA implements GECKO / ETFL
```

The last is forbidden **unless an actual tested adapter exists**. None does today. Until one does, GECKO and ETFL are *neighbouring biological frameworks that define a different scientific layer*, and they appear in a scope / related-work table — never in a performance comparison.

---

## 3. Explicit exclusion: growth-dependent biomass composition

**Removed as the flagship STRATA advanced-constraint demonstration.**

ETFL already makes growth-dependent macromolecular composition part of its *biological formulation*, and already uses discrete and piecewise constructs in that context. If STRATA demonstrated its architecture on that relation, the chapter would appear to rediscover — or, worse, to blur — a contribution the thesis credits to ETFL a chapter later.

It may remain:

- in the scope / related-work table of chapter 2, as an example of a Level-1 assumption STRATA *could* carry;
- as a future compatibility example, contingent on a tested adapter.

It may not be:

- the primary STRATA advanced-constraint result;
- a source of any biological novelty claim.

---

## 4. Selection constraints this ADR imposes on E-CONSTRAINTS-R1

A candidate biological relation is **admissible** only if all of the following hold.

1. **The native construct is mathematically necessary.** Adjacency (SOS2) or exclusivity (SOS1) must be essential for the intended relation. A relation that is concave-and-maximised, or convex-and-minimised, with the convex weights appearing in no other row, has a *redundant* adjacency requirement — the convex-hull relaxation already returns the intended envelope. Such a relation is inadmissible as a flagship, however biologically interesting.
2. **The parameterisation already exists in the project** or in a frozen source artifact, with defensible provenance. A value invented for a unit test, a dataclass default, or a placeholder is **not** biology. *We may not invent biological parameters to force a result.*
3. **An exact explicit MILP comparator is constructible** — the same relation encoded with binaries and segment selectors, built independently of the native path.
4. **No overlap with a defining contribution of GECKO or ETFL** (§3, §2.2).

Additionally, SOS1 must not be imposed generically on carbon sources, isoenzymes or transporters where co-utilisation or co-expression is biologically permitted. One-of-K is a claim about the biology, not a convenience.

### 4.1 The authorised negative outcome

If no project-supported real case satisfies 1–4, the recorded outcome is:

```
E-CONSTRAINTS-E_no_existing_real_case
```

In that case the chapter retains a toy exact-positive unit test for the native construct, retains the redundant Michaelis–Menten SOS2 finding as a negative control, documents the suitable candidate class for later work, and **makes no main-text biological capability claim**. This is a legitimate result, not a failure to be worked around.

---

## 5. The negative control is kept deliberately

The existing CHO Michaelis–Menten SOS2 use (a separate workflow) is retained as a **negative control** for as long as the audit shows its adjacency is redundant.

Manuscript-safe interpretation:

> Native mathematical constructs should be used only when they change the intended mathematical representation; the presence of an SOS object in the executable model does not by itself establish that it is scientifically essential.

This is a genuine and slightly uncomfortable finding about the repository's own code, and it is exactly the kind of thing the architecture is supposed to make visible. It is not to be repaired merely to make the control look positive.

---

## 6. Consequences

**Accepted.**

- Chapter 2 gains a defensible boundary against two frameworks that appear later in the thesis, and loses the option of its most convenient demonstration.
- Candidate selection is constrained before any result is seen, so a weak case cannot be rationalised into a flagship.
- A null outcome is pre-authorised and pre-specified, which removes the incentive to force one.

**Costs.**

- The admissible candidate space is materially narrower — in particular it excludes plain saturating uptake laws, which are the most abundant kinetic relations in this repository and whose SOS2 adjacency is provably redundant.
- The flagship may end up being a non-monotone inhibition relation whose parameters have weaker provenance than an enzyme-capacity constraint would have had.

**Not decided here.** Which specific relation is selected; that is E-CONSTRAINTS-R1's candidate screen, judged against §4 and recorded in `results/strata/e_constraints_r1/selection_rationale.md`.

---

## 7. Related records

The execution plan these constraints bind, the chapter text and the thesis
structure are records of the authors' working repository and are not
distributed.
