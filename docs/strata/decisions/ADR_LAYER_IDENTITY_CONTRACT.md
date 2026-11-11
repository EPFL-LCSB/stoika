# ADR — the layer-identity contract

**Status:** accepted 2026-09-04. Binding on `B_digest_v1`, `P_digest_v1` and every experiment that reports them.

Supersedes the ambiguous wording in the previous phase report, which said both that `P_digest_v1` excludes "the formulation choice" and that the big-M/indicator difference localises partly to `formulation`. Exactly one of those can be true. This record fixes which.

---

## 1. The contract

| Object | Answers | Includes | Excludes |
|---|---|---|---|
| `B_digest_v1` | *what science?* | stoichiometry, identities, flux bounds, objective + direction, medium/exchange condition, compartment identities and conditions, thermodynamic source and its condition-dependent inputs, declared protected/candidate/task sets | formulation, backend, numerical policy, **load path**, emission order |
| `P_digest_v1` | *what mathematics was emitted?* | variables with domains and bounds, linear rows, quadratic terms, indicator and general constraints, SOS objects (order semantic), objective expression + direction | backend identifiers, solver runtime state, requested/effective solver parameters, **the formulation label**, emission order |
| execution identity | *how was it run?* | backend, `profile_digest`, requested vs effective parameters read back off the live solver | — |

## 2. The formulation label is provenance, not identity

**Decision: `formulation` is reported beside `P_digest_v1` as `formulation_label` and does NOT enter the hash.**

This is permissible only because the label is **redundant** — the emitted mathematical objects already determine the distinction. Measured on `e_coli_core` with the label withheld entirely:

```
bigm      digest-without-label : bc84d600f456c78d
indicator digest-without-label : 20b5699dcb267ef7
distinguished without the label: True
components that differ         : {constraints, indicator_constraints}
```

Why exclusion is the right choice rather than a convenience:

- hashing the label would make the identity depend on how a build was *described* rather than on what it *emitted*;
- two builds emitting identical mathematics under different labels would falsely read as different problems;
- worse, a build whose label said `indicator` while emitting big-M rows would falsely read as correct. Excluding the label makes that mislabelling *detectable* rather than *encoded*.

Guarded by `tests/unit/strata/test_layer_identity_mutation_matrix.py::TestTheFormulationLabelIsNotHashed`, including the test that would forbid this exclusion if the emitted objects ever stopped distinguishing the encodings.

## 3. The identity table

| change | B changes? | P changes? | execution changes? |
|---|---|---|---|
| load path only | **no** | no | no |
| medium / flux-bound biology change | **yes** | yes, after compile | possibly |
| big-M ↔ indicator, same biology | **no** | **yes** (rows + indicators) | yes, emitted structure |
| solver backend only | no | no | **yes** |
| feasibility tolerance only | no | no | **yes** |
| thermodynamic input perturbation (1e-6 kJ/mol) | **yes** | yes, after compile | possibly |
| compartment pH / ψ / I change | **yes** | yes, after compile | possibly |
| objective coefficient in the scientific problem | **yes** | **yes** | yes, after emission |
| emission order only | no | **no** | no |

### 3.1 The objective-coefficient convention, stated explicitly

**Rule: the objective is part of the biological study identity.** A change to which reaction is optimised, its coefficient, or the direction moves `B_digest_v1`.

Rationale: in this project the objective is a *scientific* choice — which biomass, whether growth or a cardinality is being optimised, which direction — not a solver detail. Two runs optimising different objectives on the same network are different studies, and reporting them under one biological identity would defeat the purpose of having one. The cost of this convention is that a purely mathematical re-parameterisation of the same science (say, scaling the objective by 2) reads as a different instance; that is accepted, because the alternative silently merges genuinely different questions.

## 4. What the identities do NOT establish

`B` identical + `P` different + matching objectives + mutually feasible transferred witnesses **does not prove global equality of two feasible sets.** It establishes agreement at the tested points under the frozen numerical semantics. A global-equivalence claim needs a separate symbolic or exhaustive fixed-assignment proof, which has not been done.

## 5. Related

`core/state_digest.py`, `optim/canonical.py`, `optim/inspection.py`.
