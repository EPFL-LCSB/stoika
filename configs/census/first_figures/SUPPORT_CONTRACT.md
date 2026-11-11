# CENSUS support contract — first-figures phase

Frozen 2026-09-11, before any biological support outcome was observed.
Phase id `census_first_figures_2026_09_11`.

This document states the scientific object CENSUS measures, the exact meaning
of the bits the implementation actually sets, and the conditions under which
the two coincide. It is deliberately written so that a disagreement between
the two can be *detected*, not assumed away.

---

## 1. The object

Fix a declared case θ: a metabolic model with its steady-state constraint
`S v = 0`, its shipped bounds, a mandatory unselected background `B`, and a
requirement (here: a lower bound on one reaction, typically biomass).

Fix a **counted universe** `J`: an explicitly listed set of components, each
mapped to exactly one chemical or reaction entity and to the solver variables
that represent it.

For a feasible flux `x`, the **support**

> σ_J(x) = { j ∈ J : j is *active* in x }

with "active" defined per component class in §3.

Let

> k* = min { |σ_J(x)| : x feasible in θ }
> F0 = { σ_J(x) : x feasible in θ and |σ_J(x)| = k* }
> A* = ⋃_{S ∈ F0} S            (the **participation union**)

The scientific output of a CENSUS method is a pair of sets with

> **A⁻ ⊆ A* ⊆ A⁺**,   **D_union = A⁺ \ A⁻**.

* `A⁻` means *participation in at least one target support*. It does **not**
  mean membership in every support (that is the intersection ⋂F0, a different
  object), and it does not mean physiological use.
* `A⁺` is a containing set of **components**. It is not a set of all individual
  pathways, and a union is not one combined route. `J` itself is a sound but
  uninformative `A⁺`.
* `D_union` is the **unresolved** set. It is *not* the conservative excess
  `A⁺ \ A*`; the two are reported separately.

**Three different outcomes, never conflated:** the exact union (`D_union = ∅`),
the complete support family (every element of `F0` enumerated with an
exhaustion certificate), and a complete richer-backbone classification (each
`j` labelled always / sometimes / never).

### Initial scope

Strict minimum cardinality only. No slack, no additional subsystem lock, no
pFBA/L1 optimum, no yield face and no secondary selection criterion may
restrict one arm without restricting all of them. Where an existing
implementation does impose such a restriction, that is recorded in
`method_registry.tsv` under `family_match` and the arm is reported as
addressing a **different family**, not as a faster answer to this one.

---

## 2. Enabled bits versus used components

CENSUS implementations do not optimise over supports directly; they optimise
over indicator bits `z_j` with `z_j = 0 ⟹ component j is switched off`. The
object above is defined on *activity*, so the two must be reconciled.

**Claim.** Let `Z(S)` be "the case is feasible with every `j ∈ J \ S` switched
off". Define `k*_enabled = min{|S| : Z(S)}`. If

  (C1) `z_j = 0` genuinely forces component `j` to carry no counted activity
       (no residual band, no leak above the activity threshold),
  (C2) no auxiliary logic forces a bit **on** independently of flux, and
  (C3) the objective is exactly `min Σ_j z_j` with no slack and no secondary
       term,

then `k*_enabled = k*` and

> `{ S : |S| = k*, Z(S) }  =  F0`.

*Proof.* (≥) Any feasible `x` gives `S = σ_J(x)` with `Z(S)` true, so
`k*_enabled ≤ k*`. (≤) If `Z(S)` holds with `|S| = k*_enabled`, take the
witness `x`; by (C1) `σ_J(x) ⊆ S`, so `k* ≤ |σ_J(x)| ≤ k*_enabled`. Hence
equality. Now let `|S| = k*` with `Z(S)` and let `x` be its witness. Then
`σ_J(x) ⊆ S` and `|σ_J(x)| ≥ k*`, so `σ_J(x) = S`: **at the minimum
cardinality, every enabled component is necessarily active**, and the set of
achievable subsets at cardinality `k*` is exactly `F0`. ∎

**This is why the brute-force subset reference is a valid reference**: it tests
achievability of subsets, never activity, and the argument above converts that
into `F0` *at the minimum cardinality only*.

**The argument is not automatically valid** with a positive cardinality slack
(`Σ z ≤ k* + s`), with compulsory auxiliary logic, or with a meaningful-flux
threshold used as a selection criterion rather than a numerical guard — in each
case an enabled-but-inactive bit can survive at the reported optimum. Whenever
CENSUS retains an explicit activity band, the independent reference and every
competitor must implement the same band, and the runner records
`bits_without_activity` and `active_without_bit` on every accepted witness so
the two sets can be compared rather than assumed equal.

### What the repository's implementation actually does

Verified by source inspection on 2026-09-11:

* Bits mean **active**, not merely enabled. `create_activity_witness_constraints`
  (`alternative_states.py:351-386`) emits a Big-M fixed-charge block
  `ε·FU ≤ v_f ≤ ub·FU` (and the reverse twin), with
  `ACTIVITY_WITNESS_EPSILON = 1.0e-8` (`utils/numerics.py:397`). A direction that
  cannot carry ≥ ε has its use-binary pinned to 0 rather than left free
  (`FU_PIN0_*`, `BU_PIN0_*`).
* **Polarity is inverted:** `NU = 1 − FU − BU`, so **`NU = 0` means ACTIVE**
  and the runners maximise `Σ NU` to *minimise* the active count
  (`strategy_runners.py:417`, `:3236-3239`). Any reader of these outputs must
  apply the inversion.
* `1e-8` is therefore an **audit lead that is confirmed for this repository**,
  but it is not raised here to make solving easier, and `utils/numerics.py:390-396`
  itself records that three sibling `1e-8` literals in `validation.py` "claim to
  be kept in sync with this one; they are not."

---

## 3. What counts as one component

**External choices (`J_ext`).** Count **uptake**, not secretion. With the usual
exchange sign convention a counted uptake event is `v_EX < −ε`. Switching a
counted nutrient off disables **uptake only** (`lb ← 0`); the declared
secretion capacity of the same channel is untouched. Duplicate uptake channels
for one chemical component are aggregated only through an explicit
same-component map, and that map is retained with the case. Intracellular
transport is not a separate medium ingredient. Concentrations are never
silently converted into flux bounds; where the source gives no finite cap for
an alternative, a bounded scenario is recorded as an explicit modelling choice
in `case_manifest.json`, not hidden in an importer default.

**Internal fixtures (`J_int`).** Count an explicitly defined **net reaction
once**, not both directional solver variables. A reversible reaction `r` is one
counted component, active iff `|v_f − v_b| > ε`. Two cancelling split fluxes
(`v_f = v_b > 0`, zero net) are **not** activity. Fixture
`f4_internal_signed_net` exists precisely to make a split-variable encoding
that violates this fail visibly.

**Background.** `B` is documented, identical in every arm, and never counted.

---

## 4. Evidence rules

* An **accepted witness** establishes participation for every component it
  validates by activity — not only the component that was queried. It does not
  require a fresh proof of optimality for every query, but it must be obtained
  under the common cardinality lock.
* **Exclusion** requires a valid impossibility or bound argument on the same
  family: accepted infeasibility of the query, or an objective bound strictly
  below the next positive integer. A timeout, a cutoff-pruned "infeasible", an
  ambiguous `INF_OR_UNBD`, "no incumbent", and "no new discoveries" are each
  recorded as their own state and **none of them is an exclusion**.
* **Stagnation is not closure.** `superset.expansion` and
  `superset.convergence_kbest` stop after five consecutive zero-gain iterations
  (`strategy_runners.py:3288-3295`); that terminal state is recorded as
  `convergence`, and their `A⁺` remains the broad sound set.
* **k\* unresolved.** If `k*` is not established, the best incumbent cardinality
  is *not* promoted to a global minimum. The analytic controls still run; the
  affected biological comparison is marked blocked.
* **Interruption never earns a certificate.** A run that is cancelled, times out
  or is killed returns `A⁻` = what it validated and `A⁺` = the broad sound set,
  with `terminal_state` naming the interruption.
* **Every progress snapshot is checked**, not only the terminal set. A method
  whose intermediate `A⁻` ever claimed a non-member fails even if its final
  answer is right.

### Numerical policy (qualification configuration, not a theorem)

`FeasibilityTol = OptimalityTol = IntFeasTol = 1e-9`, `MIPGap = MIPGapAbs = 0`,
`Threads = 1`, `Seed = 0`, `Presolve = 0`, `NumericFocus = 0`,
`activity_eps = 1e-7`, explicit remaining time limit on every call. Cardinality
closure is requested rather than a loose relative gap.

`Presolve = 0` is deliberate and is a *deviation from the repository default*
(`DEFAULT_MILP_CONFIG` ships `Presolve = 2`, `ScaleFlag = 2`,
`IntegralityFocus = 1`, `NumericFocus = 1`, `MIPGap = 1e-6`;
`solvers/config.py:314-327`). Presolve level 2 has previously been measured in
this repository returning a *wrong* optimum together with a matching bound on a
structurally similar cardinality master. Certified reference routes therefore
run at `Presolve = 0`. The historical registry entries are run on **their own**
shipped configuration, which is read back from the native model and recorded,
because changing it would no longer be the historical method.

`activity_eps = 1e-7` for the reference is deliberately *looser* than the
engine's `1e-8` witness epsilon: a component the engine was allowed to activate
at `1e-8` is still counted by the reference, so the reference cannot
under-count what the engine reports.

---

## 5. Allowed method operations

Query objectives, no-good cuts, temporary bound tightenings and probe pins are
legitimate. They must not leak between arms and must not change the target
family unknowingly. Every arm receives a fresh clone or replay of one immutable
context; independent reconstruction with hidden defaults is not permitted.
Per-method preprocessing is counted in that method's cost. Common conditioning
may be performed once, and its measured cost is reported alongside every arm
that consumed it — as an accounted total, never as a fabricated runtime.

---

## 6. Known family mismatches in the current implementation

Recorded here because they are the single most consequential finding of the
registry audit, and because they decide which comparisons are legitimate.

1. **Family A carries two extra restrictions.** `solve_certified_superset`
   runs five stages. Stage 2 locks the *in-subsystem* active count at its
   maximum `S_max`; Stage 3 computes a parsimonious-flux floor `P_floor` and
   Stage 4 then enforces `Σ(f + b) ≤ P_floor·(1 + gap)`. The family those
   strategies enumerate is therefore
   `F0 ∩ {in-subsystem-maximal} ∩ {parsimony window}` — a subset of `F0`, not
   `F0`. CENSUS neutralises both where it can (`in_subsystem_rxn_ids = ∅` skips
   Stage 2; a large `gap` makes the Stage-3 row non-binding) and **measures**
   the residual difference against the exact reference rather than asserting it
   away.
2. **Family B does not share the context at all.** `backbone_by_*` re-solve
   their own master via `solve_master_z_star` and accept no `SupersetContext`.
   They address `F0` directly (no Stage-2/Stage-3 locks) and return a *richer*
   output — obligatory membership as well as participation. The time at which
   such a method has enough information for the union is logged separately from
   the time at which it completes the richer classification, and an early union
   certificate is never inferred retrospectively from the final answer.
3. **The two families return different objects.** Family A returns
   `CertifiedSupersetResult`, family B `BackboneResult`, `dorfman_group_scan` a
   plain 2-tuple and `persistent_variable_backbone_scan` a plain 4-tuple. The
   only existing adapter, `backbone_result_to_certified_superset`
   (`strategy_runners.py:277`), **drops** `wall_time_sec`, `n_milp_solves` and
   `strategy`, and collapses `positive_backbone + flexible`. CENSUS does not use
   it for timing.
4. **`persistent_variable_backbone_scan` has no `undefined` bucket.** Anything
   unproven is silently labelled `optional` (`backbone_scan.py:866`). Under the
   evidence rules above that is an unsound `A⁻`, independent of whether the code
   runs.
