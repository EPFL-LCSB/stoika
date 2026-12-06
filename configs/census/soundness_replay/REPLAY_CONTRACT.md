# CENSUS soundness replay — frozen contract

Phase id `census_soundness_replay_20260914`. Frozen 2026-09-14, before any
repaired classifier was run.

This is an addendum to `configs/census/first_figures/SUPPORT_CONTRACT.md`, which
remains the definition of the scientific object. It fixes (a) the single target
family every ranked arm must address, (b) the cardinality coordinate system, and
(c) what counts as evidence for an exclusion or an exhaustion claim. Nothing in
the biology changes: the two iJN1462 cases, their backgrounds, their growth
requirements and their counted universes are reused byte-for-byte from the
2026-09-11 manifests.

---

## 1. One target family, in original component coordinates

For the declared case θ with counted universe `J_original`:

> `k*_original = min { |σ_J(x)| : x feasible in θ }`
> `F_min      = { σ_J(x) : x feasible in θ and |σ_J(x)| = k*_original }`
> `A*         = ⋃ F_min`
> `A⁻ ⊆ A* ⊆ A⁺`,  `D_union = A⁺ \ A⁻`

`k*_original` is a property of `J_original` and of nothing else. Grouped pools,
reduced pools, phase sub-pools and discovery objectives are **different
coordinate systems** and get different names (§3). One original component counts
once. Fixed background, growth requirement, channel mapping and activity band
are unchanged from the frozen case manifests.

No subsystem lock, no parsimonious-flux face, no topology-group objective and no
positive cardinality slack may silently define another family. Where an
implementation imposes one, the arm is reported as **non-matching family** and
its output is excluded from the common ranking — not deleted, and not quietly
re-labelled.

## 2. Evidence rules for exclusion and exhaustion

These tighten §4 of the original contract in exactly the places the 2026-09-11
run failed.

**A raw solver status is not a scientific proof.** In particular:

| status | what it establishes | what it does NOT establish |
|---|---|---|
| `INFEASIBLE` | the model as posed has no feasible point | — |
| `CUTOFF` | no solution better than the cutoff exists | nothing about feasibility of the scientific query |
| `USER_OBJ_LIMIT` / objective-limit stop | a bound or incumbent target was reached | optimality, infeasibility or absence |
| `TIME_LIMIT`, node/work/solution limit, `INTERRUPTED` | the search stopped | any membership verdict |
| `INF_OR_UNBD` | ambiguous | either of its two readings |

**No automatic `CUTOFF → absent` and no automatic `CUTOFF → family
exhausted`.** A probe that returns any early-stop status and is about to be
written as an absence must first be **re-confirmed in a clean proof view**: the
same scientific query, with the objective cutoff removed and no leftover
discovery artefacts (no-good cuts, temporary pins, tightened objectives) other
than the query constraint itself. If that confirmation is itself inconclusive —
time limit, another early stop, an error — the component is returned
**unresolved** and stays in `A⁺`. It is never re-solved repeatedly until a
preferred answer appears, and all confirmation work is charged to the method.

The raw status is always retained as recorded. It is never rewritten to
`INFEASIBLE` because a guard fired.

**Bound-based exclusion remains legitimate** where the bound, the sense and the
predicate are separately checked: e.g. a valid upper bound strictly below 1 on
an integer-valued "number of new members" maximisation does prove that no new
member exists. What is forbidden is treating a bare status as a proof of an
unrelated predicate.

**Exhaustion.** Accepted infeasibility of the residual problem proves the family
complete only if every no-good cut added so far excludes exactly one
already-accounted-for target support and removes no other family member. Union
closure (`D_union = ∅`) and family completeness (every element of `F_min`
listed) are separate claims with separate evidence, and stagnation is neither.

**Every emitted progress snapshot** is checked against the exact reference, not
only the terminal answer. A run whose intermediate `A⁻` ever claimed a
non-member, or whose intermediate `A⁺` ever dropped a true member, is recorded
as invalid at that transition even if its final answer is right.

## 3. Cardinality coordinate map

Four different integers have been observed under the single name `z_star`. They
are now distinguished by name, and no conversion is applied unless its map is
explicit and checked.

| coordinate | definition | conversion to `k*_original` |
|---|---|---|
| `k_star_original` | min active count over `J_original` | identity |
| `z_inactive_original` | max count of INACTIVE components over `J_original` (what `max Σ NU` returns when the pool is `J_original`) | `k* = |J_original| − z_inactive_original` |
| `z_inactive_reduced` | the same objective over a preprocessed/grouped pool `J_reduced` | **no conversion in general** — a grouped slot may stand for several original components (§4) |
| `z_residual_subpool` | the same objective over a phase sub-pool (e.g. the components an L-prefix left unresolved) | **none** — the sub-pool is not the counted universe |

Every CENSUS result object records: the raw objective value and its sense, the
original universe id and size, the current query-pool id and membership, the
components already fixed active/inactive with their evidence, any grouping
weights and expansion map, and `k_star_original` **or the token `unknown`**.
When it is `unknown`, any downstream construction that needs it is blocked
rather than fed a guess. The exact reference's k\* is never copied into a
method's report to cover a missing internal value; it may be supplied
symmetrically as a declared experimental input, with its conditioning cost
recorded against every arm that consumed it.

## 4. When grouping is allowed

A preprocessing step that collapses components into groups preserves the
component-count objective only under a checked condition:

> if every member of group `G_g` shares one activation decision `y_g` over the
> whole target domain, then the original component count is
> `Σ_g |G_g|·y_g + c_fixed_active`, **not** `Σ_g y_g`.

Using the unweighted count minimises the number of *groups*. On the F2 control
that makes the size-1 support `{a}` tie with the size-2 support `{b,c}`, and the
merged answer `{a,b,c}` is then not an inner bound on the original
minimum-component family. Flux coupling alone does not establish a shared binary
activation decision in every case.

For this replay the safe path is taken: the grouping is **disabled** on the
common ranking arms, and the legacy grouped-objective behaviour is retained as a
separately identified non-matching-family diagnostic. A weighted grouping is
permitted only with a verified cover/disjointness/offset/direction check and a
support reconstruction test; none is claimed here.

## 5. Common execution policy for the ranking

* Numerical profile: **one identical configuration object for every arm** —
  `FeasibilityTol = OptimalityTol = IntFeasTol = 1e-9`, `MIPGap = MIPGapAbs = 0`,
  `Threads = 1`, `Seed ∈ {0,1,2}`, explicit remaining time limit on every call
  — read back from every productive worker.

  **Deviation from the reference policy, measured not assumed.** The
  `SUPPORT_CONTRACT.md` base also specifies `Presolve = 0` and
  `NumericFocus = 0`. Those come from the LP-only subset reference and do not
  transfer to the MILP arms. Isolated by reverting one parameter at a time
  (`scripts/census/diagnose_profile_failure.py`,
  `results/census/soundness_replay_20260914/profile_failure_diagnosis.json`):

  | variant | outcome on the carbon case |
  |---|---|
  | engine's shipped defaults | ran, `A⁻ = 10`, sound |
  | reference base as written | **every family-B entry raised**: the engine's own validator rejected the master solution |
  | reference base + `Presolve = 2` | ran |
  | reference base + `NumericFocus = 1` | ran |
  | `Presolve = 2`, `NumericFocus = 0` | ran, but `A⁻ = A⁺ = 9` — **one true member falsely excluded** |
  | `Presolve = 2`, `NumericFocus = 1` (adopted) | ran, `A⁻ = A⁺ = 10`, sound |

  A profile half the portfolio cannot execute, and which induces a false
  exclusion in an arm that is otherwise sound, is not a common profile. The
  replay therefore pins the tolerances, the gap, the threads and the seed — what
  comparability requires — and leaves `Presolve`, `NumericFocus`, `ScaleFlag`
  and `IntegralityFocus` at the engine's shipped values, identically for every
  arm. *Proof and exclusion re-solves still run at `Presolve = 0`*
  (`persistent_scan_worker._CLEAN_PROOF_PROFILE`): discovery may use presolve, a
  certificate may not rest on it.
* **One productive worker** for the ranked stratum. "Productive" means a native
  solve in flight; a parent process that only orchestrates is not a worker, and
  the claim is checked by sweeping the per-solve intervals for cross-process
  overlap, not by counting process ids.
* Algorithm-specific *discovery* objectives, valid cuts and search policies may
  differ by method and are part of that method's cost. Every *proof or
  exclusion* solve uses the common profile. A method whose knobs cannot express
  the common profile is reported as an explicitly non-matched configuration.
* Budgets: 30 s per analytic method/case, 300 s per biological method/case,
  each inclusive of the method's own preparation, query generation and checking,
  and bounded by the phase cap. These are ceilings, not targets: a method that
  closes naturally stops.
* Every native optimisation call in the phase is pre-authorised as a block
  against one transactional ledger and settled against unique per-call event
  ids, so the cap binds before the calls and a trace read twice cannot be
  counted twice.

## 6. What this phase does not re-decide

The two biological cases keep their 2026-09-11 identities and are **not**
comparable to each other as media: case 1 is a restricted whole-input nutrient
choice over the shipped open exchanges, case 2 is a conditional
carbon-alternative scenario with a declared equal-molar cap and a fixed
nitrogen/oxygen background. `k* = 3` and `k* = 1` are answers to different
questions. The equal-molar cap is a stated modelling choice, not a measured
uptake capacity, and no claim of new biological nutrient capability follows from
it. The SBML-versus-Appendix-S1 oxygen and ammonium discrepancies remain two
separate source records; neither was chosen for producing nicer numbers.
`iYli21` and `iCHO2291` remain **acquired and parsed**, not biologically
qualified.
