# Isolating execution architecture on one frozen mathematical problem

The first benchmark run. Bounded, self-contained, and deliberately narrow: it holds
the complete emitted numerical problem fixed, varies only the interface through
which that problem is constructed and driven, and measures where the time goes.

Everything here is about construction and execution. Nothing here is a claim
about thermodynamic modelling, about which formulation is biologically better,
or about which framework a user should adopt.

## 1. What the earlier observations are, and are not

Eight corrections are carried forward from the preceding work and are treated
as binding throughout.

**Equal Gibbs boxes do not make equal problems.** Matching the ΔG interval on
every reaction matches one family of bounds. It does not match variable sets,
row sets, senses, big-M values, integrality scope, or emitted order. Two
problems can carry byte-identical Gibbs boxes and still be different
optimisation problems. The earlier matched-thermo comparisons therefore
compared *pipelines that agreed on one input*, not *one problem under two
interfaces*. That is exactly the gap this phase closes: here, equality is
asserted over the entire emitted problem and checked, not over a chosen subset
and assumed.

**A pandas layer is not optlang.** Where a timing gap was previously attributed
to "optlang overhead", the measured arms also differed in result assembly,
dataframe construction, dictionary materialisation and object churn. Those are
separable costs. This phase separates them by contract (E0 vs E1) and by
component (update / native solving / framework return / audit), so no single
number is asked to carry an attribution it cannot support.

**A witness is not a pandas Solution.** Returning a checkable assignment and
returning a user-facing table are different deliverables with different costs.
The two contracts below are defined by the *information* delivered, not by any
API method name, and each route supplies that information through its own
efficient documented path.

**A native-only route is a legitimate control, not "ordinary public pyTFA".**
Route O replays a frozen registry through optlang. It executes no part of
pyTFA's biological preparation — no compound matching, no ΔG assignment, no
charge or compartment handling. It is therefore reported as "optlang interface
on a pyTFA-derived problem" and never as pyTFA. Likewise route G is a
direct-native control, not a framework anyone ships.

**Node and iteration differences locate a difference; they do not prove its
cause.** Search-tree statistics are recorded per cell and used to *confirm that
the arms solved the same problem the same way*. They are not used to argue that
one interface caused a solver behaviour.

**"Every millisecond is native solving" was limited by timer scope.** The
earlier statement reflected what the timers enclosed. Here the timers enclose
the update, the solve and the return separately, and the solver's own `Runtime`
is recorded alongside the wall time so the residue attributable to the
interface is visible rather than inferred.

**All three organisms are retained, Recon3D included.** A result that weakens on
the largest case is reported on the largest case.

**Build ratios were pipeline observations.** Until the boundaries of what each
timer enclosed were checked, the construction ratios could not be read as an
interface property. This phase re-derives them from a single registry so the
boundary is explicit.

An existing panel (`panel_isolation`, in a figure script of the authors' working
repository that is not distributed)
was examined first, as required, to see whether it already answered the new
question. It does not: it wraps an *already-built* native model
(`OG.Model(problem=raw)`), so it measures optlang driving a problem it did not
construct. The question here is what construction costs, so a neutral registry
was needed.

## 2. The frozen object

`scripts/strata/benchmark/arch_registry.py` exports the complete emitted problem
losslessly: variable ids, domains and bounds; ordered sparse rows with senses
and right-hand sides; the objective with its constant and direction; general,
indicator and SOS constructs if any exist. Floats round-trip through
`float.hex()`, because a rounded human-readable table cannot regenerate an
input, and an MPS round-trip would prove only that Gurobi can reload its own
file — not that two independent reconstructions agree.

The exported object is the problem pyTFA's pipeline emits. Its charge policy,
ΔG means, uncertainty intervals, unit convention and reaction coverage are
recorded **as found** and are not altered to resemble STRATA's. Reconstructing
it through a generic mathematical layer endorses none of it.

Acquisition and preparation time is recorded in the registry's provenance block
and is **not** charged to any comparative route.

## 3. The three routes

| route | what it is | what it is not |
|---|---|---|
| **O** | optlang's variables, constraints and objective, built through its supported batch API and driven by supported optlang operations | not pyTFA; not permitted to bypass optlang |
| **S** | STRATA's `AbstractOptimizationProblem` and its production native translator `GurobiInterface.build_problem_from_abstract` | not an MPS load returning a native handle — that would time a file reader, not the abstract layer |
| **G** | direct `gurobipy` construction from the same registry | not a framework anyone ships; a floor, not a competitor |

Every route builds in the registry's emitted order and uses efficient supported
batch construction. An intentionally slow optlang baseline would be a rigged
control.

## 4. The equality gate

`scripts/strata/benchmark/arch_equality.py` compares the three native models field by
field: variable count, name, domain, lower and upper bound, objective
coefficient; row count, name, sense, right-hand side and full sparse term list;
objective sense and constant; general constraint and SOS inventories. It returns
one of three verdicts — *strictly controlled native input* (identical including
row and column order), *semantic representation match* (same problem, different
order), or *NOT EQUIVALENT*.

The gate is adversarial by construction: `tests/unit/strata/test_arch_equality_gate.py`
perturbs a coefficient, a bound, an integrality type, an objective sense and a
row count, and requires the gate to return *NOT EQUIVALENT* for each; it also
requires that a permuted variable order be denied the *strictly controlled*
verdict, and that the gate name which field diverged rather than only counting
differences.

## 5. The two output contracts

Both contracts are identical in every arm. Neither is defined by an API method.

**E0_ENDPOINT** — objective, status, termination, and where the problem class
defines them the bound and gap. Native-reported optimality is recorded
*separately* from independently audited evidence; they are not the same claim.

**E1_AUDITED_PRIMAL** — every required primal coordinate including
thermodynamic auxiliaries, over the complete variable registry; plus objective,
status and termination; plus the same independent checks in each arm, run from
the returned assignment: worst row residual, worst bound violation, worst
integrality deviation, integrality scope, coordinate count, and the objective
recomputed from the assignment rather than read from the solver.

E1 requires *information*, not a container. Route O uses optlang's batch
`primal_values`, route S uses `Solution.primals`, route G uses gurobipy's batch
`getAttr("X", …)`. No route is forced to construct a convenience object it would
not normally build, and none is denied one it normally would.

Acceptance allowances were fixed before the first outcome was seen: row residual
1e-6, bound violation 1e-6, integrality 1e-6, objective recomputation 1e-6
relative, accepted status native OPTIMAL. Meeting them is a numerical
qualification under stated allowances — not a proof of exact arithmetic, and not
a statement about the biology of the underlying model.

The audit is the same code on every arm, so it is a constant additive term. It
is timed separately as `audit_s` and can be removed from any interface
comparison without re-running anything.

## 6. What could not be set through each interface

A parameter that an interface cannot express is recorded as a capability
finding, not silently worked around. Every consequential parameter is read
*back* off each native model before any timed work, so the settings table states
what was actually in force rather than what was requested.

The notable gap: optlang's Gurobi `Configuration` exposes five settable
properties plus three tolerances — and **no MIP-gap knob at all**. `lp_method`
and `qp_method` both write `Method`. `presolve` maps False→0, True→2, anything
else→−1, and `interface.Model.optimize` silently retries at `Presolve=2` when
`presolve == "auto"`. Route O is therefore conditioned with `presolve = False`,
which both pins `Presolve=0` and disables that silent retry; parameters optlang
cannot express are set on the native model underneath so that the *problem plus
settings* stay frozen across arms, and the inability to express them is reported
here rather than hidden.

## 7. Budgets and stopping

| budget | value |
|---|---|
| elapsed window | 4 h from the issuing instant, last 30 min reserved for delivery |
| stop launching | 3 h 30 m |
| native optimise calls | ≤1,200, of which ≤80 setup/test/reference |
| workers | 1 |
| solver threads | 1 |
| LP time limit | 30 s |
| MILP time limit | 120 s |

No window renews itself. Every native call is reserved in a durable SQLite
ledger *before* it is issued, so an over-budget call is never made and then
discarded. Extraction-only repetitions are logged in a separate table and
consume no part of the solve budget, because they issue no native call.

## 8. Results — iJO1366 (`PUB_EC`)

The frozen problem: 14,699 variables, 13,768 rows, 5,166 binaries, 48,751
nonzeros, 0 general constraints, 0 SOS. Acquisition 23.97 s, charged to no
route.

### 8.1 The gate

| comparison | verdict | differences |
|---|---|---|
| STRATA vs direct-native | strictly controlled native input | 0 |
| optlang vs direct-native | strictly controlled native input | 0 |

Identical coefficients, senses, domains, bounds, objective **and** row and
column order. Non-mathematical solver state is absent in all three: no start
vectors, no branch priorities, no variable hints, no lazy rows, no partitions,
`NumStart = 0`.

### 8.2 Construction — the entire optlang penalty lives here

> **CORRECTED — see §11.** The 1,503x figure below measures ONE optlang idiom,
> `Constraint(expression)`, which is not the idiom cobrapy and pyTFA use. Built
> the way they build, optlang takes 2.96 s here, not 167.46 s, and the ratio is
> **11.4x** against STRATA rather than 600x. The table is kept as measured; §11
> gives the corrected comparison and explains the difference. Do not quote the
> 1,503x number.


Five paired builds per route, medians with IQR:

| route | total (s) | interface objects | row emission | native flush | row share |
|---|---|---|---|---|---|
| direct-native control | **0.111** [0.111, 0.113] | 0.033 | 0.074 | 0.005 | 66.6 % |
| STRATA on the reference formulation | **0.211** [0.208, 0.211] | 0.056 | 0.154 | 0.000 | 73.2 % |
| optlang on a pyTFA-derived problem | **167.457** [167.298, 167.466] | 0.233 | 167.136 | 0.004 | **99.8 %** |

STRATA is 1.9× the direct-native floor. optlang is **1,503×** it.

The shape matters more than the ratio: optlang's interface-object creation is
0.233 s — of the same order as the other two routes. **99.8 % of its cost is row
emission.** This is not "optlang objects are expensive"; it is the
constraint-addition path specifically.

### 8.3 Execution — the interface almost disappears

Three counterbalanced blocks, eight targets, both extrema, both contracts:
144 measured cells per route, 432 in total.

**All 96 cells paired across all three routes agree exactly** — identical
objective value (worst relative deviation 0.000e+00), identical iteration
counts, identical node counts. The three arms did the same search on the same
problem. No block-order effect is visible in either native solving or interface
cost.

| route | E0 interface cost | share of ready result | E1 interface cost (audit excluded) | share |
|---|---|---|---|---|
| direct-native control | **0.24 ms** [0.21, 0.25] | 0.20 % | **5.76 ms** [5.23, 6.29] | 4.46 % |
| STRATA | **0.26 ms** [0.21, 0.27] | 0.22 % | **19.43 ms** [18.81, 20.87] | 13.71 % |
| optlang | **0.35 ms** [0.30, 0.38] | 0.30 % | **14.26 ms** [14.00, 14.78] | 10.45 % |

Native solving is 115–118 ms in every arm. The independent audit costs
5.46–5.62 ms and is the same code everywhere, so it is excluded from the
interface columns.

The percentages are a property of *this* problem, not of the interfaces: the
same 0.24–0.35 ms of E0 interface cost would be a fifth of the total on a
millisecond LP. The transferable quantity is the absolute cost per endpoint.

### 8.4 Extraction alone — and a result that runs against expectation

Five repetitions per route on an already-solved state. The solver's `Runtime`
was verified unchanged in every repetition, so no native call was issued.

| route | own retrieval | alignment to registry order |
|---|---|---|
| direct-native control | **4.98 ms** [4.76, 5.25] | 0.00 (built in registry order) |
| optlang | **12.29 ms** [12.28, 12.83] | 1.07 ms |
| STRATA | **17.54 ms** [17.38, 17.76] | 0.75 ms |

**STRATA's full-primal retrieval is 1.43× optlang's, not faster than it.**

The mechanism is located, not inferred.
`GurobiInterface.get_primal_values` loops
`for name, var_obj in self._var_map.items(): primals[name] = var_obj.X` —
14,699 individual attribute reads, each a separate crossing into the solver's C
layer. optlang's `_get_primal_values` returns `self.problem.X`, a single batch
fetch, and gurobipy's `getAttr("X", vars)` is likewise one call. Alignment was
measured separately precisely so it could not be blamed: at 0.75 ms it accounts
for 4 % of STRATA's extraction cost.

No change was made. Fixing this is outside the scope of this phase.

### 8.5 Evidence

All 432 measured cells were reported optimal by the solver, and all 144 audited
cells passed the independent checks:

| quantity | worst over all audited cells | allowance |
|---|---|---|
| row residual | 2.611e-12 | 1e-6 |
| bound violation | 2.389e-12 | 1e-6 |
| integrality deviation | **0.000e+00** | 1e-6 |

Coordinates returned 14,699 of 14,699 required; integrality scope 5,166. The
objective was recomputed from the returned assignment in every audited cell, not
read from the solver.

Native-reported optimality and audited evidence are counted separately and
agreed here: 144/144 on both.

### 8.6 What each interface can say about the solver

Probed, not asserted: each of 19 consequential parameters was set through each
interface's own public surface and read back off the native model.

| route | expressible | cannot express |
|---|---|---|
| STRATA | **19 / 19** | — |
| direct native | **19 / 19** | — |
| optlang | **6 / 19** | Threads, Seed, MIPGap, MIPGapAbs, NumericFocus, IntegralityFocus, ScaleFlag, MIPFocus, Cuts, Heuristics, Symmetry, LPWarmStart, Crossover |

optlang can express Presolve, Method, OutputFlag and the three tolerances (plus
TimeLimit via `configuration.timeout`, which is set separately here). Its Gurobi
`Configuration` has no MIP-gap control at all — while optlang's *CBC* interface
does expose one (`max_mip_gap_abs`), so this is specific to the Gurobi interface
rather than to optlang's design. Parameters optlang cannot express were set on
the native model underneath so the problem *and its settings* stayed frozen
across arms; the inability is reported rather than hidden.

## 9. Results — Yeast8.3.4 (`PUB_SC`)

24,784 variables, 24,089 rows, 7,938 binaries, 82,734 nonzeros. Acquisition
47.71 s, charged to no route.

**Declared cap.** Repetitions were reduced for this organism to fit the launch
boundary: 2 paired builds instead of 5, and 2 counterbalanced blocks instead of
3 — two being the minimum that still counterbalances (G,S,O then O,S,G). Targets
(8, both extrema), contracts, extraction repetitions (5) and every solver
setting are unchanged. The counts are runner arguments and are echoed into the
run log.

Gate: **PASS**, *strictly controlled native input*, 0 differences for both
comparisons. All 64 cells paired across the three routes agree exactly —
identical objective (worst relative deviation 0.000e+00), iteration counts and
node counts. All 192 measured cells native-optimal; all 96 audited cells within
allowance.

| route | construction (s) | row share | E0 interface | E1 interface (audit excluded) | extraction only |
|---|---|---|---|---|---|
| direct-native control | **0.178** | 64.9 % | 0.28 ms (0.09 %) | 8.39 ms (2.62 %) | **7.86 ms** |
| STRATA | **0.546** | 75.8 % | 0.27 ms (0.09 %) | 33.66 ms (9.78 %) | **30.20 ms** |
| optlang | **62.912** | 99.5 % | 0.39 ms (0.13 %) | 23.71 ms (7.06 %) | **21.01 ms** |

Native solving is 300–305 ms in every arm; the independent audit is 9.2–9.4 ms
and identical code everywhere.

Every qualitative finding from iJO1366 reproduces: the optlang penalty is
construction and essentially nothing else (99.5 % of it row emission); at the
endpoint contract all three interfaces are within 0.12 ms of each other; and
STRATA's full-primal retrieval is again the slowest of the three, 1.44× optlang's
(iJO1366: 1.43×).

### 9.1 Size does not explain the construction cost

Yeast8.3.4 is the larger problem on every axis and optlang builds it in **62.9 s
against iJO1366's 167.5 s** — 2.7× faster on 1.7× the nonzeros and 1.75× the
rows.

| | iJO1366 | Yeast8.3.4 |
|---|---|---|
| variables / rows / nonzeros | 14,699 / 13,768 / 48,751 | 24,784 / 24,089 / 82,734 |
| optlang construction | 167.46 s | 62.91 s |
| per nonzero | 3.43 ms | 0.76 ms |
| optlang ÷ direct-native | 1,503× | 353× |
| STRATA ÷ direct-native | 1.9× | 3.1× |

So problem size is not the driver, and a phase whose purpose is to say where
time goes should not leave that unexplained. It is investigated in §11 by timing
each row individually against that row's structure — with no native call issued,
so it consumes no part of the solve budget.

### 9.2 One numerical note

Yeast's worst row residual over 96 audited cells is 9.999e-08, against 2.611e-12
on iJO1366 — five orders of magnitude larger, though still an order of magnitude
inside the 1e-6 allowance fixed before the first outcome. Worst bound violation
5.772e-08; integrality deviation exactly 0.000e+00. This is a property of the
frozen yeast problem and its `FeasibilityTol` of 1e-7, identical in all three
arms, and it is recorded rather than smoothed.
## 11. Correction — the first optlang route was a rigged control

The order warned that "an intentionally slow optlang baseline would be a rigged
control". Route O was one, unintentionally, and the row-cost probe caught it.

### 11.1 What the probe found

`arch_rowcost.py` times each row's emission individually against that row's
structure, issuing no native call. The cost is not spread over the problem; it
is concentrated in a handful of very dense rows:

| frozen problem | rows | rows with >=101 terms | their share of row-emission time |
|---|---|---|---|
| iJO1366 TFA (MILP) | 13,768 | 19 | **96.3 %** |
| Yeast8.3.4 TFA (MILP) | 24,089 | 30 | 71.8 % |
| iJO1366 FBA (LP) | 1,805 | 19 | **98.6 %** |

And within those, essentially one row. The cytosolic proton balance `h_c`
carries 1,952 terms and costs **115.13 s of iJO1366's 145.2 s**; in the LP it
carries 2,062 terms and costs 134.41 s of 161.7 s. Yeast's proton row
(`s_0793_c`) carries 1,232 terms and costs 25.75 s.

Cost is steeply superlinear in terms per row: 0.22 ms at 1-2 terms, 0.51 at
3-5, 1.06 at 6-20, 11.9 at 21-100, and thousands at 101+. A 1.7x denser row
costs 7.1x more; a 2.7x denser row costs 61x more (empirically ~ terms^3.7-4.1
over this range).

**This is what made optlang's construction non-monotonic in problem size.**
Yeast8.3.4 is larger on every axis but its densest row is smaller, so optlang
builds it faster. The iJO1366 LP is 7.6x smaller in rows than the TFA MILP yet
costs more, because its proton row is slightly denser. Size never was the
variable; one metabolite was.

### 11.2 Why that made route O unfair

`build_O` hands `Constraint` a finished expression built with `sum(c * v)`.
That is a documented optlang API and on sparse rows it is fine. Neither cobrapy
nor pyTFA uses it for genome-scale rows: they create the constraint empty and
accumulate coefficients through `set_linear_coefficients`, which writes
straight to the solver instead of canonicalising a symbolic sum.

Measured on the same rows, same session:

| iJO1366 row | terms | `Constraint(sum(c*v))` | `Constraint(Zero)` + `set_linear_coefficients` | ratio |
|---|---|---|---|---|
| `h_c` | 1,952 | 122.976 s | **0.006 s** | 20,746x |
| `h2o_c` | 1,146 | 17.040 s | 0.003 s | 5,920x |
| `atp_c` | 718 | 1.911 s | 0.002 s | 970x |
| `adp_c` | 554 | 1.168 s | 0.001 s | 816x |

One interface, two supported ways to express the same row, four orders of
magnitude apart. Reporting only the first as "optlang" would be indefensible.

### 11.3 The corrected comparison

Route **P** was added: optlang built the way cobrapy and pyTFA build. It passes
the same gate at the same level — *strictly controlled native input*, 0
differences against the direct-native control, identical coefficients, senses,
domains, bounds, objective and row/column order.

iJO1366 TFA MILP, seven paired builds, medians with observed range:

| route | construction | x direct-native |
|---|---|---|
| direct-native control | **0.199 s** [0.098, 0.220] | 1.00 |
| STRATA on the reference formulation | **0.259 s** [0.180, 0.267] | 1.30 |
| optlang, `set_linear_coefficients` idiom | **2.963 s** [2.902, 3.018] | 14.9 |
| optlang, `Constraint(expression)` idiom | 167.46 s [167.30, 167.47] | 842 |

**STRATA constructs this problem 11.4x faster than optlang used the way real
tools use it.** That is the number to quote. The 600x from §8.2 is withdrawn.

The 842x row is not deleted, because it is a real trap: a user who writes the
natural one-line expression hits a 56x cliff over the accumulating idiom, and
optlang gives no indication that the two differ.

### 11.4 What survives unchanged

Everything measured after construction. The gate verdicts, the 160 paired cells
agreeing exactly on objective, iterations and nodes, the audited evidence, the
endpoint-contract result that all interfaces sit within 0.12 ms of each other,
and the extraction measurements are all independent of how the problem was
built. Only the construction ratio moves.
