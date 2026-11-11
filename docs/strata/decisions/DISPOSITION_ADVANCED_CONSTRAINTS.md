# Disposition — the advanced-constraint (SOS) amendment

**Status:** closed 2026-09-04. Supplementary/scope evidence only. **No paper-level biological SOS2 capability claim is made.**

This record closes the E-CONSTRAINTS line so it is not reopened by accident. Five findings, in the order they bear on the manuscript.

## 1. The abstract SOS path exists and reaches the solver

`add_sos_constraint` is a first-class layer-2 operation (`optim/problem.py:272`), carried through `P_digest_v1` with its variable order preserved — order is semantic for SOS2 — and translated independently by both backend adapters (`gurobi_interface.py:495`, `cplex_interface.py:734`). Verified end to end rather than asserted: a problem carrying one abstract SOS2 set produces `NumSOS == 1` on the built Gurobi model, and the relaxed arm produces `NumSOS == 0`.

## 2. Adjacency *can* be essential — proven on a toy positive control

`TOY_POSITIVE`, a synthetic ordered PWL convex in the maximised coordinate. Native SOS2 and an independently written exact segment MILP both return **1.0** on adjacent weights; dropping adjacency returns **4.5** on the two most distant breakpoints. Gap 3.5.

Declared synthetic. It asserts no biology. Its role is to prove the instrument discriminates — without it, "native and explicit agree" is unfalsifiable, because two encodings of nothing also agree.

## 3. The repository's real SOS2 use is mathematically redundant — retained as a negative control

The CHO Michaelis–Menten uptake cap (in a separate medium-design workflow) with its shipped parameters (Vmax 1.0, Km 0.4, 5 segments). All three arms return **0.9836171310629516**; gap 0.0.

The reason is structural, not numerical. Dropping the SOS2 leaves `{λ ≥ 0, Σλ = 1, C = Σλc_k, q ≤ Σλq_k}`, which projects onto (C, q) as the **upper concave envelope** of the breakpoints. `Vmax·c/(Km+c)` is concave for all Vmax, Km > 0, so the breakpoints lie in concave position and their concave hull *is* the interpolant SOS2 delivers. λ appears in no other row, so there is no coupling that could make adjacency bind. Confirmed analytically to 2.2e-16 over a 201-point grid.

The comment in that workflow claimed the SOS2 "tightens envelope". It does not; corrected, with the proof recorded inline. The construct is kept because it is correct, cheap, and would be needed by a future non-concave or equality-linked law — but it is **not** evidence that a native construct is doing scientific work.

## 4. No existing repository biological case satisfies the frozen admissibility criteria

Ten candidates from eight disjoint search areas, ranked by three adversarial lenses against `ADR_STRATA_BIOLOGY_VS_OPTIMIZATION_SCOPE.md` §4. The front-runner — the yeast9 Crabtree coefficient family, first choice of five of eight screens — **passes** the mathematical-necessity criterion decisively (q_EtOH(μ) convex; arm A/B 0.0000 vs arm C 2.3931 at μ = 0.20) and **fails** two others:

- **substrate blocked:** yeast9 canonical dTFA growth is `-0.0` against source FBA `0.08584`; the project has marked it `blocked_pending_thermodynamic_resolution`;
- **artifacts unreproducible:** all six coefficient vectors predate the 2026-08-09 transport-ΔG correction, which is chapter 2's own contribution;
- **scope:** the Crabtree switch appears only under an imposed 8 mmol gDW⁻¹ h⁻¹ O₂ uptake cap — the pre-GECKO device — in a thesis crediting GECKO a chapter later.

Terminal status: **`E_no_existing_real_case`**. No biological parameters were invented to force a positive.

## 5. Therefore

The manuscript may say that STRATA exposes advanced mathematical constructs as typed, backend-translated operations, and that it makes visible when such a construct is *not* doing work. It may **not** say that STRATA has demonstrated an essential biological SOS2 use case.

That is a strength rather than a gap: the architecture's value here is that it let the redundancy be *measured* rather than assumed, on the repository's own code.

## Reusable admissibility criterion

> For a piecewise-linear relation on convex weights, adjacency is essential **iff** the graph is non-concave in the maximised coordinate (or non-convex in the minimised one), **or** the weights appear in a row other than the three defining ones. Compute divided differences of the ordinate against the abscissa: non-decreasing ⇒ convex, non-increasing ⇒ concave.

Mechanical, and screens any future candidate before a solve is paid for.

## Not reopened here

A literature-derived biological PWL example may be added later if the core STRATA paper needs one. That search is explicitly **not** part of this line and should not be restarted without a decision to do so.

## Evidence

`results/strata/e_constraints_r1/` (registry, selection rationale, three-arm tables, negative-control table, REPORT.md); `tests/unit/strata/test_ordered_pwl_constructs.py` (24 tests).
