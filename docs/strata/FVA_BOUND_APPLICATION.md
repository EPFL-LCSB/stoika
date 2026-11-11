# Applying flux variability bounds

Release correction: 2026-10-04. This changes production writeback semantics;
it does not recompute or replace any frozen STRATA experiment.

`apply_variability_results(model, results, variable_type="flux")` now tightens
the model's **current** reaction bounds. After the existing numerical
normalization of each incoming interval, the applied interval is

```text
[max(current_lower, result_lower), min(current_upper, result_upper)]
```

This preserves medium limits, closed reactions and fixed growth targets when
buffering or a result computed under different constraints reaches outside
the current interval. `tighten_flux_bounds_via_fva` explicitly uses this policy.
The two production call sites of another workflow describe tightening and inherit it.

For a deliberate replacement, including widening or moving an interval past
its former endpoints, use the explicit keyword:

```python
from stoika.analysis.variability_analysis.application import apply_variability_results

stats = apply_variability_results(
    model, results, variable_type="flux", flux_bound_policy="replace"
)
```

`apply_flux_vva_results` forwards the same keyword. The new argument is
keyword-only; existing positional arguments retain their meanings. Its
default is `"tighten"`. The policy does not change concentration or Gibbs
writeback; requesting `"replace"` for those variable types raises `ValueError`.

An empty intersection produces a warning and increments
`stats["variables_skipped"]`; neither the reaction bounds nor its existing
flux metadata change. This also applies when the disjoint gap is smaller
than the comparison tolerance. The routine does not claim that skipped
results were feasible or applicable. Callers should inspect the returned
counts. The input dataframe remains unchanged. `fva_flux_min` and
`fva_flux_max` store the bounds actually applied, including clipping and
updates ignored within tolerance.

## Numerical scope

This correction preserves existing constraints; it is not a mathematical
feasibility check or a test that supplied results came from the current model.
Existing interval normalization remains: values near zero are rounded, and
equal or nearly equal endpoints are separated by the requested tolerance.
Changes no larger than that tolerance are not applied when both endpoints
are within tolerance. Thus a previously closed `[0, 0]` reaction remains
exactly closed, but an incoming `[0, 0]` on a previously broad interval can
still become `[-tolerance, +tolerance]` in generic writeback.

The separate `snap_and_buffer_fva_envelope` helper snaps magnitudes below
`max(lp_feasibility_tolerance, 1e-8)` to zero, then applies a sign-preserving
buffer. The `1e-8` activity threshold is a workflow convention, not proof
that every smaller flux is biologically irrelevant. Tiny biomass demands
need checks at their own scale. This release correction does not change
that threshold or the normalization policy.

Flux and energy tolerances have different units. For a flux-use constraint
`v <= M * y`, binary integrality tolerance permits a directional flux scale
of approximately `M * IntFeasTol`, with row-feasibility tolerance also relevant.
A small full-primal residual alone therefore does not establish that inactive
directions carry exactly zero flux. The yeast pilot's fixed-direction
completion checks address that separate question. Neither bound tightening
nor a single activity threshold replaces those checks.

## Separate Gibbs writeback correction

The October 4 flux correction left an identified standard-Gibbs issue
unchanged: interval halfwidths were stored as standard deviations and then
multiplied by the builder's confidence factor on rebuild. The subsequent
October 5 correction makes nonempty `dg_std` writeback fail before mutation,
because recentering shared uncertainty rows would remain unsafe even after
correcting that scale factor. See the
[standard-Gibbs writeback contract](DG_STANDARD_GIBBS_WRITEBACK.md) for the
current behavior and regression. The frozen October 4 release and numerical
records retain their original bytes.

## Verification and source

The new regression uses real reaction bounds and their coercion recorder,
with no solver construction. It checks preservation of medium/growth/closed
bounds, actual interval tightening, disjoint and sub-tolerance disjoint
intervals, explicit replacement, metadata, and input dataframe immutability.
One regression mocks only FVA and exercises the real buffer and writeback
chain. Together with the existing buffer and exchange-span tests:

```bash
python -m pytest -o addopts= -q \
  tests/unit/analysis/test_flux_vva_writeback.py \
  tests/unit/analysis/test_tighten_flux_bounds_buffer.py \
  tests/unit/analysis/test_tighten_flux_bounds_exchange_spans.py
```

Result: **33 passed**. No optimizer calls or frozen numerical producers were
changed.

- [Application API and normalization](../../src/stoika/analysis/variability_analysis/application.py)
- [Focused writeback regressions](../../tests/unit/analysis/test_flux_vva_writeback.py)
- [Reaction bound setter and coercion recorder](../../src/stoika/core/reaction.py)
- [Problem builder's standard-Gibbs interval](../../src/stoika/optim/problem_builder.py)
- [Numerical constants and distinct flux/energy roles](../../src/stoika/utils/numerics.py)
