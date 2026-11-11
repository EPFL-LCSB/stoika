# Standard-Gibbs variability writeback

Release correction: **2026-10-05**. This changes the current production API;
the frozen October 4 bundle and earlier experiment inputs/results remain
unchanged.

`apply_variability_results(model, results, variable_type="dg_std")` now raises
`NotImplementedError` for a nonempty, correctly shaped result dataframe on a
`ThermoModel`, before changing any model data. The submodel wrapper has the
same behavior; `missing_variable_action="skip"` does not suppress this error.
An empty dataframe with `minimum` and `maximum` columns remains without effect.
The existing model-type and dataframe validation still applies.

This guard concerns **applying** the result. Calculating and inspecting
standard-Gibbs variability through `gibbs_energy_std_variability_analysis`
remains supported. Flux, concentration and actual-Gibbs writeback retain
their existing contracts. `apply_gibbs_vva_results` applies **actual** Gibbs
results (`DG_`), not standard-Gibbs results (`DGSTD_`).

## Why the old conversion was unsafe

The builder interprets `dG_prime_o_r` as the central estimate `mu`, and
`dG_prime_o_r_unc` as a standard deviation `sigma`. Before shared-component
relaxation, its marginal interval is

```text
DGSTD in [mu - c * sigma, mu + c * sigma].
```

The confidence factor `c` resolves from the model setting first, then the
builder setting, then the default `1.96`. The old writeback instead stored
the midpoint and **halfwidth** of the variability interval as `mu` and
`sigma`. For example, applying `[9, 12]` stored `(mu, sigma) = (10.5, 1.5)`;
the default next build produced `[7.56, 13.44]`, not `[9, 12]`.

Dividing the halfwidth by `c` could reproduce an independent box when the
units, factor and sanitization policy are fixed. It would still replace
the scientific estimates with extrema obtained under the model's other
constraints. Those extrema are not a newly estimated statistical standard
deviation. The current writeback API has no explicit contract separating
that reparameterization from bound tightening.

Shared uncertainty makes the distinction essential. For a covered reaction,
the builder also imposes a row of the form

```text
DGSTD_j - U_j * z - residual_j * w_j = mu_j.
```

Changing `mu_j` to the midpoint of a projected variability interval shifts
this equality while retaining the original shared basis. Merely correcting
the division by `c` would therefore change the joint feasible set. Shared
component relaxation can additionally widen each marginal box by
`sum_k abs(U_jk) * slack_k`; an interval-to-sigma conversion must not apply
that widening twice.

The result dataframe also does not declare energy-unit provenance or a
builder-only confidence override. The current builder uses reaction energy
units to select the matching gas constant for `RT`; a numeric interval must
be interpreted in that same unit system. Finite-value sanitization and
uncertainty caps are further reasons to verify a rebuild, rather than assume
that a stored midpoint/halfwidth reconstructs the supplied endpoints.

## Supported use and remaining work

Keep standard-Gibbs variability results as analysis outputs. There is
currently no supported automatic model writeback for those intervals, and
the error deliberately has no override that reinstates the unsafe behavior.
Do not bypass it by copying interval halfwidths into source uncertainty data.

A future bound-only implementation should store explicit interval limits
separately from source means and uncertainties, preserve shared coupling
rows, check energy units and the formulation used to produce the result,
and intersect limits with the existing interval. It should verify the
resulting standard/actual Gibbs bounds and dependent thermodynamic
deactivation constraints when the problem is rebuilt. That extension is
outside this release correction.

The guard changes neither the flux snap threshold nor energy/flux solver
tolerances. It does not validate the physical uncertainty model or establish
feasibility of a supplied variability interval.

## Verification

The regression builds real abstract thermodynamic problems without an
optimizer. It checks rejection before any source/database/dirty-flag
mutation, unchanged rebuilt variables and rows, kJ/mol and kcal/mol numeric
paths, default/model/builder confidence settings, a shared coupling with
component relaxation, mixed independent/shared rows, submodel behavior,
and the empty-input contract. Existing flux and builder tests also run:

```bash
python -m pytest -o addopts= -q \
  tests/unit/analysis/test_dg_std_vva_writeback.py \
  tests/unit/analysis/test_flux_vva_writeback.py \
  tests/unit/analysis/test_tighten_flux_bounds_buffer.py \
  tests/unit/analysis/test_tighten_flux_bounds_exchange_spans.py \
  tests/unit/optim/test_cc_coupling.py \
  tests/unit/optim/test_problem_builder.py
```

Result: **67 passed**. No numerical campaign, frozen producer, solver adapter
or packaging metadata was changed.

- [Application API and guard](../../src/stoika/analysis/variability_analysis/application.py)
- [Focused regression](../../tests/unit/analysis/test_dg_std_vva_writeback.py)
- [Builder confidence, units and shared coupling](../../src/stoika/optim/problem_builder.py)
- [Thermodynamic model settings](../../src/stoika/core/thermo_model.py)
- [October 4 flux writeback correction](FVA_BOUND_APPLICATION.md)
