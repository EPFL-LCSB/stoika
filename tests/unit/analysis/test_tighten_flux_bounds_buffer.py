"""
Unit tests for the sign-preserving, tolerance-aligned bound_buffer in
``tighten_flux_bounds_via_fva``.

These tests stub out both ``flux_variability_analysis`` and
``apply_variability_results`` so the focus is on the *transformation step*
that buffers the FVA envelope before applying it: the bug used to be a
symmetric ``buffer = 1e-6`` shift that flipped a structural-zero bound
across zero, turning forward-only reactions into nominally-both-signs
reactions and inflating every downstream TFBA build with spurious
coupling rows.
"""
from __future__ import annotations

from unittest.mock import patch

import pandas as pd
import pytest

from stoika.analysis.variability_analysis.application import (
    _resolve_bound_buffer,
    tighten_flux_bounds_via_fva,
)
from stoika.solvers.config import DEFAULT_MILP_CONFIG, SolverConfig


# --------------------------------------------------------------------------
# Helper resolution
# --------------------------------------------------------------------------


class TestResolveBoundBuffer:
    def test_explicit_value_passes_through(self):
        """An explicit (non-None) buffer is honoured verbatim."""
        assert _resolve_bound_buffer(1e-6, DEFAULT_MILP_CONFIG) == 1e-6
        assert _resolve_bound_buffer(0.0, DEFAULT_MILP_CONFIG) == 0.0
        assert _resolve_bound_buffer(1e-12, DEFAULT_MILP_CONFIG) == 1e-12

    def test_auto_derive_with_strict_config(self):
        """DEFAULT_MILP_CONFIG (lp_feas=1e-9) → resolved buffer == 1e-8 (the ceiling)."""
        assert _resolve_bound_buffer(None, DEFAULT_MILP_CONFIG) == 1e-8

    def test_auto_derive_floor_when_lp_feas_tiny(self):
        """A tiny lp_feasibility_tolerance still floors at 1e-9."""
        cfg = SolverConfig(lp_feasibility_tolerance=1e-15)
        assert _resolve_bound_buffer(None, cfg) == 1e-9  # floor

    def test_auto_derive_ceiling_when_lp_feas_loose(self):
        """A loose lp_feasibility_tolerance is capped at 1e-8."""
        cfg = SolverConfig(lp_feasibility_tolerance=1e-3)
        assert _resolve_bound_buffer(None, cfg) == 1e-8  # ceiling

    def test_auto_derive_with_none_lp_feas(self):
        """Falls back to floor (1e-9 → ×10 → 1e-8) when lp_feas is None."""
        cfg = SolverConfig(lp_feasibility_tolerance=None)
        # feas_f = 1e-9 fallback → 10*1e-9 = 1e-8 → clipped at 1e-8 ceiling
        assert _resolve_bound_buffer(None, cfg) == 1e-8


# --------------------------------------------------------------------------
# Sign-preserving buffer transformation
# --------------------------------------------------------------------------


class _StubReaction:
    """Minimal reaction stub with mutable lb/ub to exercise the buffer path."""
    def __init__(self, rid: str, lb: float = -100.0, ub: float = 100.0):
        self.id = rid
        self.lower_bound = lb
        self.upper_bound = ub


class _StubReactionDict:
    def __init__(self, rxns):
        self._d = {r.id: r for r in rxns}

    def get_by_id(self, rid: str):
        return self._d[rid]

    def __iter__(self):
        return iter(self._d.values())

    def __len__(self):
        return len(self._d)


class _StubModel:
    """Minimal ThermoModel-like stub. tighten_flux_bounds_via_fva only
    touches model.reactions — apply_variability_results is mocked away."""
    def __init__(self, reaction_ids):
        self.id = "stub"
        self.reactions = _StubReactionDict(
            [_StubReaction(rid) for rid in reaction_ids]
        )


@pytest.fixture
def synthetic_fva_df():
    """Five rows that exercise every branch of the sign-preserving buffer."""
    return pd.DataFrame(
        {
            "minimum": [0.0, -10.0, -5.0, 1e-15, -10.0],
            "maximum": [10.0, 0.0, 5.0, 10.0, 1e-15],
        },
        index=[
            "fwd_only",            # min == 0  → lb stays 0
            "rev_only",            # max == 0  → ub stays 0
            "both_signs",          # buffered both sides
            "fwd_only_with_noise", # min ≈ 0   → snapped, then lb stays 0
            "rev_only_with_noise", # max ≈ 0   → snapped, then ub stays 0
        ],
    )


def _run_tighten(model, fva_df, **kwargs):
    """Helper that patches FVA + apply_variability_results and returns the
    DataFrame that was actually handed to apply_variability_results."""
    captured = {}

    def fake_apply(model, vva_results, variable_type, **rest):  # noqa: ARG001
        captured["df"] = vva_results.copy()
        return {
            "variables_processed": len(vva_results),
            "variables_updated": len(vva_results),
            "variables_skipped": 0,
            "variables_missing": 0,
        }

    # `flux_variability_analysis` is imported lazily inside the function
    # from `stoika.analysis.variability_analysis.core`, so the patch
    # has to target that module — patching `application.flux_variability_analysis`
    # would not intercept the call.
    with (
        patch(
            "stoika.analysis.variability_analysis.core."
            "flux_variability_analysis",
            return_value=fva_df,
        ),
        patch(
            "stoika.analysis.variability_analysis.application."
            "apply_variability_results",
            side_effect=fake_apply,
        ),
    ):
        stats = tighten_flux_bounds_via_fva(
            model=model,
            solver_prototype=None,  # fva is mocked → never used
            solver_config=DEFAULT_MILP_CONFIG,
            **kwargs,
        )
    return captured["df"], stats


class TestSignPreservingBuffer:
    def test_forward_only_lb_stays_zero(self, synthetic_fva_df):
        """A reaction with FVA min == 0 must keep new_lb == 0 — not -1e-8."""
        model = _StubModel(synthetic_fva_df.index.tolist())
        df, _ = _run_tighten(model, synthetic_fva_df)
        assert df.loc["fwd_only", "minimum"] == 0.0
        assert df.loc["fwd_only", "maximum"] > 10.0  # buffered up

    def test_reverse_only_ub_stays_zero(self, synthetic_fva_df):
        """A reaction with FVA max == 0 must keep new_ub == 0 — not +1e-8."""
        model = _StubModel(synthetic_fva_df.index.tolist())
        df, _ = _run_tighten(model, synthetic_fva_df)
        assert df.loc["rev_only", "maximum"] == 0.0
        assert df.loc["rev_only", "minimum"] < -10.0  # buffered down

    def test_both_signs_buffered_freely(self, synthetic_fva_df):
        """Mixed-sign envelopes get buffered on both sides as before."""
        model = _StubModel(synthetic_fva_df.index.tolist())
        df, _ = _run_tighten(model, synthetic_fva_df)
        assert df.loc["both_signs", "minimum"] < -5.0
        assert df.loc["both_signs", "maximum"] > 5.0

    def test_lp_noise_snapped_then_clamped(self, synthetic_fva_df):
        """1e-15 (LP solver noise above structural zero) → snapped to 0,
        then sign-preservation keeps the bound at exactly 0."""
        model = _StubModel(synthetic_fva_df.index.tolist())
        df, stats = _run_tighten(model, synthetic_fva_df)
        assert df.loc["fwd_only_with_noise", "minimum"] == 0.0
        assert df.loc["rev_only_with_noise", "maximum"] == 0.0
        # 1 noisy min + 1 noisy max = 2 snaps reported in stats.
        assert stats["bounds_snapped_to_zero"] >= 2

    def test_resolved_buffer_in_stats(self, synthetic_fva_df):
        """Auto-derived buffer with DEFAULT_MILP_CONFIG resolves to 1e-8."""
        model = _StubModel(synthetic_fva_df.index.tolist())
        _, stats = _run_tighten(model, synthetic_fva_df)
        assert stats["resolved_bound_buffer"] == 1e-8

    def test_explicit_override_honoured(self, synthetic_fva_df):
        """Explicit bound_buffer=1e-6 must win over the auto-derive."""
        model = _StubModel(synthetic_fva_df.index.tolist())
        _, stats = _run_tighten(
            model, synthetic_fva_df, bound_buffer=1e-6
        )
        assert stats["resolved_bound_buffer"] == 1e-6

    def test_zero_zero_reaction_collapses_to_zero(self):
        """A reaction whose VVA range collapses to ``[0, 0]`` after the
        LP-noise snap must end up at exactly ``[0, 0]``.

        Design intent: ``remove_zero_flux_reactions`` deletes these
        reactions from the model in the very next workflow step, so any
        non-zero bound here would just re-introduce a directionality
        coupling row downstream that would immediately be torn down
        again. Snapping to ``[0, 0]`` is what lets the downstream
        TFBA build skip the FU/BU coupling for these reactions.

        The classification of "zero-flux" for removal is read from the
        RAW VVA output (utils.py: ``zero_flux_reactions``), not from
        the snapped/buffered DataFrame, so this aggressive collapse
        does not affect which reactions get deleted.
        """
        df = pd.DataFrame(
            {
                # Three flavours of "VVA-confirmed structural zero":
                # exact zeros, LP noise on both sides, asymmetric noise.
                "minimum": [0.0, -1e-15, 1e-15],
                "maximum": [0.0,  1e-15, 1e-15],
            },
            index=["zero_exact", "zero_mixed_noise", "zero_pos_noise"],
        )
        model = _StubModel(df.index.tolist())
        out, _ = _run_tighten(model, df)

        for rid in df.index:
            assert out.loc[rid, "minimum"] == 0.0, (
                f"{rid}: expected lb == 0.0, got {out.loc[rid, 'minimum']:g}"
            )
            assert out.loc[rid, "maximum"] == 0.0, (
                f"{rid}: expected ub == 0.0, got {out.loc[rid, 'maximum']:g}"
            )
