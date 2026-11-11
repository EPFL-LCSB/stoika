"""
Unit tests for the optional ``exchange_spans_output_path`` plumbed through
``tighten_flux_bounds_via_fva``.

Mirrors the stub-model + mocked-FVA pattern of
``test_tighten_flux_bounds_buffer.py``: we patch
``flux_variability_analysis`` to return a synthetic dataframe and patch
``apply_variability_results`` to do nothing, then verify the JSON written to
disk has the expected schema for the exchange-only subset.
"""
from __future__ import annotations

import json
from unittest.mock import patch

import pandas as pd
import pytest

from stoika.analysis.variability_analysis.application import (
    tighten_flux_bounds_via_fva,
)
from stoika.solvers.config import DEFAULT_MILP_CONFIG


class _StubReaction:
    def __init__(self, rid: str, n_metabolites: int, lb: float = -100.0, ub: float = 100.0):
        self.id = rid
        # tighten_flux_bounds_via_fva → apply_variability_results path mutates these.
        self.lower_bound = lb
        self.upper_bound = ub
        # `is_exchange` is `len(self._metabolites) == 1` on the real
        # StoikaReaction. We expose the attribute the property reads.
        self._metabolites = {f"m{i}": -1.0 for i in range(n_metabolites)}

    @property
    def is_exchange(self) -> bool:
        return len(self._metabolites) == 1


class _StubReactionDict:
    def __init__(self, rxns):
        self._d = {r.id: r for r in rxns}

    def get_by_id(self, rid):
        return self._d[rid]

    def __iter__(self):
        return iter(self._d.values())

    def __contains__(self, rid):
        return rid in self._d

    def __len__(self):
        return len(self._d)


class _StubModel:
    def __init__(self, reactions):
        self.id = "stub"
        self.reactions = _StubReactionDict(reactions)


@pytest.fixture
def model_with_exchanges_and_internals():
    """Four exchanges (single-metabolite) and two internal reactions."""
    return _StubModel(
        [
            _StubReaction("EX_glc__D_e", n_metabolites=1),
            _StubReaction("EX_o2_e", n_metabolites=1),
            _StubReaction("EX_co2_e", n_metabolites=1),
            _StubReaction("EX_h2o_e", n_metabolites=1),
            _StubReaction("PGI", n_metabolites=2),
            _StubReaction("PFK", n_metabolites=4),
        ]
    )


@pytest.fixture
def fva_df_for_six_reactions():
    return pd.DataFrame(
        {
            "minimum": [-10.0, -20.0, 0.0, 0.0, -1000.0, -50.0],
            "maximum": [0.0, 0.0, 30.0, 100.0, 1000.0, 50.0],
        },
        index=[
            "EX_glc__D_e",
            "EX_o2_e",
            "EX_co2_e",
            "EX_h2o_e",
            "PGI",
            "PFK",
        ],
    )


def _run_tighten(model, fva_df, **kwargs):
    """Patch FVA + apply_variability_results, run tighten, return stats."""

    def fake_apply(model, vva_results, variable_type, **rest):
        return {
            "variables_processed": len(vva_results),
            "variables_updated": len(vva_results),
            "variables_skipped": 0,
            "variables_missing": 0,
        }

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
        return tighten_flux_bounds_via_fva(
            model=model,
            solver_prototype=None,
            solver_config=DEFAULT_MILP_CONFIG,
            **kwargs,
        )


class TestExchangeSpansPersistence:
    def test_off_by_default_writes_nothing(
        self, tmp_path, model_with_exchanges_and_internals, fva_df_for_six_reactions
    ):
        """No path → no file. Existing-config bit-stability."""
        target = tmp_path / "tfva_exchange_spans.json"
        stats = _run_tighten(
            model_with_exchanges_and_internals,
            fva_df_for_six_reactions,
        )
        assert "exchange_spans_path" not in stats
        assert not target.exists()

    def test_on_writes_exchange_only_subset(
        self, tmp_path, model_with_exchanges_and_internals, fva_df_for_six_reactions
    ):
        """Path provided → only single-metabolite reactions land in the JSON."""
        target = tmp_path / "tfva_exchange_spans.json"
        stats = _run_tighten(
            model_with_exchanges_and_internals,
            fva_df_for_six_reactions,
            exchange_spans_output_path=target,
        )

        assert target.exists()
        assert stats["exchange_spans_path"] == str(target)
        assert stats["exchange_spans_count"] == 4

        with target.open() as f:
            payload = json.load(f)

        # Only the four exchanges, not the internals.
        assert set(payload.keys()) == {
            "EX_glc__D_e",
            "EX_o2_e",
            "EX_co2_e",
            "EX_h2o_e",
        }

        # Schema check on the four required exchanges.
        for rid in ("EX_glc__D_e", "EX_o2_e", "EX_co2_e", "EX_h2o_e"):
            entry = payload[rid]
            assert set(entry.keys()) == {"min_flux", "max_flux", "is_thermo_aware"}
            assert isinstance(entry["min_flux"], float)
            assert isinstance(entry["max_flux"], float)
            assert entry["is_thermo_aware"] is True

        # Values match the raw (un-snapped, un-buffered) FVA dataframe.
        assert payload["EX_glc__D_e"]["min_flux"] == -10.0
        assert payload["EX_glc__D_e"]["max_flux"] == 0.0
        assert payload["EX_o2_e"]["min_flux"] == -20.0
        assert payload["EX_o2_e"]["max_flux"] == 0.0
        assert payload["EX_co2_e"]["min_flux"] == 0.0
        assert payload["EX_co2_e"]["max_flux"] == 30.0
        assert payload["EX_h2o_e"]["min_flux"] == 0.0
        assert payload["EX_h2o_e"]["max_flux"] == 100.0

    def test_creates_parent_directory(
        self, tmp_path, model_with_exchanges_and_internals, fva_df_for_six_reactions
    ):
        """Parent directory is created if missing — workflow callers can
        pass a nested path without an explicit mkdir."""
        target = tmp_path / "nested" / "subdir" / "tfva_exchange_spans.json"
        stats = _run_tighten(
            model_with_exchanges_and_internals,
            fva_df_for_six_reactions,
            exchange_spans_output_path=target,
        )
        assert target.exists()
        assert stats["exchange_spans_count"] == 4

    def test_accepts_string_path(
        self, tmp_path, model_with_exchanges_and_internals, fva_df_for_six_reactions
    ):
        """A bare string path (not Path) is accepted and coerced."""
        target = tmp_path / "tfva_exchange_spans.json"
        stats = _run_tighten(
            model_with_exchanges_and_internals,
            fva_df_for_six_reactions,
            exchange_spans_output_path=str(target),
        )
        assert target.exists()
        assert stats["exchange_spans_path"] == str(target)
