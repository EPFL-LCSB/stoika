"""
Flux VVA writeback must preserve the model's existing biological bounds.

Use real reactions and their bound setters, without constructing a solver.
Only the FVA calculation is mocked in the end-to-end buffering regression.
"""

from types import SimpleNamespace
from unittest.mock import patch

import pandas as pd
import pytest

from stoika.analysis.variability_analysis.application import (
    apply_flux_vva_results,
    apply_variability_results,
    tighten_flux_bounds_via_fva,
)
from stoika.core.base_metabolic_model import ObjectList
from stoika.core.reaction import StoikaReaction, collect_bound_coercions
from stoika.solvers.config import DEFAULT_MILP_CONFIG


def _model(bounds: dict[str, tuple[float, float]]) -> SimpleNamespace:
    reactions = ObjectList()
    for rid, (lower, upper) in bounds.items():
        reactions.append(
            StoikaReaction(rid, lower_bound=lower, upper_bound=upper)
        )
    return SimpleNamespace(id="bound_writeback", reactions=reactions, metabolites=[])


def _results(lower: float, upper: float) -> pd.DataFrame:
    return pd.DataFrame({"minimum": [lower], "maximum": [upper]}, index=["R"])


@pytest.mark.parametrize(
    ("current", "incoming", "expected", "updated"),
    [
        ((-10.0, 10.0), (-12.0, 12.0), (-10.0, 10.0), 0),
        ((-10.0, 10.0), (-12.0, 5.0), (-10.0, 5.0), 1),
        ((0.05, 0.05), (0.049, 0.051), (0.05, 0.05), 0),
        ((0.0, 0.0), (0.0, 0.0), (0.0, 0.0), 0),
        ((0.0, 0.0), (-1.0, 1.0), (0.0, 0.0), 0),
        ((-10.0, 10.0), (-float("inf"), float("inf")), (-10.0, 10.0), 0),
        ((1.0, 2.0), (1.0 + 5e-10, 2.0 - 5e-10), (1.0, 2.0), 0),
    ],
)
def test_default_tightens_without_reopening_existing_bounds(
    current: tuple[float, float],
    incoming: tuple[float, float],
    expected: tuple[float, float],
    updated: int,
) -> None:
    model = _model({"R": current})
    frame = _results(*incoming)
    original_frame = frame.copy(deep=True)

    with collect_bound_coercions() as coercions:
        stats = apply_variability_results(model, frame, tolerance=1e-9)

    reaction = model.reactions.get_by_id("R")
    assert reaction.bounds == expected
    assert reaction.thermo["fva_flux_min"] == expected[0]
    assert reaction.thermo["fva_flux_max"] == expected[1]
    assert stats["variables_updated"] == updated
    assert stats["variables_skipped"] == 0
    assert coercions == []
    pd.testing.assert_frame_equal(frame, original_frame)


@pytest.mark.parametrize("incoming", [(2.0, 3.0), (1.0 + 5e-10, 2.0)])
def test_disjoint_interval_is_skipped_even_if_gap_is_below_tolerance(
    incoming: tuple[float, float], caplog: pytest.LogCaptureFixture
) -> None:
    model = _model({"R": (0.0, 1.0)})
    reaction = model.reactions.get_by_id("R")
    reaction.thermo = {"fva_flux_min": 0.0, "fva_flux_max": 1.0, "note": "preserve"}
    before = reaction.thermo.copy()
    frame = _results(*incoming)
    original_frame = frame.copy(deep=True)

    with collect_bound_coercions() as coercions:
        stats = apply_variability_results(model, frame, tolerance=1e-9)

    assert reaction.bounds == (0.0, 1.0)
    assert reaction.thermo == before
    assert stats["variables_updated"] == 0
    assert stats["variables_skipped"] == 1
    assert "Inconsistent bounds for R" in caplog.text
    assert coercions == []
    pd.testing.assert_frame_equal(frame, original_frame)


@pytest.mark.parametrize("incoming", [(2.0, 3.0), (-2.0, -1.0), (-2.0, 3.0)])
def test_explicit_replace_can_move_or_widen_interval_without_bound_coercion(
    incoming: tuple[float, float],
) -> None:
    model = _model({"R": (0.0, 1.0)})

    with collect_bound_coercions() as coercions:
        stats = apply_flux_vva_results(
            model, _results(*incoming), flux_bound_policy="replace"
        )

    reaction = model.reactions.get_by_id("R")
    assert reaction.bounds == incoming
    assert reaction.thermo["fva_flux_min"] == incoming[0]
    assert reaction.thermo["fva_flux_max"] == incoming[1]
    assert stats["variables_updated"] == 1
    assert stats["variables_skipped"] == 0
    assert coercions == []


@pytest.mark.parametrize(
    "options",
    [
        {"flux_bound_policy": "typo"},
        {"variable_type": "log_concentration", "flux_bound_policy": "replace"},
        {"variable_type": "dg_actual", "flux_bound_policy": "replace"},
        {"variable_type": "dg_std", "flux_bound_policy": "replace"},
    ],
)
def test_invalid_flux_policy_is_rejected_before_mutation(
    options: dict[str, str],
) -> None:
    model = _model({"R": (0.0, 1.0)})
    with pytest.raises(ValueError, match="flux_bound_policy"):
        apply_variability_results(model, _results(0.0, 2.0), **options)
    assert model.reactions.get_by_id("R").bounds == (0.0, 1.0)


def test_buffered_fva_uses_real_writeback_and_preserves_medium_and_growth_pin() -> None:
    bounds = {"uptake": (-10.0, 0.0), "growth": (0.05, 0.05), "closed": (0.0, 0.0)}
    model = _model(bounds)
    frame = pd.DataFrame(
        {"minimum": [-10.0, 0.05, 0.0], "maximum": [0.0, 0.05, 0.0]},
        index=list(bounds),
    )
    original_frame = frame.copy(deep=True)

    with patch(
        "stoika.analysis.variability_analysis.core.flux_variability_analysis",
        return_value=frame,
    ):
        stats = tighten_flux_bounds_via_fva(
            model,
            solver_prototype=None,
            solver_config=DEFAULT_MILP_CONFIG,
            bound_buffer=1e-6,
        )

    assert stats["fva_status"] == "ok"
    assert stats["variables_updated"] == 0
    assert stats["variables_skipped"] == 0
    for reaction in model.reactions:
        assert reaction.bounds == bounds[reaction.id]
        assert reaction.thermo["fva_flux_min"] == bounds[reaction.id][0]
        assert reaction.thermo["fva_flux_max"] == bounds[reaction.id][1]
    pd.testing.assert_frame_equal(frame, original_frame)
