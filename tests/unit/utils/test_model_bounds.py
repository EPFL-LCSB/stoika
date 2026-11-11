"""Unit tests for :func:`stoika.utils.model_bounds.clamp_loaded_bounds`.

Worker 17 (2026-05-18) promoted ``_auto_clamp_loaded_bounds`` from
a separate workflow to a public utility so the MOSAIC
workflow can reuse the same primitive (Big-M tightening from the
BiGG-JSON ``±1000`` default to the lab convention ``±100``). The tests
below pin the contract:

1. Default kwargs apply the ``±100`` window.
2. Reactions with bounds already inside the window are left untouched
   (the clamp is a ceiling/floor, not a widener).
3. ``-inf`` / ``+inf`` bounds become ``lower_clamp`` / ``upper_clamp``.
4. The returned stats dict reports per-direction clamp counts.
5. The promoted public name is exported on the ``utils`` package
   namespace (``stoika.utils.clamp_loaded_bounds``).
"""

from __future__ import annotations

import math
from unittest.mock import MagicMock

import pytest

from stoika.utils.model_bounds import clamp_loaded_bounds


def _fake_reaction(*, lb: float, ub: float) -> MagicMock:
    """Minimal stand-in for a reaction object — just has settable
    ``lower_bound`` and ``upper_bound`` attributes.
    """
    rxn = MagicMock()
    rxn.lower_bound = lb
    rxn.upper_bound = ub
    return rxn


def _fake_model(reactions: list[MagicMock]) -> MagicMock:
    model = MagicMock()
    model.reactions = reactions
    return model


def test_default_window_is_minus100_to_100() -> None:
    """The Worker 17 default clamp window is ``(-100, +100)`` —
    matches the ``BIGM = 100`` lab convention in ``utils/numerics.py``.
    """
    r_wide = _fake_reaction(lb=-1000.0, ub=1000.0)
    r_inf = _fake_reaction(lb=-math.inf, ub=math.inf)
    model = _fake_model([r_wide, r_inf])

    stats = clamp_loaded_bounds(model)

    assert r_wide.lower_bound == -100.0
    assert r_wide.upper_bound == 100.0
    assert r_inf.lower_bound == -100.0
    assert r_inf.upper_bound == 100.0
    assert stats["lower_clamp"] == -100.0
    assert stats["upper_clamp"] == 100.0


def test_narrower_bounds_preserved() -> None:
    """A reaction with bounds *inside* the clamp window is left untouched.

    The clamp is a ceiling/floor, not a widener — an irreversible step
    with ``bounds = (0, 5)`` must NOT be widened to ``(-100, 100)``.
    """
    r = _fake_reaction(lb=0.0, ub=5.0)
    model = _fake_model([r])

    stats = clamp_loaded_bounds(model, lower_clamp=-100.0, upper_clamp=100.0)

    assert r.lower_bound == 0.0
    assert r.upper_bound == 5.0
    assert stats["lower_bounds_clamped"] == 0
    assert stats["upper_bounds_clamped"] == 0


def test_inf_bounds_become_clamp_window() -> None:
    """``-inf`` / ``+inf`` declared bounds map to ``lower_clamp`` /
    ``upper_clamp`` respectively — the GEM convention's "effectively
    infinite" is captured by the clamp window.
    """
    r = _fake_reaction(lb=-math.inf, ub=math.inf)
    model = _fake_model([r])

    stats = clamp_loaded_bounds(model, lower_clamp=-50.0, upper_clamp=80.0)

    assert r.lower_bound == -50.0
    assert r.upper_bound == 80.0
    assert stats["lower_bounds_clamped"] == 1
    assert stats["upper_bounds_clamped"] == 1


def test_returns_stats_dict_with_correct_counts() -> None:
    """The returned dict carries per-direction clamp counts and the
    clamp window used — same surface as the original Worker 16-era
    ``_auto_clamp_loaded_bounds``.
    """
    r_wide_lb = _fake_reaction(lb=-500.0, ub=10.0)    # only lb gets clamped
    r_wide_ub = _fake_reaction(lb=-1.0, ub=500.0)     # only ub gets clamped
    r_both = _fake_reaction(lb=-500.0, ub=500.0)      # both get clamped
    r_neither = _fake_reaction(lb=-50.0, ub=50.0)     # neither
    model = _fake_model([r_wide_lb, r_wide_ub, r_both, r_neither])

    stats = clamp_loaded_bounds(model)

    assert stats == {
        "reactions_processed": 4,
        "lower_bounds_clamped": 2,
        "upper_bounds_clamped": 2,
        "lower_clamp": -100.0,
        "upper_clamp": 100.0,
    }


def test_public_export_on_utils_namespace() -> None:
    """``clamp_loaded_bounds`` is exposed on the top-level ``utils``
    package so callers can write ``from stoika.utils import
    clamp_loaded_bounds`` without reaching into ``utils.model_bounds``.
    """
    from stoika.utils import clamp_loaded_bounds as cl

    assert cl is clamp_loaded_bounds, (
        "stoika.utils.clamp_loaded_bounds must re-export the "
        "function from utils.model_bounds; if this assertion fails the "
        "promoted name was dropped from utils/__init__.py."
    )
