# tests/unit/core/test_reaction_bound_coercions.py
"""Negative tests for the bound-coercion recorder in :mod:`core.reaction`.

Defect 4, fixed 2026-08-06. ``StoikaReaction``'s bound setters repair an
inverted box by dragging the opposite bound with them. The repair itself is
necessary -- ``lb > ub`` is not a solvable box -- but it changes a bound the
caller never mentioned, and when the two bounds meet at a non-zero value the
reaction stops being constrained and starts being *pinned* to a forced flux.

``clamp_loaded_bounds`` walks every reaction at load time, so a reaction whose
declared box lies entirely outside the clamp window goes in as ``[-1000, -500]``
and comes out as ``[-100, -100]``: an obligatory flux of exactly -100, which
propagates into every downstream FBA, FVA and MILP. It was reported nowhere but
a WARNING line, and the clamp's own counters never mentioned it.

The fix names the event (``BoundCoercion``, with ``pinned`` and
``forced_nonzero``) and makes it collectable via ``collect_bound_coercions()``.
The recorder stays off unless a caller opts in, so long runs do not accumulate
records nobody reads.

See ``tests/unit/utils/test_model_bounds.py`` for the clamp's own contract; the
tests here are about what the clamp does *to a reaction it cannot honour*.
"""

from __future__ import annotations

import logging
from types import SimpleNamespace

import pytest

from stoika.core import reaction as reaction_module
from stoika.core.reaction import StoikaReaction, collect_bound_coercions
from stoika.utils.model_bounds import clamp_loaded_bounds
from tests.helpers.thermoguard import load_core_model, log_text

LOWER_CLAMP = -100.0
UPPER_CLAMP = 100.0
# A box that lies entirely below the clamp window: PGK in e_coli_core, forced
# backwards hard enough that no part of its declared range survives the clamp.
OUTSIDE_WINDOW_BOUNDS = (-1000.0, -500.0)
PINNED_REACTION_ID = "PGK"


@pytest.fixture
def core_model_with_pgk_outside_the_window():
    """``e_coli_core`` with PGK declared entirely below the clamp window."""
    model = load_core_model()
    model.reactions.get_by_id(PINNED_REACTION_ID).bounds = OUTSIDE_WINDOW_BOUNDS
    return model


@pytest.fixture
def two_reaction_model() -> SimpleNamespace:
    """The smallest thing ``clamp_loaded_bounds`` accepts: an object with
    ``.reactions``.

    One reaction outside the window (which the clamp will pin) and one merely
    wider than it (which the clamp will trim on both sides). Kept minimal so
    the clamp's counters can be asserted exactly.
    """
    return SimpleNamespace(
        reactions=[
            StoikaReaction(
                id_="OUTSIDE",
                lower_bound=OUTSIDE_WINDOW_BOUNDS[0],
                upper_bound=OUTSIDE_WINDOW_BOUNDS[1],
            ),
            StoikaReaction(id_="WIDE", lower_bound=-1000.0, upper_bound=1000.0),
        ]
    )


def test_clamp_collateral_pin_is_recorded(
    core_model_with_pgk_outside_the_window,
) -> None:
    """The pin is countable, with the before and after both on the record."""
    with collect_bound_coercions() as coercions:
        clamp_loaded_bounds(
            core_model_with_pgk_outside_the_window,
            lower_clamp=LOWER_CLAMP,
            upper_clamp=UPPER_CLAMP,
        )

    pinned = [c for c in coercions if c.forced_nonzero]
    assert len(pinned) == 1
    record = pinned[0]
    assert record.reaction_id == PINNED_REACTION_ID
    assert record.which == "lower_bound"
    assert record.requested == LOWER_CLAMP
    assert (record.previous_lb, record.previous_ub) == OUTSIDE_WINDOW_BOUNDS
    assert (record.resulting_lb, record.resulting_ub) == (LOWER_CLAMP, LOWER_CLAMP)
    assert record.pinned is True


def test_clamp_statistics_do_not_count_the_dragged_bound(
    two_reaction_model: SimpleNamespace,
) -> None:
    """The clamp's own counters still under-report the collateral move.

    ``OUTSIDE``'s upper bound moves from -500 to -100, yet
    ``upper_bounds_clamped`` counts only ``WIDE`` -- the counter increments on
    ``rxn.upper_bound > upper_clamp``, and -500 never was. This is the gap the
    coercion recorder exists to fill, so it is pinned here deliberately: if the
    clamp ever starts counting the drag itself, this test should be revisited
    together with the recorder, not silently relaxed.
    """
    with collect_bound_coercions() as coercions:
        stats = clamp_loaded_bounds(
            two_reaction_model, lower_clamp=LOWER_CLAMP, upper_clamp=UPPER_CLAMP
        )

    outside, wide = two_reaction_model.reactions
    assert outside.bounds == (LOWER_CLAMP, LOWER_CLAMP)
    assert wide.bounds == (LOWER_CLAMP, UPPER_CLAMP)

    assert stats["reactions_processed"] == 2
    assert stats["lower_bounds_clamped"] == 2
    # 1, not 2: the -500 -> -100 drag on OUTSIDE is invisible to the counter.
    assert stats["upper_bounds_clamped"] == 1
    assert not any("coerc" in key or "pin" in key for key in stats)

    # The recorder is where that move does show up.
    assert [c.reaction_id for c in coercions if c.forced_nonzero] == ["OUTSIDE"]


def test_the_pin_is_named_in_the_log(
    core_model_with_pgk_outside_the_window, caplog: pytest.LogCaptureFixture
) -> None:
    """The WARNING has to say "pinned", not just "bounds adjusted"."""
    caplog.set_level(logging.DEBUG, logger="stoika")

    clamp_loaded_bounds(
        core_model_with_pgk_outside_the_window,
        lower_clamp=LOWER_CLAMP,
        upper_clamp=UPPER_CLAMP,
    )

    warnings_text = log_text(caplog, logging.WARNING)
    assert "PINNED to a forced flux of exactly -100" in warnings_text
    assert "it can no longer carry any other value, including zero" in warnings_text
    assert f"Reaction '{PINNED_REACTION_ID}'" in warnings_text


def test_the_model_really_is_pinned(core_model_with_pgk_outside_the_window) -> None:
    """The warning is not hypothetical: the reaction is fixed afterwards."""
    clamp_loaded_bounds(
        core_model_with_pgk_outside_the_window,
        lower_clamp=LOWER_CLAMP,
        upper_clamp=UPPER_CLAMP,
    )

    pgk = core_model_with_pgk_outside_the_window.reactions.get_by_id(
        PINNED_REACTION_ID
    )
    assert pgk.bounds == (LOWER_CLAMP, LOWER_CLAMP)
    # A pin to a non-zero flux, which is the case that changes every solve:
    # the reaction can no longer be switched off.
    assert pgk.lower_bound == pgk.upper_bound != 0.0


def test_recorder_is_off_unless_a_caller_opts_in(
    two_reaction_model: SimpleNamespace,
) -> None:
    """Opting in is what turns the sink on, and leaving turns it off again.

    Asserting only that the sink is ``None`` would pass on a recorder that
    never worked, so the block is exercised first and the coercion outside it
    is checked not to reach the list the block handed back.
    """
    assert reaction_module._BOUND_COERCION_SINK is None

    with collect_bound_coercions() as coercions:
        assert reaction_module._BOUND_COERCION_SINK is coercions
        clamp_loaded_bounds(
            two_reaction_model, lower_clamp=LOWER_CLAMP, upper_clamp=UPPER_CLAMP
        )
    assert len(coercions) == 1

    assert reaction_module._BOUND_COERCION_SINK is None
    # A second coercion, this time with nobody collecting, must be recorded
    # nowhere -- neither in a live sink nor in the list from the closed block.
    two_reaction_model.reactions[0].bounds = OUTSIDE_WINDOW_BOUNDS
    clamp_loaded_bounds(
        two_reaction_model, lower_clamp=LOWER_CLAMP, upper_clamp=UPPER_CLAMP
    )
    assert reaction_module._BOUND_COERCION_SINK is None
    assert len(coercions) == 1
