# tests/unit/model_setup/test_log_concentration_window_defaults.py
"""Negative tests for the default log-concentration window.

Defect 5, fixed 2026-08-06. There are two ways to build a thermodynamic model
-- ``ThermoModel(...)`` directly, or ``ThermoSetupConfig`` -> ``setup_thermo_model``
-- and they disagreed about the default bounds on ``ln c``. ``ThermoModel`` took
``thermo/units.py``'s 1 uM to 100 mM; ``ThermoSetupConfig`` had its own literals
``[-10, +5]``, which is 45 uM to **148 M**. The ceiling is not a physiological
concentration: it is nearly three times the molarity of pure water, so on every
compartment whose curation file gives no ``c_max`` the ceiling constrained
nothing at all, and the two construction paths silently produced different
feasible sets from the same inputs.

The fix makes ``thermo/units.py`` the single authority on both paths and has
``ThermoSetupConfig.validate()`` say so out loud when a caller passes a ceiling
above pure water.

These tests are cheap and deliberately numeric: agreement between the two paths
is necessary but not sufficient -- both agreeing on 148 M would satisfy it -- so
the window is also pinned to the concentrations it is supposed to describe.
"""

from __future__ import annotations

import logging
import math

import pytest

from stoika.core.thermo_model import ThermoModel
from stoika.model_setup.thermo_setup import (
    PURE_WATER_MOLARITY,
    ThermoSetupConfig,
    setup_thermo_model,
)
from stoika.thermo.units import (
    DEFAULT_MAX_LOG_CONCENTRATION_LN_M,
    DEFAULT_MIN_LOG_CONCENTRATION_LN_M,
)
from tests.helpers.thermoguard import load_core_model, log_text

# The window ``thermo/units.py`` is supposed to describe.
INTENDED_MIN_CONCENTRATION_M = 1e-6  # 1 uM
INTENDED_MAX_CONCENTRATION_M = 1e-1  # 100 mM

# The window ``ThermoSetupConfig`` used to carry as literals.
SUPERSEDED_MIN_LN_M = -10.0
SUPERSEDED_MAX_LN_M = 5.0


@pytest.fixture(scope="module")
def directly_constructed_thermo_model() -> ThermoModel:
    """A ``ThermoModel`` built the other way, taking every default it offers."""
    return ThermoModel(id_or_model=load_core_model(), name="default_window")


def test_both_construction_paths_take_the_units_module_window(
    directly_constructed_thermo_model: ThermoModel,
) -> None:
    """One authority, consulted by both paths.

    Neither path may carry its own literal: identical numbers arrived at
    independently would drift apart again on the next edit.
    """
    config = ThermoSetupConfig()

    assert config.min_log_concentration_ln_M == DEFAULT_MIN_LOG_CONCENTRATION_LN_M
    assert config.max_log_concentration_ln_M == DEFAULT_MAX_LOG_CONCENTRATION_LN_M
    assert (
        directly_constructed_thermo_model.min_log_concentration
        == DEFAULT_MIN_LOG_CONCENTRATION_LN_M
    )
    assert (
        directly_constructed_thermo_model.max_log_concentration
        == DEFAULT_MAX_LOG_CONCENTRATION_LN_M
    )


def test_the_shared_window_is_the_physiological_one() -> None:
    """Agreement is not enough -- both paths agreeing on 148 M would satisfy it.

    So the window is pinned to the concentrations it claims to describe, and
    the ceiling is checked against pure water, which is the physical fact that
    made the old value wrong rather than merely wide.
    """
    assert math.exp(DEFAULT_MIN_LOG_CONCENTRATION_LN_M) == pytest.approx(
        INTENDED_MIN_CONCENTRATION_M
    )
    assert math.exp(DEFAULT_MAX_LOG_CONCENTRATION_LN_M) == pytest.approx(
        INTENDED_MAX_CONCENTRATION_M
    )
    assert math.exp(DEFAULT_MAX_LOG_CONCENTRATION_LN_M) < PURE_WATER_MOLARITY

    # And explicitly not the superseded pair, in either position.
    assert DEFAULT_MIN_LOG_CONCENTRATION_LN_M != SUPERSEDED_MIN_LN_M
    assert DEFAULT_MAX_LOG_CONCENTRATION_LN_M != SUPERSEDED_MAX_LN_M


def test_setup_config_defaults_reach_the_bounds_that_constrain() -> None:
    """The config's window is what every compartment ends up bounded by.

    Matching constants would mean nothing if ``setup_thermo_model`` dropped
    them on the way through, and the model attribute alone is one step short of
    the thing that binds: ``compartment_log_concentration_bounds`` is what the
    ``LC_<met>`` variables are built from. No curation file is passed here on
    purpose, because that is precisely the case where the default is the only
    thing standing between the solver and an unbounded concentration.
    """
    result = setup_thermo_model(
        load_core_model(), ThermoSetupConfig(allow_fba_as_tfba=True), "window"
    )
    thermo_model = result.thermo_model

    assert thermo_model.min_log_concentration == DEFAULT_MIN_LOG_CONCENTRATION_LN_M
    assert thermo_model.max_log_concentration == DEFAULT_MAX_LOG_CONCENTRATION_LN_M

    bounds = thermo_model.compartment_log_concentration_bounds
    assert set(bounds) == {"c", "e"}
    for compartment, (lower, upper) in bounds.items():
        assert lower == DEFAULT_MIN_LOG_CONCENTRATION_LN_M, compartment
        assert upper == DEFAULT_MAX_LOG_CONCENTRATION_LN_M, compartment


def test_the_superseded_window_warns_that_148_molar_is_not_a_concentration(
    caplog: pytest.LogCaptureFixture,
) -> None:
    """Passing the old pair explicitly is still allowed, but no longer silent.

    The message has to carry the number and the comparison, because "5.0" on
    its own reads like a small quantity; it is the exponentiation that makes it
    obviously wrong.
    """
    caplog.set_level(logging.DEBUG, logger="stoika")

    ThermoSetupConfig(
        min_log_concentration_ln_M=SUPERSEDED_MIN_LN_M,
        max_log_concentration_ln_M=SUPERSEDED_MAX_LN_M,
    ).validate()

    warnings_text = log_text(caplog, logging.WARNING)
    assert "above the molarity of pure water" in warnings_text
    assert "148 M" in warnings_text
    assert f"{PURE_WATER_MOLARITY} M" in warnings_text
    # It names the replacement, so the reader does not have to go looking.
    assert f"{DEFAULT_MAX_LOG_CONCENTRATION_LN_M:.4f}" in warnings_text


def test_the_default_window_does_not_warn(caplog: pytest.LogCaptureFixture) -> None:
    """The control arm: the warning must be about the value, not unconditional.

    Without this, a ``validate()`` that warned on every call would satisfy the
    test above.
    """
    caplog.set_level(logging.DEBUG, logger="stoika")

    ThermoSetupConfig().validate()

    assert "above the molarity of pure water" not in log_text(caplog, logging.WARNING)


def test_an_inverted_window_is_still_rejected_outright(
    caplog: pytest.LogCaptureFixture,
) -> None:
    """The warning tier did not replace the error tier.

    A ceiling above pure water is a bad choice; a ceiling below the floor is
    not a window at all, and must keep raising.
    """
    caplog.set_level(logging.DEBUG, logger="stoika")

    with pytest.raises(ValueError, match="must be"):
        ThermoSetupConfig(
            min_log_concentration_ln_M=DEFAULT_MAX_LOG_CONCENTRATION_LN_M,
            max_log_concentration_ln_M=DEFAULT_MIN_LOG_CONCENTRATION_LN_M,
        ).validate()
