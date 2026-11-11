"""The derived transform-residual uncertainty, and the ladder x eQuilibrator guard.

The claim under test: the σ floor is a *derived, species-keyed* quantity, not a
constant. It vanishes where the transform has no pKa dependence (the conditions
Δ_f G° is quoted at) and grows to ``RT ln(10) ≈ 5.7`` kJ/mol per pH unit of pKa
error exactly where a protonation step is half-complete — which is where a
transform error is real.
"""

from __future__ import annotations

import math

import pytest

from stoika.thermo.microspecies import EQ_R_KJ_PER_MOL_K, Microspecies
from stoika.thermo.transform_uncertainty import (
    DEFAULT_PKA_SIGMA,
    TRANSFORM_UNC_DERIVED,
    TRANSFORM_UNC_FLAT,
    TRANSFORM_UNC_NO_TABLE,
    microspecies_step_sensitivities,
    sensitivities_from_species,
    species_key,
)

T_K = 298.15
RT_LN10 = EQ_R_KJ_PER_MOL_K * T_K * math.log(10.0)
COND = {"ionic_strength_m": 0.0, "temperature_k": T_K, "p_mg": 10.0}


def _ms(n_h: int, ddg_over_rt: float, *, major: bool = False) -> Microspecies:
    return Microspecies(
        charge=-n_h, num_protons=n_h, num_magnesiums=0,
        ddg_over_rt=ddg_over_rt, is_major=major,
    )


def _monoprotic(pka: float) -> list[Microspecies]:
    """HA / A-, with the deprotonated form major, so ddg(HA) = -ln(10)*pKa."""
    return [_ms(1, -math.log(10.0) * pka), _ms(0, 0.0, major=True)]


def test_a_single_protonation_level_has_no_pka_dependence() -> None:
    steps, status = sensitivities_from_species(
        [_ms(0, 0.0, major=True)], p_h=7.0, pka_sigma=0.5, **COND
    )
    assert steps == {}
    assert status == TRANSFORM_UNC_FLAT


def test_no_table_is_reported_rather_than_treated_as_zero() -> None:
    steps, status = sensitivities_from_species(None, p_h=7.0, **COND)
    assert steps == {}
    assert status == TRANSFORM_UNC_NO_TABLE


def test_the_sensitivity_vanishes_where_the_major_species_dominates() -> None:
    """At a pH far above a pKa of 4, the compound is the (major) anion and a pKa
    error moves almost nothing: the reference and the ensemble are the same
    species, so ``F_j`` and the indicator agree to the protonated fraction."""
    steps, status = sensitivities_from_species(
        _monoprotic(4.0), p_h=9.0, pka_sigma=0.5, **COND
    )
    assert status == TRANSFORM_UNC_DERIVED
    # 10^(4-9) of the ensemble is still protonated, and that is all it is worth.
    assert abs(steps[1]) < 1e-3


def test_the_sensitivity_peaks_where_the_step_is_half_complete() -> None:
    """pH == pKa: half the ensemble is protonated, so half of RT ln(10) applies."""
    steps, status = sensitivities_from_species(
        _monoprotic(7.0), p_h=7.0, pka_sigma=1.0, **COND
    )
    assert status == TRANSFORM_UNC_DERIVED
    assert set(steps) == {1}
    assert abs(steps[1]) == pytest.approx(0.5 * RT_LN10, rel=1e-6)


def test_the_sensitivity_saturates_where_the_step_is_fully_the_other_way() -> None:
    """Far below the pKa the compound is fully protonated while Δ_f G° is quoted
    for the anion, so the whole ``RT ln(10)`` per pH unit of pKa error lands."""
    steps, _ = sensitivities_from_species(
        _monoprotic(7.0), p_h=2.0, pka_sigma=1.0, **COND
    )
    assert abs(steps[1]) == pytest.approx(RT_LN10, rel=1e-4)


def test_the_weight_is_linear_in_the_assumed_pka_sigma() -> None:
    a, _ = sensitivities_from_species(_monoprotic(7.0), p_h=7.0, pka_sigma=0.5, **COND)
    b, _ = sensitivities_from_species(_monoprotic(7.0), p_h=7.0, pka_sigma=1.0, **COND)
    assert abs(b[1]) == pytest.approx(2.0 * abs(a[1]))


def test_the_default_pka_sigma_is_the_documented_half_unit() -> None:
    """The one assumed number in the derived floor, kept visible."""
    assert DEFAULT_PKA_SIGMA == 0.5


def test_two_compartments_share_the_step_index_with_different_weights() -> None:
    """This is what lets a shared column cancel intra-compartment and survive transport.

    Same table, two pH values: same key set, different magnitudes.
    """
    cyt, _ = sensitivities_from_species(_monoprotic(7.0), p_h=7.6, pka_sigma=0.5, **COND)
    per, _ = sensitivities_from_species(_monoprotic(7.0), p_h=7.0, pka_sigma=0.5, **COND)
    assert set(cyt) == set(per) == {1}
    assert abs(cyt[1]) < abs(per[1])  # further past the pKa -> less sensitive


def test_a_polyprotic_table_gives_one_column_per_step() -> None:
    species = [
        _ms(2, -math.log(10.0) * (6.5 + 2.0)),
        _ms(1, -math.log(10.0) * 6.5, major=True),
        _ms(0, 0.0),
    ]
    steps, status = sensitivities_from_species(species, p_h=7.0, pka_sigma=0.5, **COND)
    assert status == TRANSFORM_UNC_DERIVED
    assert set(steps) == {1, 2}


class _Met:
    def __init__(self, met_id: str, compartment: str | None) -> None:
        self.id = met_id
        self.compartment = compartment


@pytest.mark.parametrize(
    ("met_id", "compartment", "expected"),
    [
        ("atp_c", "c", "atp"),
        ("atp_p", "p", "atp"),
        ("ala__D_e", "e", "ala__D"),
        ("weird", "c", "weird"),          # no suffix to strip
        ("atp_c", None, "atp_c"),         # no compartment declared
        ("mal__L_c", "x", "mal__L_c"),    # suffix is not this metabolite's compartment
    ],
)
def test_species_key_strips_only_its_own_compartment(met_id, compartment, expected):
    assert species_key(_Met(met_id, compartment)) == expected


def test_microspecies_step_sensitivities_keeps_the_sign() -> None:
    """Signs matter: entries are summed stoichiometrically, so a flip would turn
    a cancellation into a doubling.

    At pH 2 with pKa 7 the ensemble sits entirely on the protonated side while
    Δ_f G° is quoted for the deprotonated major species, so ``F_1 - 1 = -1`` and
    the sensitivity is negative.
    """
    below = microspecies_step_sensitivities(
        _monoprotic(7.0), p_h=2.0, pka_sigma=1.0, **COND
    )
    assert below[1] == pytest.approx(-RT_LN10, rel=1e-4)
