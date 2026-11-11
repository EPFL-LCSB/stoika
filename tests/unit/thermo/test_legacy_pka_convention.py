"""
Legacy pKa corrections obey concentration-based acid dissociation.

For HA^(z+1) <=> H+ + A^z, Ka0 = gamma_H * gamma_A / gamma_HA * Ka_c(I).
The independent oracle uses individual species activities, not the helper's
charge-square correction. Constants represent the audited 298.15 K Debye-Huckel
approximation; concentrations and ionic strengths are in the 1 M standard state.
pH means -log10([H+]/1 M). These tests do not infer reference species or validate
historical database provenance, and require neither pyTFA nor campaign files.

Reference: Vinnakota et al. (2009), eqs. 2.9/2.12:
https://pmc.ncbi.nlm.nih.gov/articles/PMC2761843/
"""

from __future__ import annotations

from itertools import pairwise
import math

import pytest

from stoika.thermo import calculations

A_LN_298K = 1.17582
B_298K = 1.6
ABS_TOL = 1e-12
REL_TOL = 1e-12


def _activity_coefficient(charge: int, ionic_strength: float) -> float:
    root_i = math.sqrt(ionic_strength)
    return math.exp(-A_LN_298K * charge**2 * root_i / (1 + B_298K * root_i))


def _concentration_pka(pka_i0: float, base_charge: int, ionic_strength: float) -> float:
    ka_i0 = 10.0**-pka_i0
    gamma_ratio = (
        _activity_coefficient(1, ionic_strength)
        * _activity_coefficient(base_charge, ionic_strength)
        / _activity_coefficient(base_charge + 1, ionic_strength)
    )
    ka_concentration = ka_i0 / gamma_ratio
    return -math.log10(ka_concentration)


def _species_binding_sum(
    source_pkas_desc: list[float], base_charge: int, ionic_strength: float, ph: float
) -> float:
    """Sum concentrations relative to the least protonated reference species."""
    h_concentration = 10.0**-ph
    concentrations = [1.0]
    for step, pka_i0 in enumerate(source_pkas_desc):
        base = base_charge + step
        acid_to_base_ratio = (
            h_concentration
            * _activity_coefficient(1, ionic_strength)
            * _activity_coefficient(base, ionic_strength)
            / (10.0**-pka_i0 * _activity_coefficient(base + 1, ionic_strength))
        )
        concentrations.append(concentrations[-1] * acid_to_base_ratio)
    return math.fsum(concentrations)


@pytest.mark.parametrize("base_charge", [-2, 0, 2])
@pytest.mark.parametrize("ionic_strength", [0.0, 0.1, 0.25])
def test_single_step_uses_dissociation_activity_ratio(
    base_charge: int, ionic_strength: float
) -> None:
    """The adjustment helper uses a products-minus-reactants charge term."""
    source_pka = 6.5
    charge_square_change = 1 + base_charge**2 - (base_charge + 1) ** 2
    expected = _concentration_pka(source_pka, base_charge, ionic_strength)

    adjusted = calculations._adjust_single_pka(
        source_pka, charge_square_change, ionic_strength
    )
    ladder = calculations._get_ionic_strength_adjusted_pkas(
        [source_pka], base_charge, ionic_strength
    )

    assert adjusted == pytest.approx(expected, rel=REL_TOL, abs=ABS_TOL)
    assert ladder == pytest.approx([expected], rel=REL_TOL, abs=ABS_TOL)


@pytest.mark.parametrize("base_charge", [-4, 0, 2])
@pytest.mark.parametrize("ionic_strength", [0.0, 0.1, 0.25])
def test_multiprotic_steps_keep_their_source_pka_and_charge(
    monkeypatch: pytest.MonkeyPatch, base_charge: int, ionic_strength: float
) -> None:
    """Observe each real adjustment before the ladder's final output sorting."""
    raw_pkas = [4.0, 8.0, 6.0]
    source_order = [8.0, 6.0, 4.0]
    expected = [
        _concentration_pka(pka, base_charge + step, ionic_strength)
        for step, pka in enumerate(source_order)
    ]
    # Wide spacing guarantees unique step identity; sorting cannot hide crossings.
    assert all(left > right for left, right in pairwise(expected))
    observed_steps: list[tuple[float, float]] = []
    production_adjustment = calculations._adjust_single_pka

    def record_adjustment(
        pka_i0: float,
        charge_term_for_pk_correction: float,
        ionic_strength_m: float,
        debye_huckel_b: float,
        debye_huckel_a_factor_ln10: float,
        debug_prefix: str,
    ) -> float:
        adjusted = production_adjustment(
            pka_i0,
            charge_term_for_pk_correction,
            ionic_strength_m,
            debye_huckel_b,
            debye_huckel_a_factor_ln10,
            debug_prefix,
        )
        observed_steps.append((pka_i0, adjusted))
        return adjusted

    monkeypatch.setattr(calculations, "_adjust_single_pka", record_adjustment)
    adjusted = calculations._get_ionic_strength_adjusted_pkas(
        raw_pkas, base_charge, ionic_strength
    )

    assert [pka for pka, _ in observed_steps] == source_order
    assert [value for _, value in observed_steps] == pytest.approx(
        expected, rel=REL_TOL, abs=ABS_TOL
    )
    assert adjusted == pytest.approx(expected, rel=REL_TOL, abs=ABS_TOL)
    assert raw_pkas == [4.0, 8.0, 6.0]  # Source input is not mutated.


@pytest.mark.parametrize("base_charge", [-4, 0, 2])
@pytest.mark.parametrize("ionic_strength", [0.0, 0.1, 0.25])
@pytest.mark.parametrize("ph", [5.0, 7.0])
def test_adjusted_binding_polynomial_matches_species_equilibrium(
    base_charge: int, ionic_strength: float, ph: float
) -> None:
    source_pkas = [8.0, 6.0, 4.0]
    expected = _species_binding_sum(source_pkas, base_charge, ionic_strength, ph)
    adjusted = calculations._get_ionic_strength_adjusted_pkas(
        source_pkas, base_charge, ionic_strength
    )

    actual = calculations._calculate_binding_p(adjusted, ph)

    assert actual == pytest.approx(expected, rel=REL_TOL, abs=ABS_TOL)


@pytest.mark.parametrize(
    ("source_pkas", "base_charge", "expected_highest"),
    [
        pytest.param(
            [5.94], -4, 4.805217471752264, id="CoA-reference-charge-minus-four"
        ),
        pytest.param(
            [6.49, 5.89],
            -5,
            5.071521839690329,
            id="phosphoinositide-reference-charge-minus-five",
        ),
    ],
)
def test_audited_compound_examples(
    source_pkas: list[float], base_charge: int, expected_highest: float
) -> None:
    """Pin audited input/charge pairs, not a pyTFA output or external file."""
    ionic_strength = 0.25
    expected = [
        _concentration_pka(pka, base_charge + step, ionic_strength)
        for step, pka in enumerate(source_pkas)
    ]
    assert expected[0] == pytest.approx(expected_highest, abs=1e-12)
    adjusted = calculations._get_ionic_strength_adjusted_pkas(
        source_pkas, base_charge, ionic_strength
    )

    assert adjusted == pytest.approx(expected, rel=REL_TOL, abs=ABS_TOL)
    assert adjusted[0] < source_pkas[0]
