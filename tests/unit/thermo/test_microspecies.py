"""Unit tests for ``stoika.thermo.microspecies``.

The reference numbers here are eQuilibrator's own, computed by
``equilibrator_cache.models.Compound.transform`` on the real cache and pasted
in. They are not regenerated at test time: the cache is a 1.4 GB download and
this module's whole point is that the transform reproduces it *without* one.
The live cross-check against a real cache belongs to the integration suite.
"""

from __future__ import annotations

import math

import pytest

from stoika.thermo.microspecies import (
    DEFAULT_P_MG,
    MICROSPECIES_ABSENT,
    MICROSPECIES_NOT_ATTEMPTED,
    MICROSPECIES_OK,
    MICROSPECIES_UNAVAILABLE,
    EQ_R_KJ_PER_MOL_K,
    Microspecies,
    debye_hueckel_kj,
    encode_microspecies,
    ensemble_composition,
    legendre_transform_over_rt,
    major_species,
    parse_microspecies,
    source_provenance,
    transform_kj,
)


# NAD⁺ as eQuilibrator holds it: 7 protonation states plus 2 magnesiated ones.
NAD_ROWS = [
    {"charge": -2, "num_protons": 25, "num_magnesiums": 0, "ddg_over_rt": 27.07840069360998, "is_major": False},
    {"charge": -1, "num_protons": 26, "num_magnesiums": 0, "ddg_over_rt": 0.0, "is_major": True},
    {"charge": 0, "num_protons": 27, "num_magnesiums": 0, "ddg_over_rt": -14.736544595161895, "is_major": False},
    {"charge": 1, "num_protons": 28, "num_magnesiums": 0, "ddg_over_rt": -26.54880612222135, "is_major": False},
    {"charge": 2, "num_protons": 29, "num_magnesiums": 0, "ddg_over_rt": -37.00254244441432, "is_major": False},
    {"charge": 3, "num_protons": 30, "num_magnesiums": 0, "ddg_over_rt": -44.48594399664497, "is_major": False},
    {"charge": 4, "num_protons": 31, "num_magnesiums": 0, "ddg_over_rt": -48.76875226961389, "is_major": False},
    {"charge": 0, "num_protons": 25, "num_magnesiums": 1, "ddg_over_rt": -161.88250162169402, "is_major": False},
    {"charge": 1, "num_protons": 26, "num_magnesiums": 1, "ddg_over_rt": -188.6629559664742, "is_major": False},
]

# Ammonium: the case that breaks ``charge_A = -len(pKa < 9)`` outright. Its
# single pKa is 8.86, inside the window, so the historic rule assigns charge −1
# to a species that is ~95 % NH4⁺ at pH 7.6.
NH4_ROWS = [
    {"charge": 0, "num_protons": 3, "num_magnesiums": 0, "ddg_over_rt": 20.400903923927245, "is_major": False},
    {"charge": 1, "num_protons": 4, "num_magnesiums": 0, "ddg_over_rt": 0.0, "is_major": True},
    {"charge": 2, "num_protons": 3, "num_magnesiums": 1, "ddg_over_rt": -163.84722170252635, "is_major": False},
]


def _nad() -> list[Microspecies]:
    parsed = parse_microspecies(NAD_ROWS)
    assert parsed is not None
    return parsed


def _nh4() -> list[Microspecies]:
    parsed = parse_microspecies(NH4_ROWS)
    assert parsed is not None
    return parsed


# --- the transform itself -----------------------------------------------------


@pytest.mark.parametrize(
    ("p_mg", "expected"),
    [
        # equilibrator_cache Compound.transform(pH=7.6, I=0.25 M, T=298.15 K, pMg=…)
        (10.0, 1147.4586927140383),
        (3.0, 1147.3731848719244),
    ],
)
def test_nad_matches_equilibrator(p_mg: float, expected: float) -> None:
    got = transform_kj(
        _nad(), p_h=7.6, ionic_strength_m=0.25, temperature_k=298.15, p_mg=p_mg
    )
    assert got == pytest.approx(expected, abs=1e-9)


def test_nh4_matches_equilibrator() -> None:
    got = transform_kj(
        _nh4(), p_h=7.6, ionic_strength_m=0.25, temperature_k=298.15, p_mg=10.0
    )
    assert got == pytest.approx(175.72688168986608, abs=1e-9)


def test_lowering_p_mg_lowers_the_transform_by_the_mg_species_weight() -> None:
    """pMg is a real knob, and its size tracks how much Mg-bound species there is.

    More free Mg²⁺ (lower pMg) means more of the ensemble sits in magnesiated
    states, which can only lower the transformed energy. The magnitude scales
    with how close those rows sit to the major species: NAD's two are ~162 RT
    below, so pMg 10 → 3 moves it 0.09 kJ/mol, and ammonium's single one is
    further still. Polyphosphates, where the gap is much smaller, move by
    kJ/mol — that is measured on iML1515 in the report, not pinned here.
    """
    for rows, expected_drop in ((_nad(), 0.0855), (_nh4(), 0.0002)):
        at_10 = transform_kj(
            rows, p_h=7.6, ionic_strength_m=0.25, temperature_k=298.15, p_mg=10.0
        )
        at_3 = transform_kj(
            rows, p_h=7.6, ionic_strength_m=0.25, temperature_k=298.15, p_mg=3.0
        )
        assert at_3 < at_10
        assert at_10 - at_3 == pytest.approx(expected_drop, abs=5e-5)


def test_p_mg_is_inert_without_magnesium_species() -> None:
    """A table with no Mg rows must be untouched by pMg, exactly."""
    rows = [
        Microspecies(charge=0, num_protons=2, num_magnesiums=0, ddg_over_rt=0.0, is_major=True),
        Microspecies(charge=-1, num_protons=1, num_magnesiums=0, ddg_over_rt=9.0, is_major=False),
    ]
    at_10 = transform_kj(
        rows, p_h=7.0, ionic_strength_m=0.25, temperature_k=298.15, p_mg=10.0
    )
    at_3 = transform_kj(
        rows, p_h=7.0, ionic_strength_m=0.25, temperature_k=298.15, p_mg=3.0
    )
    assert at_10 == at_3


def test_default_p_mg_is_equilibrators_own() -> None:
    """10, i.e. magnesium binding not modelled. Changing this moves every ΔG."""
    assert DEFAULT_P_MG == 10.0
    explicit = transform_kj(
        _nad(), p_h=7.6, ionic_strength_m=0.25, temperature_k=298.15, p_mg=10.0
    )
    implied = transform_kj(
        _nad(), p_h=7.6, ionic_strength_m=0.25, temperature_k=298.15
    )
    assert implied == pytest.approx(explicit, abs=1e-12)


def test_single_species_reduces_to_its_own_legendre_transform() -> None:
    """With one microspecies the log-sum-exp collapses to ``RT · τ``."""
    only = [Microspecies(charge=-1, num_protons=4, num_magnesiums=0, ddg_over_rt=0.0, is_major=True)]
    rt = EQ_R_KJ_PER_MOL_K * 298.15
    expected = rt * legendre_transform_over_rt(
        p_h=7.0,
        p_mg=10.0,
        ionic_strength_m=0.25,
        temperature_k=298.15,
        charge=-1,
        num_protons=4,
        num_magnesiums=0,
    )
    got = transform_kj(only, p_h=7.0, ionic_strength_m=0.25, temperature_k=298.15)
    assert got == pytest.approx(expected, abs=1e-12)


def test_transform_is_monotone_in_ph() -> None:
    """More protons bound at lower pH means a lower transformed energy."""
    rows = _nad()
    values = [
        transform_kj(rows, p_h=ph, ionic_strength_m=0.25, temperature_k=298.15)
        for ph in (5.0, 6.0, 7.0, 8.0)
    ]
    assert values == sorted(values)


def test_debye_huckel_term_is_inside_the_sum() -> None:
    """Each species gets its own ``z² − n_H − 4·n_Mg``, not the major one's.

    Constructed so the two species have equal weight at this pH: if the DH
    correction were applied once with the major species' numbers it would
    factor out of the sum and the two orderings below would agree.
    """
    rows = [
        Microspecies(charge=0, num_protons=2, num_magnesiums=0, ddg_over_rt=0.0, is_major=True),
        Microspecies(charge=-3, num_protons=1, num_magnesiums=0, ddg_over_rt=5.0, is_major=False),
    ]
    at_zero_i = transform_kj(rows, p_h=7.0, ionic_strength_m=0.0, temperature_k=298.15)
    at_high_i = transform_kj(rows, p_h=7.0, ionic_strength_m=0.25, temperature_k=298.15)
    rt = EQ_R_KJ_PER_MOL_K * 298.15
    # A single shared correction would move the result by exactly this much.
    shared_shift = -debye_hueckel_kj(0.25, 298.15) * (0**2 - 2)
    assert not math.isclose(at_high_i - at_zero_i, shared_shift, abs_tol=1e-6)
    # The unit of the difference is still kJ/mol-scale, i.e. the test is not
    # passing because one of the two blew up.
    assert abs(at_high_i - at_zero_i) < 10 * rt


def test_zero_ionic_strength_drops_the_debye_huckel_term() -> None:
    assert debye_hueckel_kj(0.0, 298.15) == 0.0
    assert legendre_transform_over_rt(
        p_h=7.0,
        p_mg=10.0,
        ionic_strength_m=0.0,
        temperature_k=298.15,
        charge=-3,
        num_protons=1,
        num_magnesiums=0,
    ) == pytest.approx(
        legendre_transform_over_rt(
            p_h=7.0,
            p_mg=10.0,
            ionic_strength_m=0.0,
            temperature_k=298.15,
            charge=0,
            num_protons=1,
            num_magnesiums=0,
        )
    )


def test_temperature_rescales_the_stored_energies() -> None:
    """``ddg_over_rt`` is in units of RT at 298.15 K and must be rescaled.

    Without the ``T0/T`` factor the relative species weights would drift with
    temperature for no physical reason, which is the bug the historic path's
    "DGSP_IONIC_FACTOR_KJ is 298.15 K only" warning describes.
    """
    rows = _nad()
    warm = transform_kj(rows, p_h=7.0, ionic_strength_m=0.25, temperature_k=310.15)
    cold = transform_kj(rows, p_h=7.0, ionic_strength_m=0.25, temperature_k=298.15)
    assert warm != pytest.approx(cold)


def test_empty_table_is_refused() -> None:
    with pytest.raises(ValueError, match="at least one microspecies"):
        transform_kj([], p_h=7.0, ionic_strength_m=0.25, temperature_k=298.15)


def test_wide_energy_spread_does_not_overflow() -> None:
    """The log-sum-exp exists for this: ``exp(+800)`` is not representable."""
    rows = [
        Microspecies(charge=0, num_protons=1, num_magnesiums=0, ddg_over_rt=0.0, is_major=True),
        Microspecies(charge=-1, num_protons=0, num_magnesiums=0, ddg_over_rt=-800.0, is_major=False),
        Microspecies(charge=1, num_protons=2, num_magnesiums=0, ddg_over_rt=800.0, is_major=False),
    ]
    got = transform_kj(rows, p_h=7.0, ionic_strength_m=0.25, temperature_k=298.15)
    assert math.isfinite(got)


# --- ensemble composition -----------------------------------------------------


def test_ammonium_ensemble_is_mostly_the_cation() -> None:
    """The number ``charge_transformed`` was never reporting.

    At pH 7.6 ammonium is ~95 % NH4⁺, so the physical mean charge is ~+0.95 —
    while ``charge_A = -len(pKa < 9)`` gives −1 because 8.86 < 9.
    """
    mean_charge, mean_protons = ensemble_composition(
        _nh4(), p_h=7.6, ionic_strength_m=0.25, temperature_k=298.15
    )
    assert mean_charge == pytest.approx(0.95, abs=0.02)
    assert mean_protons == pytest.approx(3.95, abs=0.02)


def test_ensemble_collapses_onto_a_single_species() -> None:
    only = [Microspecies(charge=2, num_protons=7, num_magnesiums=0, ddg_over_rt=0.0, is_major=True)]
    assert ensemble_composition(
        only, p_h=7.0, ionic_strength_m=0.25, temperature_k=298.15
    ) == (2.0, 7.0)


def test_major_species_lookup() -> None:
    assert major_species(_nad()).charge == -1
    assert major_species(_nad()).num_protons == 26
    assert major_species(
        [Microspecies(charge=0, num_protons=1, num_magnesiums=0, ddg_over_rt=0.0, is_major=False)]
    ) is None


# --- parsing and encoding -----------------------------------------------------


def test_parse_round_trips_the_stored_shape() -> None:
    parsed = parse_microspecies(NAD_ROWS)
    assert parsed is not None
    assert [s.as_dict() for s in parsed] == NAD_ROWS


@pytest.mark.parametrize(
    "raw",
    [
        None,
        [],
        {},
        "not a list",
        [{"charge": 0}],
        [{"charge": 0, "num_protons": 1, "num_magnesiums": 0, "ddg_over_rt": None}],
        [[0, 1, 0, 0.0, True]],
    ],
)
def test_unusable_tables_parse_to_none(raw: object) -> None:
    """``None`` means "fall back to the ladder", not "abort the curation"."""
    assert parse_microspecies(raw) is None


def test_encode_reports_not_attempted_for_a_missing_compound() -> None:
    rows, status = encode_microspecies(None)
    assert rows is None
    assert status == MICROSPECIES_NOT_ATTEMPTED


def test_encode_distinguishes_absent_from_unavailable() -> None:
    class _NoTable:
        id = "x"
        microspecies: list[object] = []

        def can_be_transformed(self) -> bool:
            return False

    class _Broken:
        id = "y"

        def can_be_transformed(self) -> bool:
            msg = "database is gone"
            raise RuntimeError(msg)

    assert encode_microspecies(_NoTable())[1] == MICROSPECIES_ABSENT
    assert encode_microspecies(_Broken())[1] == MICROSPECIES_UNAVAILABLE


def test_encode_reads_a_real_shaped_compound() -> None:
    class _Row:
        def __init__(self, z: int, n_h: int, n_mg: int, ddg: float, major: bool) -> None:
            self.charge = z
            self.number_protons = n_h
            self.number_magnesiums = n_mg
            self.ddg_over_rt = ddg
            self.is_major = major

    class _Compound:
        id = "z"
        microspecies = [_Row(-1, 4, 0, 0.0, True), _Row(0, 5, 0, -3.0, False)]

        def can_be_transformed(self) -> bool:
            return True

    rows, status = encode_microspecies(_Compound())
    assert status == MICROSPECIES_OK
    assert rows == [
        {"charge": -1, "num_protons": 4, "num_magnesiums": 0, "ddg_over_rt": 0.0, "is_major": True},
        {"charge": 0, "num_protons": 5, "num_magnesiums": 0, "ddg_over_rt": -3.0, "is_major": False},
    ]


def test_provenance_records_what_the_rows_mean() -> None:
    block = source_provenance({MICROSPECIES_OK: 3, MICROSPECIES_ABSENT: 1}, p_mg_build=3.0)
    assert block["schema_version"] == 1
    assert block["status_counts"] == {"ok": 3, "absent": 1}
    assert block["reference_temperature_k"] == 298.15
    assert block["gas_constant_kj_per_mol_k"] == EQ_R_KJ_PER_MOL_K
    assert block["default_p_mg"] == DEFAULT_P_MG
    assert block["p_mg_at_build"] == 3.0
