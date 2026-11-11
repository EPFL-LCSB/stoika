"""Which Δ_f G'° transform runs, and whether a caller can tell.

Two transforms live behind ``calculate_transformed_dgf_metabolite``. The rule
these tests pin is that the choice is made by the *data* (a microspecies table
is present or it is not) and is always *reported* (``transform_path``), so a
fallback can never be mistaken for the primary route.
"""

from __future__ import annotations

import pytest

from stoika.core.metabolite import StoikaMetabolite
from stoika.core.reaction import StoikaReaction
from stoika.thermo.calculations import calculate_transformed_dgf_metabolite
from stoika.thermo.data import MetaboliteThermoData
from stoika.thermo.microspecies import (
    DEFAULT_P_MG,
    PATH_MICROSPECIES,
    PATH_PKA_LADDER,
    PATH_PROTON_CONVENTION,
    PATH_UNDEFINED,
    parse_microspecies,
    transform_kj,
)
from stoika.thermo.transport import find_transported_mets
from stoika.utils.numerics import BIGM_DG

# NAD⁺, abridged to the four states that carry the ensemble at pH 7-8.
NAD_ROWS = [
    {"charge": -2, "num_protons": 25, "num_magnesiums": 0, "ddg_over_rt": 27.07840069360998, "is_major": False},
    {"charge": -1, "num_protons": 26, "num_magnesiums": 0, "ddg_over_rt": 0.0, "is_major": True},
    {"charge": 0, "num_protons": 27, "num_magnesiums": 0, "ddg_over_rt": -14.736544595161895, "is_major": False},
    {"charge": 0, "num_protons": 25, "num_magnesiums": 1, "ddg_over_rt": -161.88250162169402, "is_major": False},
]

NAD_DGF_KJ = -2261.3806478863044


def _nad_entry(*, with_microspecies: bool) -> MetaboliteThermoData:
    return MetaboliteThermoData(
        id="nad_c",
        dg0_f=NAD_DGF_KJ,
        dg0_f_uncertainty=6.69,
        pkas=[11.76, 6.4, 5.13, 4.54, 3.25, 1.86],
        charge_reference=-1,
        num_protons_reference=26,
        custom_data={
            "original_db_error": "Nil",
            "microspecies": NAD_ROWS if with_microspecies else None,
        },
    )


def _transform(entry: MetaboliteThermoData, **kwargs: object) -> dict:
    args: dict = {
        "ph": 7.6,
        "ionic_strength_m": 0.25,
        "temperature_k": 298.15,
        "potential_mv": 0.0,
        "input_dgf_units": "kj/mol",
    }
    args.update(kwargs)
    return calculate_transformed_dgf_metabolite(entry, **args)


# --- routing ------------------------------------------------------------------


def test_microspecies_table_takes_the_microspecies_path() -> None:
    result = _transform(_nad_entry(with_microspecies=True))

    assert result["transform_path"] == PATH_MICROSPECIES
    species = parse_microspecies(NAD_ROWS)
    assert species is not None
    expected = NAD_DGF_KJ + transform_kj(
        species,
        p_h=7.6,
        ionic_strength_m=0.25,
        temperature_k=298.15,
        p_mg=DEFAULT_P_MG,
    )
    assert result["dG_prime_o_f"] == pytest.approx(expected, abs=1e-9)


def test_no_table_falls_back_to_the_ladder_and_says_so() -> None:
    result = _transform(_nad_entry(with_microspecies=False))

    assert result["transform_path"] == PATH_PKA_LADDER
    # Same inputs, different transform, materially different answer — which is
    # the whole point of reporting which one ran.
    other = _transform(_nad_entry(with_microspecies=True))
    assert abs(result["dG_prime_o_f"] - other["dG_prime_o_f"]) > 10.0


def test_proton_keeps_its_convention() -> None:
    entry = MetaboliteThermoData(
        id="cpd00067",
        dg0_f=0.0,
        dg0_f_uncertainty=0.0,
        charge_reference=1,
        num_protons_reference=1,
        custom_data={"original_db_error": "Nil"},
    )
    result = _transform(entry)

    assert result["transform_path"] == PATH_PROTON_CONVENTION
    assert result["dG_prime_o_f"] == 0.0
    assert result["dG_prime_o_f_unc"] == 0.0


def test_flagged_input_reports_undefined_not_a_path() -> None:
    entry = MetaboliteThermoData(
        id="broken_c",
        dg0_f=BIGM_DG,
        dg0_f_uncertainty=BIGM_DG,
        charge_reference=0,
        num_protons_reference=0,
        custom_data={
            "original_db_error": "unresolved_compound",
            "microspecies": NAD_ROWS,
        },
    )
    result = _transform(entry)

    assert result["transform_path"] == PATH_UNDEFINED
    assert result["dG_prime_o_f"] == pytest.approx(BIGM_DG)


def test_malformed_table_reports_undefined_rather_than_taking_the_ladder() -> None:
    """An unreadable table is a data fault, and must read as one.

    Until 2026-08-09 this test pinned the opposite: a malformed table routed to
    the pKa ladder and the test asserted it. That made the defect the contract
    and is what blocked gating the ladder behind explicit reproduction-only
    intent, since a broken table was one of the ways to reach it by accident.

    An unreadable table is not the same fact as an absent one. Absent means the
    database predates the microspecies work and the ladder is the only
    transform its data supports. Present-but-broken means the intended
    transform cannot run, and the ladder's answer is not a smaller version of
    the right one -- 6.40 kJ/mol RMS against literature versus 0.90, with a
    step-function failure mode. Reporting PATH_UNDEFINED keeps the two apart,
    and still does not abort the curation run.
    """
    entry = _nad_entry(with_microspecies=False)
    entry.custom_data["microspecies"] = [{"charge": 0}]  # missing everything else

    result = _transform(entry)

    assert result["transform_path"] == PATH_UNDEFINED
    assert result["dG_prime_o_f"] == pytest.approx(BIGM_DG)
    # No transform ran, so there is nothing to report about one.
    assert result["charge_ensemble_mean"] is None
    assert result["nH_ensemble_mean"] is None
    assert result["transform_p_mg"] is None


def test_absent_table_still_reaches_the_ladder() -> None:
    """The companion to the test above: absent is not broken.

    ``microspecies: None`` is what a pre-microspecies database looks like once
    loaded, and it must keep routing to the ladder -- that is the regression
    harness's before-arm.
    """
    entry = _nad_entry(with_microspecies=False)
    assert entry.custom_data["microspecies"] is None

    assert _transform(entry)["transform_path"] == PATH_PKA_LADDER


def test_a_malformed_table_on_microspecies_aware_data_still_fails_loudly() -> None:
    """A recorded status plus an unreadable table is a build defect.

    ``PATH_UNDEFINED`` is the answer for a database that never had a working
    table for this compound. When ``microspecies_status`` says a build asked
    eQuilibrator and got one, a table that will not parse is a fault in the
    build, and stays a hard failure rather than degrading one metabolite to
    undefined where nobody would look for it.
    """
    from stoika.thermo.calculations import LadderOnMicrospeciesDataError

    entry = _nad_entry(with_microspecies=False)
    entry.custom_data["microspecies"] = [{"charge": 0}]
    entry.custom_data["microspecies_status"] = "ok"

    with pytest.raises(LadderOnMicrospeciesDataError):
        _transform(entry)


def test_a_malformed_table_is_not_rescued_by_a_ladder_declaration() -> None:
    """Declaring reproduction intent buys the ladder, not a broken table.

    The declaration says "legacy numbers are the goal". It cannot make an
    unreadable table readable, so the route is still undefined.
    """
    from stoika.thermo.calculations import declare_pka_ladder_reproduction

    entry = _nad_entry(with_microspecies=False)
    entry.custom_data["microspecies"] = [{"charge": 0}]

    with declare_pka_ladder_reproduction("test"):
        assert _transform(entry)["transform_path"] == PATH_UNDEFINED


def test_p_mg_reaches_the_microspecies_transform_only() -> None:
    at_default = _transform(_nad_entry(with_microspecies=True))
    at_three = _transform(_nad_entry(with_microspecies=True), p_mg=3.0)

    assert at_default["transform_p_mg"] == DEFAULT_P_MG
    assert at_three["transform_p_mg"] == 3.0
    assert at_three["dG_prime_o_f"] < at_default["dG_prime_o_f"]

    # The ladder has no magnesium term, so pMg cannot move it.
    ladder_default = _transform(_nad_entry(with_microspecies=False))
    ladder_three = _transform(_nad_entry(with_microspecies=False), p_mg=3.0)
    assert ladder_default["dG_prime_o_f"] == ladder_three["dG_prime_o_f"]
    assert ladder_default["transform_p_mg"] is None


def test_microspecies_path_reports_major_species_and_ensemble_separately() -> None:
    result = _transform(_nad_entry(with_microspecies=True))

    # The reference the stored ΔfG° is quoted for.
    assert result["charge_transformed"] == pytest.approx(-1.0)
    assert result["nH_transformed"] == pytest.approx(26.0)
    # The physical average, which is a different number and a different key.
    assert result["charge_ensemble_mean"] == pytest.approx(-1.0, abs=0.05)
    assert result["nH_ensemble_mean"] == pytest.approx(26.0, abs=0.05)


def test_ladder_path_has_no_ensemble_to_report() -> None:
    result = _transform(_nad_entry(with_microspecies=False))

    assert result["charge_ensemble_mean"] is None
    assert result["nH_ensemble_mean"] is None


def test_cc_vector_passes_through_both_paths() -> None:
    """The Legendre transform never touches ``x``; neither path may drop it."""
    sparse = {"i": [3.0], "v": [1.0]}
    for with_ms in (True, False):
        entry = _nad_entry(with_microspecies=with_ms)
        entry.custom_data["cc_compound_vector"] = sparse
        entry.custom_data["cc_vector_status"] = "ok"
        result = _transform(entry)
        assert result["cc_compound_vector"] == sparse
        assert result["cc_vector_status"] == "ok"


# --- the legacy ladder's restored gate ----------------------------------------


def _ladder_entry(pkas: list[float]) -> MetaboliteThermoData:
    return MetaboliteThermoData(
        id="x_c",
        dg0_f=-500.0,
        dg0_f_uncertainty=2.0,
        pkas=pkas,
        charge_reference=0,
        num_protons_reference=6,
        custom_data={"original_db_error": "Nil"},
    )


def test_ladder_leaves_the_reference_alone_when_no_pka_is_in_window() -> None:
    """matTFA ``calcDGspA.m`` returns the database values when ``acceptedpKas``
    is empty; pyTFA does the same. This port had dropped that gate, so pKas
    below MIN_pH shifted the reference species with no matching term in the
    binding polynomial.
    """
    result = _transform(_ladder_entry([1.86, 2.5]))

    assert result["transform_path"] == PATH_PKA_LADDER
    assert result["charge_transformed"] == pytest.approx(0.0)
    assert result["nH_transformed"] == pytest.approx(6.0)


def test_ladder_engages_when_a_pka_is_in_window() -> None:
    """With the gate open, the sub-window pKas still count toward ``charge_A``.

    That asymmetry is matTFA's own (``sp_charge = -length(pKaList < MAX_pH)``
    against ``getpKa``'s range-filtered list) and is reproduced deliberately,
    so the gate fix must not quietly change it.
    """
    result = _transform(_ladder_entry([1.86, 2.5, 6.4]))

    assert result["transform_path"] == PATH_PKA_LADDER
    assert result["charge_transformed"] == pytest.approx(-3.0)


def test_ladder_is_unchanged_for_data_with_no_pkas_at_all() -> None:
    result = _transform(_ladder_entry([]))

    assert result["charge_transformed"] == pytest.approx(0.0)
    assert result["nH_transformed"] == pytest.approx(6.0)


# --- transport charge ---------------------------------------------------------


def _symport_reaction(*, thermo_charge: float | None) -> StoikaReaction:
    nh4_e = StoikaMetabolite(
        id_="nh4_e", formula="H4N", charge=1, compartment="e"
    )
    nh4_c = StoikaMetabolite(
        id_="nh4_c", formula="H4N", charge=1, compartment="c"
    )
    if thermo_charge is not None:
        nh4_e.thermo = {"charge_transformed": thermo_charge}
        nh4_c.thermo = {"charge_transformed": thermo_charge}
    rxn = StoikaReaction(id_="NH4t")
    rxn.add_metabolites({nh4_e: -1.0, nh4_c: 1.0})
    return rxn


def test_transport_uses_the_metabolites_own_charge() -> None:
    """``charge_transformed`` is a reference-species index, not a charge.

    ``NH4tpp`` is the case that shows it: ammonium is ~95 % NH4⁺ at pH 7.6, but
    the ladder's ``charge_A = -len(pKa < 9)`` indexes the neutral NH3 step
    because ammonium's only pKa is 8.86. Reading it here gave that reaction
    +14.47 kJ/mol of z·F·Δψ where the physics gives −14.47 — a cation entering
    the 150 mV-negative cytosol is favourable.
    """
    with_thermo = find_transported_mets(_symport_reaction(thermo_charge=-1.0))
    assert with_thermo["nh4"]["charge"] == pytest.approx(1.0)

    without_thermo = find_transported_mets(_symport_reaction(thermo_charge=None))
    assert without_thermo["nh4"]["charge"] == pytest.approx(1.0)


def test_transport_charge_survives_an_uncurated_model() -> None:
    """No ``thermo`` dict at all is still fine — the charge is on the metabolite."""
    transported = find_transported_mets(_symport_reaction(thermo_charge=None))
    assert set(transported) == {"nh4"}
    assert transported["nh4"]["coeff"] == pytest.approx(1.0)


# --- the ladder x eQuilibrator guard -------------------------------------------


def test_the_ladder_is_refused_on_microspecies_aware_equilibrator_data() -> None:
    """``ladder x eQuilibrator`` is a defect, not a reproduction path.

    The ladder anchors Δ_f G° on a reference species; eQuilibrator quotes it for
    the major microspecies at pH 7. Combining the two gave a ~37 kJ/mol RMS
    offset against eQuilibrator's own ``standard_dgf_prime``. It must fail
    loudly rather than emit a number under a plausible ``transform_path``.
    """
    from stoika.thermo.calculations import LadderOnMicrospeciesDataError

    entry = _nad_entry(with_microspecies=False)
    # A build that asked eQuilibrator for a table and recorded the answer.
    entry.custom_data["microspecies_status"] = "absent"

    with pytest.raises(LadderOnMicrospeciesDataError):
        _transform(entry)


def test_a_pre_microspecies_database_is_still_allowed_down_the_ladder() -> None:
    """Thermo JSONs written before the microspecies work carry no status at all.

    Those are the documented reproduction path — the "before" arm of a
    regression comparison is built from one — so blocking them would delete the
    baseline rather than protect it.
    """
    entry = _nad_entry(with_microspecies=False)
    assert "microspecies_status" not in entry.custom_data

    assert _transform(entry)["transform_path"] == PATH_PKA_LADDER


def test_the_guard_does_not_fire_when_the_table_is_actually_used() -> None:
    entry = _nad_entry(with_microspecies=True)
    entry.custom_data["microspecies_status"] = "ok"

    assert _transform(entry)["transform_path"] == PATH_MICROSPECIES
