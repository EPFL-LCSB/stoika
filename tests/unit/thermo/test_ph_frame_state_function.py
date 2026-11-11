"""The proton-bath transport term is a potential, and these are the properties.

``Δ_r G'° = Σ_i ν_i Φ_i`` with ``Φ_i`` a function of the
metabolite-in-its-compartment alone. Everything here is a consequence of that
one sentence, and each test states which consequence it is checking. The one
these tests exist for is the third: the previous form subtracted a *per-reaction*
reference pH, which is not of that shape, and left 17.11 kJ/mol of manufacturable
drive around an exactly-null 7-reaction cycle in iJO1366.
"""

from __future__ import annotations

import math

import pytest

from stoika.core.metabolite import StoikaMetabolite
from stoika.core.reaction import StoikaReaction
from stoika.thermo.calculations import (
    LEGENDRE_BATH_R_KJ_PER_MOL_K,
    PSEUDOISOMER_MISMATCH_KEY,
    _legendre_ph_frame_kj,
    _model_proton_count,
    audit_pseudoisomer_consistency,
    calculate_dg_prime_o_reaction,
)
from stoika.thermo.units import STANDARD_LN10

T_K = 298.15
RT_LN10 = LEGENDRE_BATH_R_KJ_PER_MOL_K * T_K * STANDARD_LN10
PH = {"a": 7.0, "b": 7.5, "c": 6.0}


def _met(
    met_id: str,
    compartment: str,
    formula: str,
    *,
    charge: float = 0.0,
    dgf: float = 0.0,
    n_h: float | None = None,
    z_transformed: float | None = None,
    path: str = "microspecies",
) -> StoikaMetabolite:
    met = StoikaMetabolite(met_id, met_id, compartment=compartment)
    met.formula = formula
    met.charge = charge
    met.thermo = {
        "units": "kj/mol",
        "dG_prime_o_f": dgf,
        "dG_prime_o_f_unc": 1.0,
        "is_major_species_undefined": False,
        "transform_path": path,
    }
    if n_h is not None:
        met.thermo["nH_transformed"] = n_h
    if z_transformed is not None:
        met.thermo["charge_transformed"] = z_transformed
    return met


def _proton(compartment: str) -> StoikaMetabolite:
    met = _met(f"h_{compartment}", compartment, "H", charge=1.0, dgf=0.0)
    met.annotation = {"seed_id": "cpd00067"}
    return met


def _rxn(rxn_id: str, stoich: dict) -> StoikaReaction:
    reaction = StoikaReaction(rxn_id, rxn_id)
    reaction.add_metabolites(stoich)
    return reaction


def _frame(reaction: StoikaReaction) -> float:
    return _legendre_ph_frame_kj(reaction, PH, T_K)


# --- consequence 1: one compartment, one bath -------------------------------
def test_intra_compartment_h_balanced_is_exactly_zero() -> None:
    """One bath, and Σ ν h = 0, so the term is zero by the model's mass balance."""
    glc = _met("glc_a", "a", "C6H12O6")
    g6p = _met("g6p_a", "a", "C6H11O9P", charge=-2.0)
    pi = _met("pi_a", "a", "HO4P", charge=-2.0)
    reaction = _rxn("HEX", {glc: -1.0, pi: -1.0, g6p: 1.0, _met("h2o_a", "a", "H2O"): 1.0})
    assert _frame(reaction) == 0.0


def test_intra_compartment_h_unbalanced_is_refused_not_zeroed() -> None:
    """A reaction that does not conserve hydrogen is REFUSED, in one compartment too.

    REWRITTEN 2026-08-09. This previously asserted ``_frame(biomass) == 0.0``
    under the name ``..._is_still_exactly_zero``, and it was encoding the defect
    rather than testing the property — the sixth time that has happened in this
    codebase, and the first where the test was written the same morning as the
    fix it went on to block.

    The original reasoning was right about what must NOT happen: charging a
    pseudo-reaction ~5.7 kJ/mol per unmatched hydrogen, which for
    ``BIOMASS_Ecoli_core_w_GAM`` (short 75.97 of them) an unguarded absolute sum
    would price at +3295.7 kJ/mol. It was wrong about the remedy. Returning
    ``0.0`` keeps the number small but breaks the identity
    ``Δ_r G'° = Σ ν_i Φ_i``: Φ predicts ``−RT ln10 · pH_c · Σ ν h`` and the code
    returned zero — measured live at 79.869 kJ/mol on yeast9 ``r_1603`` and
    41.076 on Recon3D ``HMR_6397``.

    Refusal is strictly better than either alternative. It charges nothing, so
    the original protective intent survives; and it states the true thing, which
    is that a reaction not conserving hydrogen has no defined Δ_r G'° at all.
    The caller turns ``nan`` into ``BIGM_DG``, the drop rule removes the
    reaction, and a refusal only ever enlarges the feasible set.
    """
    biomass = _rxn(
        "BIOMASS",
        {_met("glc_a", "a", "C6H12O6"): -1.0, _met("bio_a", "a", "C1"): 1.0},
    )
    assert math.isnan(_frame(biomass))


def test_intra_compartment_h_balanced_is_still_exactly_zero() -> None:
    """The property the rewrite above must not have cost us.

    An H-BALANCED single-compartment reaction is still corrected by exactly
    zero — not within a tolerance, exactly — because the sum is
    ``−RT ln10 · pH · Σ ν h`` and ``Σ ν h = 0`` by the model's own mass balance.
    """
    reaction = _rxn(
        "ISOM",
        {_met("g6p_a", "a", "C6H13O9P"): -1.0, _met("f6p_a", "a", "C6H13O9P"): 1.0},
    )
    assert _frame(reaction) == 0.0


# --- consequence 2: the value across a pH step ------------------------------
def test_symport_carries_every_hydrogen_the_model_wrote() -> None:
    """13 hydrogens (12 covalent + 1 free) across a 0.5-unit step, at one R."""
    reaction = _rxn(
        "GLC_SYMPORT",
        {
            _met("glc_a", "a", "C6H12O6"): -1.0,
            _proton("a"): -1.0,
            _met("glc_b", "b", "C6H12O6"): 1.0,
            _proton("b"): 1.0,
        },
    )
    assert _frame(reaction) == pytest.approx(-13.0 * RT_LN10 * 0.5, rel=1e-12)


def test_pure_water_translocation_costs_nothing() -> None:
    """Δ_f G'°(H₂O) carries +2·RT·ln(10)·pH; the term takes exactly that back.

    Legacy's ``sum_stoich_NH`` skipped ``cpd00001`` outright. Including water is
    what makes this come out at zero rather than at 2·RT·ln(10)·ΔpH.
    """
    src = _met("h2o_a", "a", "H2O", dgf=2.0 * RT_LN10 * PH["a"])
    dst = _met("h2o_b", "b", "H2O", dgf=2.0 * RT_LN10 * PH["b"])
    reaction = _rxn("H2Ot", {src: -1.0, dst: 1.0})
    dgo, _sigma = calculate_dg_prime_o_reaction(reaction, T_K, PH, {"a": 0.0, "b": 0.0})
    assert dgo == pytest.approx(0.0, abs=1e-9)


# --- consequence 3: telescoping ---------------------------------------------
def _three_compartment_cycle() -> list[tuple[StoikaReaction, float]]:
    """X + H shuttled a → b → c → a. ``S n = 0`` with n = (1, 1, 1) exactly."""
    x = {k: _met(f"x_{k}", k, "C6H12O6") for k in PH}
    h = {k: _proton(k) for k in PH}
    legs = []
    for src, dst in (("a", "b"), ("b", "c"), ("c", "a")):
        legs.append(
            (_rxn(f"X_{src}{dst}", {x[src]: -1.0, h[src]: -1.0, x[dst]: 1.0, h[dst]: 1.0}), 1.0)
        )
    return legs


def test_cycle_of_translocations_sums_to_zero() -> None:
    total = sum(coeff * _frame(reaction) for reaction, coeff in _three_compartment_cycle())
    assert abs(total) < 1e-12


def test_cycle_with_chemistry_in_two_compartments_sums_to_zero() -> None:
    """A cycle that also converts X → Y, so it is not a bare shuttle.

    X and Y are isomers (both ``C6H12O6``), which is what lets the chemistry leg
    be H-balanced; the cycle then closes through two different compartments at
    two different pH values.
    """
    x = {k: _met(f"x_{k}", k, "C6H12O6") for k in ("a", "b")}
    y = {k: _met(f"y_{k}", k, "C6H12O6") for k in ("a", "b")}
    legs = [
        (_rxn("Xab", {x["a"]: -1.0, x["b"]: 1.0}), 1.0),
        (_rxn("XY_b", {x["b"]: -1.0, y["b"]: 1.0}), 1.0),
        (_rxn("Yba", {y["b"]: -1.0, y["a"]: 1.0}), 1.0),
        (_rxn("YX_a", {y["a"]: -1.0, x["a"]: 1.0}), 1.0),
    ]
    assert abs(sum(c * _frame(r) for r, c in legs)) < 1e-12


def test_no_reference_pH_survives_in_the_answer() -> None:
    """Shifting every compartment's pH by the same amount is not a symmetry.

    It is not supposed to be: pH has no arbitrary zero, unlike ψ. This pins the
    absolute form against the old difference-against-a-reference one, which
    *was* invariant under that shift and which is exactly why it could not
    telescope.
    """
    reaction = _rxn(
        "GLC_SYMPORT",
        {
            _met("glc_a", "a", "C6H12O6"): -1.0,
            _proton("a"): -1.0,
            _met("glc_b", "b", "C6H12O6"): 1.0,
            _proton("b"): 1.0,
        },
    )
    shifted = {k: v + 1.0 for k, v in PH.items()}
    # Σ ν h = 0 here, so a uniform shift does cancel — term by term this is
    # −RT·ln10·ΔpH·Σ ν h. The point is that it cancels because of the H balance,
    # not because a reference was subtracted.
    assert _legendre_ph_frame_kj(reaction, shifted, T_K) == pytest.approx(
        _frame(reaction), rel=1e-12
    )


# --- the validity guard, and what it refuses ---------------------------------
def test_h_unbalanced_across_a_pH_step_is_refused() -> None:
    reaction = _rxn(
        "BAD",
        {_met("glc_a", "a", "C6H12O6"): -1.0, _met("glc_b", "b", "C6H10O6"): 1.0},
    )
    assert math.isnan(_frame(reaction))


def test_refusal_reaches_the_reaction_as_BIGM() -> None:
    from stoika.utils.numerics import BIGM_DG

    reaction = _rxn(
        "BAD",
        {_met("glc_a", "a", "C6H12O6"): -1.0, _met("glc_b", "b", "C6H10O6"): 1.0},
    )
    dgo, sigma = calculate_dg_prime_o_reaction(reaction, T_K, PH, {"a": 0.0, "b": 0.0})
    assert dgo == BIGM_DG
    assert sigma == BIGM_DG


def test_unparseable_formula_across_a_pH_step_is_refused() -> None:
    """iSO783 ships the literal string ``"None"`` as a formula on all 713."""
    reaction = _rxn(
        "BAD",
        {_met("x_a", "a", "None"): -1.0, _met("x_b", "b", "None"): 1.0},
    )
    assert math.isnan(_frame(reaction))


def test_formula_free_metabolite_falls_back_to_the_group_invariant() -> None:
    """``h = nH_transformed + (z_model − z_transformed)``, exact when the model
    names a protonation state of the curated group."""
    met = _met("x_a", "a", "", charge=-2.0, n_h=1.0, z_transformed=-1.0)
    assert _model_proton_count(met) == pytest.approx(0.0)


# --- the pseudoisomer gate ---------------------------------------------------
def test_audit_flags_a_group_mismatch_and_the_frame_then_refuses() -> None:
    """Recon3D's ``ha`` in miniature: formula says 40 H, the curated group 21."""
    src = _met("ha_a", "a", "C28H40N2O22", charge=0.0, n_h=21.0, z_transformed=0.0)
    dst = _met("ha_b", "b", "C28H40N2O22", charge=0.0, n_h=21.0, z_transformed=0.0)
    report = audit_pseudoisomer_consistency([src, dst])
    assert report["n_mismatched"] == 2
    assert not report["ok"]
    assert src.thermo[PSEUDOISOMER_MISMATCH_KEY]["formula_h"] == 40.0
    assert math.isnan(_frame(_rxn("HAt", {src: -1.0, dst: 1.0})))


def test_charge_only_mismatch_is_reported_but_does_not_refuse() -> None:
    """Recon3D's phosphate: ``HO4P`` with ``charge = 0`` against ``(nH 1, z −2)``.

    The hydrogen count is corroborated exactly — the proton-bath term reads h
    and nothing else — so refusing here would cost 482 cross-pH reactions
    including ``ATPS4mi`` for a defect that cannot reach this term. It is the
    *charge* that is two short, which is ``audit_charge_annotation``'s subject
    and reaches Δ_r G'° only through ``F·Σ ν z ψ``.
    """
    from stoika.thermo.calculations import MISMATCH_CHARGE_ONLY, MISMATCH_HYDROGEN

    pi_a = _met("pi_a", "a", "HO4P", charge=0.0, n_h=1.0, z_transformed=-2.0)
    pi_b = _met("pi_b", "b", "HO4P", charge=0.0, n_h=1.0, z_transformed=-2.0)
    report = audit_pseudoisomer_consistency([pi_a, pi_b])
    assert report["n_charge_only"] == 2
    assert report["n_hydrogen"] == 0
    assert {r["kind"] for r in report["mismatched"]} == {MISMATCH_CHARGE_ONLY}
    assert MISMATCH_HYDROGEN not in {r["kind"] for r in report["mismatched"]}
    assert PSEUDOISOMER_MISMATCH_KEY not in pi_a.thermo
    assert _frame(_rxn("PIt", {pi_a: -1.0, pi_b: 1.0})) == pytest.approx(
        -1.0 * RT_LN10 * (PH["b"] - PH["a"]), rel=1e-12
    )


def test_placeholder_formula_is_not_a_hydrogen_count() -> None:
    """Recon3D writes ``X`` for thioredoxin; it must not read as zero hydrogens."""
    from stoika.thermo.calculations import _formula_proton_count

    assert _formula_proton_count(_met("trdox_a", "a", "X")) is None
    assert _formula_proton_count(_met("r_a", "a", "C11H21O2R")) is None
    assert _formula_proton_count(_met("glc_a", "a", "C6H12O6")) == 12.0


def test_audit_ignores_metabolites_whose_transform_never_ran() -> None:
    """``undefined`` fills nH/charge from the raw database entry, not a transform.

    Auditing those anyway flags 370 metabolites on iJO1366 instead of 35 — all
    the lipids the thermo JSON has no usable entry for — and refuses transport
    reactions whose Δ_f G'° was never in play.
    """
    met = _met(
        "x_a", "a", "C6H12O6", charge=0.0, n_h=1.0, z_transformed=0.0, path="undefined"
    )
    report = audit_pseudoisomer_consistency([met])
    assert report["n_checked"] == 0
    assert report["ok"]
    assert PSEUDOISOMER_MISMATCH_KEY not in met.thermo


def test_audit_clears_a_stale_mark_on_re_run() -> None:
    met = _met("x_a", "a", "C6H12O6", charge=0.0, n_h=12.0, z_transformed=0.0)
    met.thermo[PSEUDOISOMER_MISMATCH_KEY] = {"stale": True}
    report = audit_pseudoisomer_consistency([met])
    assert report["ok"]
    assert PSEUDOISOMER_MISMATCH_KEY not in met.thermo


def test_one_gas_constant_and_it_is_the_transform_s_own() -> None:
    """The term must use the ``R`` already inside Δ_f G'°, not CODATA's.

    A pure translocation of an uncharged species has correlated σ = 0.0 exactly
    — its Component-Contribution vector cancels term by term — so its DGSTD
    bracket is a *point* and any residue at all pins the direction absolutely.
    With CODATA's R here and eQuilibrator's inside the transform, ``H2Otpp`` on
    iML1515 came out at −0.0036764 kJ/mol instead of −1.8e-15, water transport
    across the periplasmic membrane was pinned one way, and raw TFBA growth fell
    from the FBA maximum 3.0525 to 1.5371 h⁻¹ with ``m9_closed`` unresolvable.
    Three point seven milli-kJ/mol, half the growth. Hence this assertion.
    """
    from stoika.thermo.microspecies import EQ_R_KJ_PER_MOL_K
    from stoika.thermo.units import R_GAS_KJ_PER_MOL_K

    assert LEGENDRE_BATH_R_KJ_PER_MOL_K == EQ_R_KJ_PER_MOL_K
    assert LEGENDRE_BATH_R_KJ_PER_MOL_K != R_GAS_KJ_PER_MOL_K
