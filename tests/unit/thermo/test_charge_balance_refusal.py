"""A reaction the model does not conserve charge in has no defined Δ_r G'°.

Same argument as the H-balance refusal in ``_legendre_ph_frame_kj``, applied to
the other transport term. ``W_el = F · Σ_i ν_i z_i ψ_c(i)`` and ψ has an
**arbitrary zero**: shift every compartment potential by a common ψ₀ — the same
physical arrangement, differently referenced — and ``W_el`` moves by
``F ψ₀ Σ_i ν_i z_i``. That is zero for every reaction the model conserves charge
in, and for no other. So a charge-unbalanced reaction does not have one
Δ_r G'°; it has a family of them indexed by a convention.

Before 2026-08-09 there was no such refusal, and the gap showed up first on the
*single-compartment* case: ``_membrane_potential_work_kj`` early-exits on
``len(comps) < 2`` and returns 0.0 **before** the charge-balance test, so those
reactions were charged zero electrical work while the Φ form predicts
``F ψ_c Σ ν z ≠ 0``. ``Δ_r G'° = Σ_i ν_i Φ_i`` then failed and a cycle through
one of them did not telescope — which is what
``test_a_cycle_through_the_formerly_breaking_reaction`` measures, in both
directions.

Related but distinct: ``test_ph_frame_state_function.py::
test_charge_only_mismatch_is_reported_but_does_not_refuse`` says a *metabolite*
whose curated charge disagrees with its annotation does not refuse anything.
That is still true and is a different subject — the refusal here is about the
**reaction's** charge sum, which a mis-annotated metabolite can of course make
non-zero.
"""

from __future__ import annotations

import logging

import pytest

from stoika.core.metabolite import StoikaMetabolite
from stoika.core.reaction import StoikaReaction
from stoika.thermo.calculations import (
    CHARGE_REFUSAL_ALL,
    CHARGE_REFUSAL_ENV,
    CHARGE_REFUSAL_INTRA_COMPARTMENT,
    CHARGE_REFUSAL_OFF,
    _charge_balance_refusal,
    _charge_imbalance,
    calculate_dg_prime_o_reaction,
    charge_balance_refusal,
    charge_balance_refusal_scope,
)
from stoika.utils.numerics import BIGM_DG

T_K = 298.15
FARADAY = 96.48533212

#: One pH for both compartments, so the proton-bath term is identically zero
#: (``_legendre_ph_frame_kj`` exits on a single bath) and every number below is
#: the electrical term and the chemistry, nothing else.
PH = {"a": 7.0, "b": 7.0}

#: E. coli's curated arrangement, renamed: a is the cytosol, b the periplasm.
PSI = {"a": -150.0, "b": 0.0}


def _met(
    met_id: str,
    compartment: str,
    *,
    charge: float,
    formula: str = "CH2",
    dgf: float = 0.0,
) -> StoikaMetabolite:
    met = StoikaMetabolite(met_id, met_id, compartment=compartment)
    met.formula = formula
    met.charge = charge
    met.thermo = {
        "units": "kj/mol",
        "dG_prime_o_f": dgf,
        "dG_prime_o_f_unc": 1.0,
        "is_major_species_undefined": False,
        "transform_path": "microspecies",
    }
    return met


def _rxn(rxn_id: str, stoich: dict) -> StoikaReaction:
    reaction = StoikaReaction(rxn_id, rxn_id)
    reaction.add_metabolites(stoich)
    return reaction


def _dgo(reaction: StoikaReaction, psi: dict[str, float] | None = None) -> float:
    dgo, _sigma = calculate_dg_prime_o_reaction(
        reaction, T_K, PH, PSI if psi is None else psi
    )
    return dgo


# --- the defect this closes: intra-compartment, charge-unbalanced ------------
def test_charge_unbalanced_intra_compartment_is_refused() -> None:
    """The reaction the old ``len(comps) < 2`` early exit silently cleared.

    ``X⁻ → Y`` inside the cytosol: Σ ν z = +1, so the Φ form predicts
    ``F ψ_a · 1 = −14.47`` kJ/mol of electrical work while the engine charged
    exactly 0. Neither number is the reaction's Δ_r G'°, because both move with
    the reference.
    """
    reaction = _rxn(
        "CHEM_A",
        {_met("x_a", "a", charge=-1.0): -1.0, _met("y_a", "a", charge=0.0): 1.0},
    )
    assert _charge_imbalance(reaction) == pytest.approx(1.0)
    dgo, sigma = calculate_dg_prime_o_reaction(reaction, T_K, PH, PSI)
    assert dgo == BIGM_DG
    assert sigma == BIGM_DG


def test_refusal_does_not_depend_on_the_value_of_psi() -> None:
    """ψ = 0 is a *choice of origin*, not an absence of potential.

    Recon3D has 2 of these in its extracellular compartment, which the human
    compartment file pins at 0 mV. Clearing them would make the refusal a
    property of where the file put its zero, which is the thing being refused.
    """
    reaction = _rxn(
        "CHEM_E",
        {_met("x_b", "b", charge=-1.0): -1.0, _met("y_b", "b", charge=0.0): 1.0},
    )
    assert _dgo(reaction, {"a": 0.0, "b": 0.0}) == BIGM_DG
    assert _dgo(reaction, {"a": -2700.0, "b": -2550.0}) == BIGM_DG


def test_biomass_style_pseudo_reaction_is_refused() -> None:
    """``BIOMASS_Ecoli_core_w_GAM`` in miniature: Σ ν z = +21.96, σ = 226 kJ/mol.

    e_coli_core's biomass reaction carried a live thermodynamic constraint it
    has no business carrying, and it was the model's only instance.
    """
    reaction = _rxn(
        "BIOMASS",
        {
            _met("atp_a", "a", charge=-4.0, formula="C10H12N5O13P3"): -59.81,
            _met("adp_a", "a", charge=-3.0, formula="C10H12N5O10P2"): 59.81,
        },
    )
    assert _charge_imbalance(reaction) == pytest.approx(59.81)
    assert _dgo(reaction) == BIGM_DG


# --- what must NOT change: the charge-balanced intra-compartment case --------
def test_charge_balanced_intra_compartment_is_still_exactly_zero_corrected() -> None:
    """No electrical term, no bath term, and no refusal: Δ_r G'° is the chemistry.

    This is the ~85 % of a genome-scale model, and the whole point of the
    refusal being a *per-reaction* decision is that it leaves this set alone.
    """
    reaction = _rxn(
        "CHEM_OK",
        {
            _met("x_a", "a", charge=-1.0, dgf=-100.0): -1.0,
            _met("y_a", "a", charge=-1.0, dgf=-130.0): 1.0,
        },
    )
    assert _charge_imbalance(reaction) == 0.0
    assert _charge_balance_refusal(reaction, PSI) is None
    # Σ ν Δ_f G'° = −130 − (−100) = −30, and nothing is added to it.
    assert _dgo(reaction) == pytest.approx(-30.0, abs=1e-12)
    # And it is exactly the same under a wholesale reference shift.
    shifted = {k: v - 2700.0 for k, v in PSI.items()}
    assert _dgo(reaction, shifted) == pytest.approx(-30.0, abs=1e-12)


def test_charge_balanced_translocation_keeps_its_electrical_work() -> None:
    """``X⁻`` moved b → a across 150 mV is still worth ``F · (−1) · (−0.150)``."""
    reaction = _rxn(
        "T_X",
        {_met("x_b", "b", charge=-1.0): -1.0, _met("x_a", "a", charge=-1.0): 1.0},
    )
    assert _dgo(reaction) == pytest.approx(FARADAY * 0.150, abs=1e-9)


# --- consequence: telescoping -----------------------------------------------
def _breaking_cycle() -> list[tuple[StoikaReaction, float]]:
    """A four-leg cycle with ``S n = 0`` exactly, n = (1, 1, 1, 1).

    ``X⁻`` and ``Y`` are isomers of different charge, so the two chemistry legs
    are charge-unbalanced by ±1 and the two translocations are balanced. Charge
    imbalance telescopes around the cycle (``Σ_j n_j Σ_i ν_ij z_i = Σ_i z_i
    (Sn)_i = 0``), which is exactly why a cycle *can* contain such reactions and
    why the old engine's answer was not zero:

        CHEM_A  X_a → Y_a   Σ ν z = +1, intra a, engine charged 0.0
        T_Y     Y_a → Y_b   balanced, Y uncharged, W_el = 0
        CHEM_B  Y_b → X_b   Σ ν z = −1, intra b, engine charged 0.0
        T_X     X_b → X_a   balanced, W_el = F · 0.150 = +14.4728
    """
    x = {k: _met(f"x_{k}", k, charge=-1.0) for k in ("a", "b")}
    y = {k: _met(f"y_{k}", k, charge=0.0) for k in ("a", "b")}
    return [
        (_rxn("CHEM_A", {x["a"]: -1.0, y["a"]: 1.0}), 1.0),
        (_rxn("T_Y", {y["a"]: -1.0, y["b"]: 1.0}), 1.0),
        (_rxn("CHEM_B", {y["b"]: -1.0, x["b"]: 1.0}), 1.0),
        (_rxn("T_X", {x["b"]: -1.0, x["a"]: 1.0}), 1.0),
    ]


def test_a_cycle_through_the_formerly_breaking_reaction() -> None:
    """Both halves of the claim, on one cycle.

    With the refusal off, the cycle carries ``F · 0.150 = +14.4728`` kJ/mol of
    manufacturable drive: the two chemistry legs are charged 0.0 where the Φ
    form wants ``F ψ_a (+1)`` and ``F ψ_b (−1)``, and only the second of those
    is zero. With the refusal on, both legs return ``BIGM_DG`` — they are gone
    from the live set — so no live cycle passes through them and the remaining
    live reactions telescope exactly.
    """
    with charge_balance_refusal(CHARGE_REFUSAL_OFF):
        legs = _breaking_cycle()
        drive = sum(coeff * _dgo(rxn) for rxn, coeff in legs)
        assert drive == pytest.approx(FARADAY * 0.150, abs=1e-9)
        assert abs(drive) > 1.0  # not a rounding artefact

    with charge_balance_refusal(CHARGE_REFUSAL_ALL):
        legs = _breaking_cycle()
        values = {rxn.id: _dgo(rxn) for rxn, _coeff in legs}
        refused = {rid for rid, v in values.items() if v == BIGM_DG}
        assert refused == {"CHEM_A", "CHEM_B"}
        live = {rid: v for rid, v in values.items() if rid not in refused}
        # What survives is a linear functional of the stoichiometric column, so
        # the surviving legs carry no drive that a cycle could exploit: the two
        # translocations of an uncharged and a charged species.
        assert live["T_Y"] == pytest.approx(0.0, abs=1e-12)
        assert live["T_X"] == pytest.approx(FARADAY * 0.150, abs=1e-9)


def test_a_charge_balanced_cycle_still_telescopes_exactly() -> None:
    """The control: the refusal must not perturb a cycle it does not touch.

    ``X⁻`` shuttled a → b → a, chemistry to ``Y⁻`` and back, every leg
    charge-balanced. Sums to zero before and after, to machine precision.
    """

    def _legs() -> list[tuple[StoikaReaction, float]]:
        x = {k: _met(f"x_{k}", k, charge=-1.0, dgf=-100.0) for k in ("a", "b")}
        y = {k: _met(f"y_{k}", k, charge=-1.0, dgf=-130.0) for k in ("a", "b")}
        return [
            (_rxn("Xab", {x["a"]: -1.0, x["b"]: 1.0}), 1.0),
            (_rxn("XY_b", {x["b"]: -1.0, y["b"]: 1.0}), 1.0),
            (_rxn("Yba", {y["b"]: -1.0, y["a"]: 1.0}), 1.0),
            (_rxn("YX_a", {y["a"]: -1.0, x["a"]: 1.0}), 1.0),
        ]

    for scope in (CHARGE_REFUSAL_OFF, CHARGE_REFUSAL_ALL):
        with charge_balance_refusal(scope):
            legs = _legs()
            for rxn, _coeff in legs:
                assert _dgo(rxn) != BIGM_DG, (scope, rxn.id)
            assert abs(sum(coeff * _dgo(rxn) for rxn, coeff in legs)) < 1e-12, scope


# --- scope ------------------------------------------------------------------
def _cross_compartment_unbalanced() -> StoikaReaction:
    """A translocation the model loses a charge on — Recon3D's ``pi_*`` class.

    Under ``all`` it is refused. Under ``intra_compartment`` it survives and
    takes the identity-matched fallback, which is what that scope buys and what
    it costs.
    """
    return _rxn(
        "T_BAD",
        {_met("p_b", "b", charge=0.0): -1.0, _met("p_a", "a", charge=-2.0): 1.0},
    )


def test_scope_all_refuses_the_cross_compartment_case() -> None:
    with charge_balance_refusal(CHARGE_REFUSAL_ALL):
        assert _dgo(_cross_compartment_unbalanced()) == BIGM_DG


def test_scope_intra_compartment_lets_the_cross_compartment_case_through() -> None:
    with charge_balance_refusal(CHARGE_REFUSAL_INTRA_COMPARTMENT):
        assert _dgo(_cross_compartment_unbalanced()) != BIGM_DG
        reaction = _rxn(
            "CHEM_A",
            {_met("x_a", "a", charge=-1.0): -1.0, _met("y_a", "a", charge=0.0): 1.0},
        )
        assert _dgo(reaction) == BIGM_DG


def test_scope_off_restores_the_pre_2026_08_09_engine() -> None:
    with charge_balance_refusal(CHARGE_REFUSAL_OFF):
        reaction = _rxn(
            "CHEM_A",
            {_met("x_a", "a", charge=-1.0): -1.0, _met("y_a", "a", charge=0.0): 1.0},
        )
        # 0.0 chemistry and 0.0 electrical work — the value the Φ form disagrees
        # with, kept only so the regression has something to be measured against.
        assert _dgo(reaction) == pytest.approx(0.0, abs=1e-12)


def test_default_scope_is_all() -> None:
    assert charge_balance_refusal_scope() == CHARGE_REFUSAL_ALL


def test_unknown_scope_is_refused_loudly() -> None:
    with pytest.raises(ValueError, match="unknown charge-balance refusal scope"):
        with charge_balance_refusal("sometimes"):
            pass


def test_unrecognised_environment_value_does_not_weaken_the_guard(
    monkeypatch: pytest.MonkeyPatch,
    caplog: pytest.LogCaptureFixture,
) -> None:
    import stoika.thermo.calculations as tc

    monkeypatch.setenv(CHARGE_REFUSAL_ENV, "yes-please")
    monkeypatch.setattr(tc, "_charge_refusal_env_warned", False)
    with caplog.at_level(logging.WARNING, logger="stoika.thermo.calculations"):
        scopes = [charge_balance_refusal_scope() for _ in range(5)]
    assert scopes == [CHARGE_REFUSAL_ALL] * 5
    # Once per process, not once per reaction: this resolver runs on every
    # reaction and Recon3D has 10 600 of them.
    complaints = [
        r for r in caplog.records if "not a recognised charge-balance" in r.getMessage()
    ]
    assert len(complaints) == 1


def test_environment_value_is_honoured(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv(CHARGE_REFUSAL_ENV, CHARGE_REFUSAL_OFF)
    assert charge_balance_refusal_scope() == CHARGE_REFUSAL_OFF


def test_scoped_override_beats_the_environment(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv(CHARGE_REFUSAL_ENV, CHARGE_REFUSAL_OFF)
    with charge_balance_refusal(CHARGE_REFUSAL_ALL):
        assert charge_balance_refusal_scope() == CHARGE_REFUSAL_ALL


# --- applicability ----------------------------------------------------------
def test_no_compartment_potentials_means_no_refusal() -> None:
    """With no ψ supplied, ``z`` never reaches Δ_r G'° and Φ has no electrical
    piece, so the form telescopes whatever the charges are. Refusing there would
    remove thermodynamics for a term that is not in play."""
    reaction = _rxn(
        "CHEM_A",
        {_met("x_a", "a", charge=-1.0): -1.0, _met("y_a", "a", charge=0.0): 1.0},
    )
    assert _charge_balance_refusal(reaction, {}) is None
    dgo, _sigma = calculate_dg_prime_o_reaction(reaction, T_K, PH, None)
    assert dgo != BIGM_DG


def test_unknown_charge_refuses_nothing() -> None:
    """``None`` is "the model does not say", not "unbalanced".

    Telling an unannotated metabolite from an uncharged one is
    ``audit_charge_annotation``'s job, over the whole model; a per-reaction test
    cannot do it and must not pretend to.
    """
    met_a = _met("x_a", "a", charge=-1.0)
    met_b = _met("y_a", "a", charge=0.0)
    met_b.charge = None
    reaction = _rxn("CHEM_UNKNOWN", {met_a: -1.0, met_b: 1.0})
    assert _charge_imbalance(reaction) is None
    assert _charge_balance_refusal(reaction, PSI) is None


def test_the_refusal_is_whole_never_partial() -> None:
    """Nothing half-corrected: the mean, the scalar σ and the correlated block
    all go to the refused sentinel together.

    A reaction whose chemistry survived but whose electrical term was dropped
    would be a third function of the reaction — neither ``Σ ν Φ`` nor the
    fallback — and three functions for three classes of reaction cannot be one
    potential.
    """
    from stoika.thermo.cc_basis import COVERAGE_INCOMPLETE

    reaction = _rxn(
        "CHEM_A",
        {
            _met("x_a", "a", charge=-1.0, dgf=-100.0): -1.0,
            _met("y_a", "a", charge=0.0, dgf=-130.0): 1.0,
        },
    )
    details: dict = {}
    dgo, sigma = calculate_dg_prime_o_reaction(
        reaction, T_K, PH, PSI, correlated_details=details
    )
    # −30 kJ/mol of chemistry is on the table and is NOT returned.
    assert dgo == BIGM_DG
    assert sigma == BIGM_DG
    assert details["coverage"] == COVERAGE_INCOMPLETE
    assert details["sigma_quadrature"] == BIGM_DG


# --- the log line -----------------------------------------------------------
def test_refusal_logs_at_warning_naming_the_reaction_and_the_imbalance(
    caplog: pytest.LogCaptureFixture,
) -> None:
    reaction = _rxn(
        "CHEM_A",
        {_met("x_a", "a", charge=-1.0): -1.0, _met("y_a", "a", charge=0.0): 1.0},
    )
    with caplog.at_level(logging.WARNING, logger="stoika.thermo.calculations"):
        calculate_dg_prime_o_reaction(reaction, T_K, PH, PSI)
    messages = [r.getMessage() for r in caplog.records if r.levelno >= logging.WARNING]
    assert any(
        "CHEM_A" in m
        and "does not conserve charge" in m
        and "+1" in m
        and "no defined" in m
        for m in messages
    ), messages
