"""The charge-balance refusal does not protect against a DEAD charge vector.

Two different defects live on the same column and only one of them is gated.

``Σ_i ν_i z_i ≠ 0`` — an **inconsistent** charge vector.
    A reaction the model does not conserve charge in has no single Δ_r G'°.
    Refused per reaction since 2026-08-09 (``_charge_balance_refusal``, refusal
    5 of ``docs/strata/methods_thermo_generation.md`` §5.5). Covered by
    ``test_charge_balance_refusal.py``.

``z_i = 0`` (or ``None``) **everywhere** — an *absent* charge vector.
    Then ``Σ_i ν_i z_i = 0`` for every reaction *identically*, so the refusal
    above passes every single one of them — including every transport reaction
    across a curated 150 mV membrane. The model has no electrochemistry at all
    and no per-reaction test can say so, because ``0.0`` is the right answer for
    a genuinely uncharged translocation. This file pins that gap.

Why it matters now: all seven honeybee gut GEMs ship ``charge = 0`` on every
metabolite and both uranium ReMIND toys ship ``charge = None`` on every
metabolite. Measured 2026-08-09 by
an unpublished measurement script, with a compartment
file supplying a real ψ in every case: **0 of 9953 reactions refused**, across
2422 cross-compartment reactions. Not one.

``audit_charge_annotation`` is the check that *does* see it, and since
2026-08-10 it is also the check that **stops** it: the model-level gate in
``ThermoModel._check_charge_annotation`` raises on a charge column that cannot
support a membrane term, unless the arm is declared. The per-reaction gap above
is unchanged and unfixable at that scope — this file pins both halves: the gap
is real, and the gate is what covers it.

Two properties of the gate that the tests below are specifically about:

1. it is **gated on a ψ difference**, deliberately, because a model that crosses
   no potential has no membrane term to lose. That is also why the nine, whose
   compartments match no curation file and therefore all sit at 0 mV, do not
   raise *here* — they are refused one gate earlier, by
   ``assert_thermodynamic_instance``, for carrying no thermodynamic database at
   all;
2. it **survives a build**. The declaration lives on the model, so
   ``ProblemBuilder.build_tfba_problem``'s argument-free re-prepare sees it; and
   the builder's otherwise-swallowing ``except`` re-raises this one refusal
   specifically, because that ``except`` is where the old opt-in refusal died.
"""

from __future__ import annotations

import pytest

from stoika.core.metabolite import StoikaMetabolite
from stoika.core.reaction import StoikaReaction
from stoika.core.thermo_model import ThermoModel
from stoika.thermo.calculations import (
    CHARGE_FINDING_PROTON,
    CHARGE_FINDING_VECTOR,
    _charge_balance_refusal,
    _charge_imbalance,
    _membrane_potential_work_kj,
    audit_charge_annotation,
    calculate_dg_prime_o_reaction,
    charge_balance_refusal,
)
from stoika.utils.exceptions import ModelError
from stoika.utils.numerics import BIGM_DG

T_K = 298.15
FARADAY = 96.48533212

#: One pH everywhere, so the proton-bath term is identically zero and every
#: number below is the electrical term and the chemistry, nothing else.
PH = {"c": 7.0, "p": 7.0, "e": 7.0}

#: E. coli's curated arrangement, which is what the placeholder bee compartment
#: file supplies: a real 150 mV across the inner membrane.
PSI = {"c": -150.0, "p": 0.0, "e": 0.0}

#: The arrangement the nine organisms actually run in today: no compartment file
#: matched, so every compartment sits at the engine default.
PSI_UNCURATED = {"c": 0.0, "p": 0.0, "e": 0.0}


def _met(
    met_id: str,
    compartment: str,
    *,
    charge: float | None,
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


def _bee_shaped_transport(charge: float | None = 0.0) -> StoikaReaction:
    """A proton-coupled sugar symport, annotated the way a bee GEM annotates it.

    ``glc_e + h_e -> glc_c + h_c``. Real physiology: one elementary charge
    crosses a 150 mV membrane, worth ``F * 0.150 = 14.47`` kJ/mol. With
    ``charge = 0`` on both species — which is what the model says — it is worth
    nothing, and the reaction is perfectly charge-balanced while saying so.
    """
    return _rxn(
        "GLCptspp_like",
        {
            _met("glc_e", "e", charge=charge if charge is None else 0.0): -1.0,
            _met("h_e", "e", charge=charge, formula="H"): -1.0,
            _met("glc_c", "c", charge=charge if charge is None else 0.0): 1.0,
            _met("h_c", "c", charge=charge, formula="H"): 1.0,
        },
    )


# ---------------------------------------------------------------------------
# the gap itself
# ---------------------------------------------------------------------------
def test_an_all_zero_charge_vector_is_refused_by_nothing() -> None:
    """The bee shape. Σ ν z = 0 exactly, so refusal 5 has nothing to refuse."""
    reaction = _bee_shaped_transport(charge=0.0)
    assert _charge_imbalance(reaction) == pytest.approx(0.0, abs=1e-12)
    with charge_balance_refusal("all"):
        assert _charge_balance_refusal(reaction, PSI) is None
        dgo, _sigma = calculate_dg_prime_o_reaction(reaction, T_K, PH, PSI)
    assert dgo != BIGM_DG, "the widest refusal scope still lets this through"


def test_an_unset_charge_vector_is_refused_by_nothing_either() -> None:
    """The uranium shape: ``charge = None`` on every metabolite.

    ``_charge_imbalance`` returns ``None`` — "the model does not say" — and a
    per-reaction refusal cannot act on that, by design. Both shapes therefore
    arrive at the same place from opposite directions.
    """
    reaction = _bee_shaped_transport(charge=None)
    assert _charge_imbalance(reaction) is None
    with charge_balance_refusal("all"):
        assert _charge_balance_refusal(reaction, PSI) is None


def test_the_curated_membrane_potential_is_inert_on_a_dead_charge_vector() -> None:
    """Curating ψ buys exactly nothing until the charges exist.

    This is the whole reason the gap is expensive rather than cosmetic: the
    repair a reader would reach for — supply ``data/compartment_data/*.json`` —
    changes the number by 0.0.
    """
    dead = _bee_shaped_transport(charge=0.0)
    assert _membrane_potential_work_kj(dead, PSI) == pytest.approx(0.0, abs=1e-12)
    # The same reaction with the proton annotated, which is the only difference.
    alive = _bee_shaped_transport(charge=1.0)
    assert _membrane_potential_work_kj(alive, PSI) == pytest.approx(
        -FARADAY * 0.150, abs=1e-9
    )


def test_a_dead_vector_makes_dg_independent_of_psi_entirely() -> None:
    """A 300 mV swing of the cytosolic potential moves Δ_r G'° by 0.0.

    Measured at survey scale on iSO783 — the only shipped model with a real
    eQuilibrator database and an all-zero charge column — by
    an unpublished measurement script: flipping
    ψ_c from −100 mV to +100 mV moves **0 of its 539** live reactions, max
    |ΔΔ_r G'°| = 0.0 exactly. The control, e_coli_core, moves 10 of 74 by up to
    115.78 kJ/mol.
    """
    reaction = _bee_shaped_transport(charge=0.0)
    lo, _ = calculate_dg_prime_o_reaction(reaction, T_K, PH, {"c": -150.0, "e": 0.0})
    hi, _ = calculate_dg_prime_o_reaction(reaction, T_K, PH, {"c": +150.0, "e": 0.0})
    assert lo == pytest.approx(hi, abs=1e-12)


# ---------------------------------------------------------------------------
# what DOES see it, and what suppresses it
# ---------------------------------------------------------------------------
def _dead_vector_model(psi: dict[str, float]) -> ThermoModel:
    model = ThermoModel(id_or_model="dead_charge_vector_probe")
    mets = [
        _met("glc_e", "e", charge=0.0),
        _met("h_e", "e", charge=0.0, formula="H"),
        _met("glc_c", "c", charge=0.0),
        _met("h_c", "c", charge=0.0, formula="H"),
    ]
    model.add_metabolites(mets)
    reaction = StoikaReaction("GLCptspp_like", "GLCptspp_like")
    reaction.add_metabolites({mets[0]: -1.0, mets[1]: -1.0, mets[2]: 1.0, mets[3]: 1.0})
    model.add_reactions([reaction])
    model.compartment_potential_mv.update(psi)
    return model


def test_the_model_level_audit_sees_what_the_per_reaction_refusal_cannot() -> None:
    """``audit_charge_annotation`` is the check that exists for this."""
    model = _dead_vector_model({"c": -150.0, "e": 0.0})
    report = audit_charge_annotation(
        model.metabolites, model.reactions, model.compartment_potential_mv
    )
    assert not report["ok"]
    codes = {f["code"] for f in report["findings"]}
    assert CHARGE_FINDING_VECTOR in codes
    assert CHARGE_FINDING_PROTON in codes
    assert report["n_charge_informative"] == 0


def test_a_missing_compartment_file_leaves_the_gate_unarmed() -> None:
    """No ψ difference, no membrane term, nothing for the gate to be about.

    ``audit_charge_annotation`` is gated on ``_spans_a_potential_difference``.
    With no compartment file every ψ is 0.0 mV, no pair spans a difference, and
    the audit reports **ok** on a column with no information in it at all.

    Read this carefully, because it is deliberate and it is also a hole: the
    dead charge column and the unresolved compartment file (F3 and F2) mask each
    other, and this gate covers only F3. What stops the nine organisms in this
    exact arrangement is the FBA-as-TFBA gate, which refuses them for carrying
    no thermodynamic database at all. Measured 2026-08-09 (``--arm audit``):
    under engine defaults the audit returns ``ok = True`` on all nine; with a ψ
    difference supplied it returns both findings on all nine.
    """
    model = _dead_vector_model(PSI_UNCURATED)
    report = audit_charge_annotation(
        model.metabolites, model.reactions, model.compartment_potential_mv
    )
    assert report["ok"]
    assert report["findings"] == []
    # The evidence is all present; only the verdict is withheld.
    assert report["n_charge_informative"] == 0
    assert report["n_protons_uninformative"] == 2
    assert report["n_potential_spanning_pairs"] == 0
    # And the gate itself does not raise here.
    model.prepare_thermo_data()
    assert model.charge_annotation_gate["fatal"] is False


# ---------------------------------------------------------------------------
# the gate IS enforced through a build
# ---------------------------------------------------------------------------
def test_the_gate_survives_a_build() -> None:
    """The failure mode this replaces, stated so it cannot come back.

    Before 2026-08-10 the refusal was a keyword on ``prepare_thermo_data``.
    ``ProblemBuilder.build_tfba_problem`` re-runs ``prepare_thermo_data()``
    whenever the model is dirty or carries no thermo data, with no way to thread
    a keyword through, and its ``except`` branch was unconditionally
    non-raising — so a caller who asked for the refusal lost it at the moment it
    would have mattered, and the build completed on a dead charge vector.

    Two changes close that: the declaration lives on the **model**, so the
    argument-free re-prepare sees it, and the builder re-raises this one tagged
    refusal.
    """
    from stoika.optim.problem_builder import ProblemBuilder

    build_model = _dead_vector_model({"c": -150.0, "e": 0.0})
    build_model._thermo_problem_dirty = True
    with pytest.raises(ModelError) as excinfo:
        ProblemBuilder().build_tfba_problem(build_model)
    assert getattr(excinfo.value, "charge_annotation_failure", False)
    assert build_model.charge_annotation_report is not None
    assert not build_model.charge_annotation_report["ok"]


def test_a_declared_model_still_builds_through_the_re_prepare() -> None:
    """The other half: declaring the arm must actually work through a build.

    A declaration that the builder's re-prepare dropped would be worse than no
    declaration at all — the run would fail at an arbitrary later point rather
    than at setup.
    """
    from stoika.optim.problem_builder import ProblemBuilder

    model = _dead_vector_model({"c": -150.0, "e": 0.0})
    model.allow_uninformative_charge_vector = True
    model._thermo_problem_dirty = True
    problem = ProblemBuilder().build_tfba_problem(model)
    assert problem is not None
    assert model.charge_annotation_gate["declared_uninformative_charge_vector"]
    assert model.charge_annotation_gate["raised"] is False


def test_the_gate_has_a_configuration_surface() -> None:
    """Replaces the test that pinned the absence of one.

    A gate reachable only from a keyword on an internal method is a gate that
    every production caller routes around by default. ``ThermoSetupConfig``
    carries the declaration, ``setup_thermo_model`` writes it onto the model
    before anything can prepare, and the record lands in
    ``result.thermo_instance['charge_annotation']`` for the manifest.
    """
    import inspect

    from stoika.model_setup.thermo_setup import ThermoSetupConfig

    assert (
        "strict_charge_annotation"
        in inspect.signature(ThermoModel.prepare_thermo_data).parameters
    )
    assert (
        inspect.signature(ThermoModel.prepare_thermo_data)
        .parameters["strict_charge_annotation"]
        .default
        is None
    ), "the default must be 'run the gate', not 'skip it'"
    config = ThermoSetupConfig()
    assert config.allow_uninformative_charge_vector is False, (
        "the declaration must be opt-IN"
    )
    assert (
        "allow_uninformative_charge_vector"
        in inspect.signature(ThermoSetupConfig.__init__).parameters
    )
