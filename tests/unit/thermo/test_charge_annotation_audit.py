"""The charge-annotation audit, and the v2 compartment-data contract.

Both halves exist because the same class of defect was invisible twice: a
compartment file whose difference matrix could not close, and a model whose
charges carried no information. Neither failed anything — they produced
plausible numbers. These tests pin the two properties that make them
detectable.
"""

from __future__ import annotations

import itertools
import json
from pathlib import Path
from typing import Any

import pytest

from stoika.core.metabolite import StoikaMetabolite
from stoika.core.reaction import StoikaReaction
from stoika.core.thermo_model import ThermoModel
from stoika.thermo.calculations import (
    CHARGE_FINDING_PROTON,
    CHARGE_FINDING_VECTOR,
    audit_charge_annotation,
)
from stoika.utils.exceptions import ModelError

COMPARTMENT_DATA_DIR = (
    Path(__file__).resolve().parents[2] / "data" / "compartment_data"
)


# ---------------------------------------------------------------------------
# the audit
# ---------------------------------------------------------------------------
def _model(
    charges: dict[str, int | None],
    compartments: dict[str, str],
    potentials: dict[str, float],
) -> ThermoModel:
    """A minimal ThermoModel: one reaction over every metabolite given."""
    model = ThermoModel(id_or_model="charge_audit_probe")
    mets = []
    for met_id, charge in charges.items():
        met = StoikaMetabolite(
            id_=met_id, name=met_id, compartment=compartments[met_id]
        )
        met.charge = charge
        mets.append(met)
    model.add_metabolites(mets)
    rxn = StoikaReaction(id_="probe", name="probe")
    rxn.add_metabolites({met: (-1 if i % 2 == 0 else 1) for i, met in enumerate(mets)})
    model.add_reactions([rxn])
    model.compartment_potential_mv.update(potentials)
    return model


def _audit(model: ThermoModel) -> dict[str, Any]:
    return audit_charge_annotation(
        model.metabolites, model.reactions, model.compartment_potential_mv
    )


def test_uncharged_single_compartment_model_is_not_a_defect() -> None:
    """A model that crosses no membrane never reads ``charge``.

    This is the gate. Without it the audit fires on every single-compartment
    test fixture in the suite, which would make it noise rather than a signal.
    """
    model = _model(
        charges={"atp_c": None, "adp_c": None, "h2o_c": 0},
        compartments={"atp_c": "c", "adp_c": "c", "h2o_c": "c"},
        potentials={"c": -150.0, "e": 0.0},
    )
    report = _audit(model)
    assert report["ok"]
    assert report["n_potential_spanning_pairs"] == 0


def test_no_finding_when_the_spanned_compartments_share_a_potential() -> None:
    """Crossing a compartment boundary is not enough; the ψ must differ."""
    model = _model(
        charges={"h_c": 0, "h_e": 0},
        compartments={"h_c": "c", "h_e": "e"},
        potentials={"c": 0.0, "e": 0.0},
    )
    report = _audit(model)
    assert report["ok"]
    # The proton is still recorded as uninformative — visible, just not fatal.
    assert report["n_protons_uninformative"] == 2


def test_all_zero_charges_across_a_membrane_is_a_finding() -> None:
    """The iSO783 shape: every metabolite at zero, a real ψ across the membrane."""
    model = _model(
        charges={"h_c": 0, "h_e": 0, "glc_c": 0},
        compartments={"h_c": "c", "h_e": "e", "glc_c": "c"},
        potentials={"c": -100.0, "e": 0.0},
    )
    report = _audit(model)
    codes = {f["code"] for f in report["findings"]}
    assert codes == {CHARGE_FINDING_PROTON, CHARGE_FINDING_VECTOR}
    assert report["n_charge_informative"] == 0


def test_a_zero_proton_is_a_finding_even_when_the_rest_is_annotated() -> None:
    """The Recon3D shape: 3510 real charges, and the proton still at zero."""
    model = _model(
        charges={"h_c": 0, "h_e": 0, "atp_c": -4, "adp_c": -3},
        compartments={"h_c": "c", "h_e": "e", "atp_c": "c", "adp_c": "c"},
        potentials={"c": -30.0, "e": 0.0},
    )
    report = _audit(model)
    codes = {f["code"] for f in report["findings"]}
    assert codes == {CHARGE_FINDING_PROTON}
    assert report["n_charge_informative"] == 2
    assert report["n_protons_uninformative"] == 2


def test_a_correctly_annotated_proton_passes() -> None:
    model = _model(
        charges={"h_c": 1, "h_e": 1, "atp_c": -4},
        compartments={"h_c": "c", "h_e": "e", "atp_c": "c"},
        potentials={"c": -150.0, "e": 0.0},
    )
    report = _audit(model)
    assert report["ok"]
    assert report["n_protons"] == 2
    assert report["n_protons_uninformative"] == 0


def test_zero_charge_on_a_genuinely_uncharged_metabolite_is_not_a_finding() -> None:
    """``z = 0`` is a legitimate value; only an uninformative *column* is not."""
    model = _model(
        charges={"h2o_c": 0, "h2o_e": 0, "o2_c": 0, "atp_c": -4},
        compartments={"h2o_c": "c", "h2o_e": "e", "o2_c": "c", "atp_c": "c"},
        potentials={"c": -150.0, "e": 0.0},
    )
    report = _audit(model)
    assert report["ok"]
    assert report["n_charge_zero"] == 3


# ---------------------------------------------------------------------------
# how prepare_thermo_data reacts
# ---------------------------------------------------------------------------
def _recon3d_shaped() -> ThermoModel:
    """Protons at zero, the rest of the column informative."""
    return _model(
        charges={"h_c": 0, "h_e": 0, "atp_c": -4, "adp_c": -3},
        compartments={"h_c": "c", "h_e": "e", "atp_c": "c", "adp_c": "c"},
        potentials={"c": -30.0, "e": 0.0},
    )


def _iso783_shaped() -> ThermoModel:
    """The whole column at zero."""
    return _model(
        charges={"h_c": 0, "h_e": 0, "glc_c": 0},
        compartments={"h_c": "c", "h_e": "e", "glc_c": "c"},
        potentials={"c": -100.0, "e": 0.0},
    )


def test_a_zero_proton_is_repaired_not_refused() -> None:
    """The Recon3D response: repair, record, continue — and do not raise."""
    model = _recon3d_shaped()
    model.prepare_thermo_data()
    assert {m.charge for m in model.metabolites if m.id.startswith("h_")} == {1.0}
    assert model.charge_annotation_report["ok"]
    repair = model.charge_annotation_repair
    assert repair is not None
    assert {r["id"] for r in repair["repaired_metabolites"]} == {"h_c", "h_e"}
    assert all(r["charge_before"] == 0.0 for r in repair["repaired_metabolites"])


def test_the_proton_repair_survives_strict_mode() -> None:
    """``strict`` is about findings that REMAIN, not about the defect itself."""
    model = _recon3d_shaped()
    model.prepare_thermo_data(strict_charge_annotation=True)
    assert model.charge_annotation_report["ok"]


def test_re_preparing_does_not_erase_the_repair_record() -> None:
    """``ProblemBuilder`` re-prepares on ``_thermo_problem_dirty``.

    The second pass finds the protons already at +1 and audits clean. If it
    cleared the record, the only evidence that the model's charges were changed
    would disappear at the first rebuild.
    """
    model = _recon3d_shaped()
    model.prepare_thermo_data()
    first = model.charge_annotation_repair
    assert first is not None
    model.prepare_thermo_data()
    assert model.charge_annotation_report["ok"]
    assert model.charge_annotation_repair is first


def test_a_dead_charge_vector_does_not_repair_the_proton() -> None:
    """Repairing one species inside an unannotated column manufactures imbalance.

    Measured on iSO783: 49 of its 132 potential-spanning reactions lose charge
    balance and take the identity-matched fallback with one charge right and
    711 still unknown. So the vector finding suppresses the proton repair.

    Asserted on the DECLARED arm, because since 2026-08-10 the undeclared one
    raises before there is anything to look at. The claim under test is
    unchanged: no repair is made.
    """
    model = _iso783_shaped()
    model.allow_uninformative_charge_vector = True
    model.prepare_thermo_data()
    assert {m.charge for m in model.metabolites if m.id.startswith("h_")} == {0}
    assert model.charge_annotation_repair is None
    codes = {f["code"] for f in model.charge_annotation_report["findings"]}
    assert CHARGE_FINDING_VECTOR in codes


def test_a_dead_charge_vector_raises_by_default() -> None:
    """The gate, in one line. Replaces the test that pinned the opposite.

    Until 2026-08-10 this shape loaded, logged at ERROR and continued, on the
    argument that iSO783 must remain usable. It still is -- see the declaration
    tests below -- but the log line did not survive into any artefact, so a
    result produced with every ``F*Sum(nu z psi)`` at exactly 0.0 was
    indistinguishable afterwards from one with real electrochemistry.
    """
    model = _iso783_shaped()
    with pytest.raises(ModelError) as excinfo:
        model.prepare_thermo_data()
    assert getattr(excinfo.value, "charge_annotation_failure", False)
    # The message has to carry all three things a reader acts on.
    text = str(excinfo.value)
    assert CHARGE_FINDING_VECTOR in text, "what is wrong"
    assert "identically" in text, "what it costs"
    assert "F*Sum_i(nu_i z_i psi_c(i))" in text, "what it costs, named"
    assert "allow_uninformative_charge_vector" in text, "how to opt in"
    # The report and the verdict are on the model even though the call raised.
    assert model.charge_annotation_report is not None
    assert not model.charge_annotation_report["ok"]
    assert model.charge_annotation_gate["raised"] is True
    assert model.charge_annotation_gate["declared_uninformative_charge_vector"] is False


def test_a_proton_that_is_not_plus_one_is_fatal() -> None:
    """``z(H+) != +1`` is decisive, and it is classified as such.

    It is not a threshold question: ``z(H+) = +1`` is what makes a species the
    proton. It nonetheless costs no model its load on its own, because
    :meth:`_check_charge_annotation` repairs it first and only then decides --
    measured on Recon3D, 9/9 protons at 0, repaired, audits clean, 0 of 3777
    potential-spanning reactions lose balance and 12 gain it.

    The finding therefore reaches the refusal exactly when the repair could not
    run, i.e. when the column underneath it is dead too, which is the shape
    below.
    """
    from stoika.thermo.calculations import CHARGE_FATAL_FINDINGS

    assert CHARGE_FINDING_PROTON in CHARGE_FATAL_FINDINGS
    model = _iso783_shaped()
    with pytest.raises(ModelError) as excinfo:
        model.prepare_thermo_data()
    assert CHARGE_FINDING_PROTON in str(excinfo.value)
    assert set(model.charge_annotation_gate["fatal_codes"]) == {
        CHARGE_FINDING_PROTON,
        CHARGE_FINDING_VECTOR,
    }


def test_a_repairable_proton_still_does_not_raise() -> None:
    """The Recon3D regression guard for the line above.

    If this ever fails, the gate has started charging a model for a defect it
    repairs, and Recon3D -- a surveyed model -- stops loading.
    """
    model = _recon3d_shaped()
    model.prepare_thermo_data()
    assert model.charge_annotation_report["ok"]
    assert model.charge_annotation_gate["fatal_codes"] == []


def test_strict_charge_annotation_true_refuses_a_dead_charge_vector() -> None:
    """``strict=True`` still refuses, and now it also overrides a declaration."""
    model = _iso783_shaped()
    with pytest.raises(ModelError) as excinfo:
        model.prepare_thermo_data(strict_charge_annotation=True)
    assert getattr(excinfo.value, "charge_annotation_failure", False)
    assert CHARGE_FINDING_VECTOR in str(excinfo.value)
    # The report is on the model even though the call raised.
    assert model.charge_annotation_report is not None
    assert not model.charge_annotation_report["ok"]

    declared_but_strict = _iso783_shaped()
    declared_but_strict.allow_uninformative_charge_vector = True
    with pytest.raises(ModelError):
        declared_but_strict.prepare_thermo_data(strict_charge_annotation=True)


# ---------------------------------------------------------------------------
# the declaration
# ---------------------------------------------------------------------------
def test_the_declaration_loads_the_model_and_is_recorded() -> None:
    """iSO783 must still be usable. It is -- deliberately, and on the record."""
    model = _iso783_shaped()
    model.allow_uninformative_charge_vector = True
    model.prepare_thermo_data()
    gate = model.charge_annotation_gate
    assert gate["declared_uninformative_charge_vector"] is True
    assert gate["declared_via"] == "model.allow_uninformative_charge_vector"
    assert gate["raised"] is False
    assert gate["fatal"] is True, (
        "declaring the arm does not make the finding go away; it records that "
        "somebody accepted it"
    )


def test_a_per_call_declaration_works_and_names_itself() -> None:
    model = _iso783_shaped()
    model.prepare_thermo_data(strict_charge_annotation=False)
    gate = model.charge_annotation_gate
    assert gate["declared_uninformative_charge_vector"] is True
    assert "strict_charge_annotation=False" in gate["declared_via"]


def test_the_environment_can_declare_it_for_a_spawned_worker(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A ContextVar does not cross a spawn boundary; an env var does.

    Same reasoning, and the same precedent, as
    ``STOIKA_CHARGE_BALANCE_REFUSAL``.
    """
    from stoika.core.thermo_model import UNINFORMATIVE_CHARGE_ENV

    monkeypatch.setenv(UNINFORMATIVE_CHARGE_ENV, "1")
    model = _iso783_shaped()
    model.prepare_thermo_data()
    assert model.charge_annotation_gate["declared_uninformative_charge_vector"]
    assert UNINFORMATIVE_CHARGE_ENV in model.charge_annotation_gate["declared_via"]


def test_an_unrecognised_environment_value_does_not_declare(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A gate that a typo can open is not a gate."""
    from stoika.core.thermo_model import UNINFORMATIVE_CHARGE_ENV

    monkeypatch.setenv(UNINFORMATIVE_CHARGE_ENV, "ture")
    model = _iso783_shaped()
    with pytest.raises(ModelError):
        model.prepare_thermo_data()


def test_the_declaration_survives_copy() -> None:
    """A copy that dropped it would raise on the copy's first re-prepare."""
    model = _iso783_shaped()
    model.allow_uninformative_charge_vector = True
    model.prepare_thermo_data()
    duplicate = model.copy()
    assert duplicate.allow_uninformative_charge_vector is True
    assert duplicate.charge_annotation_gate is not None
    duplicate.prepare_thermo_data()  # must not raise



# ---------------------------------------------------------------------------
# where the gate must NOT bind
# ---------------------------------------------------------------------------
def test_a_single_compartment_model_does_not_raise() -> None:
    """No membrane crossed, so there is no membrane term to lose.

    Without this scoping the gate would fire on every single-compartment
    fixture in the suite, which is how a gate becomes noise and then becomes
    something people route around.
    """
    model = _model(
        charges={"atp_c": 0, "adp_c": 0, "h2o_c": 0},
        compartments={"atp_c": "c", "adp_c": "c", "h2o_c": "c"},
        potentials={"c": -150.0, "e": 0.0},
    )
    model.prepare_thermo_data()
    assert model.charge_annotation_gate["fatal"] is False
    assert model.charge_annotation_gate["n_potential_spanning_pairs"] == 0


def test_a_model_whose_compartments_share_one_potential_does_not_raise() -> None:
    """Crossing a boundary is not enough; ψ must differ for z to reach Δ_r G'°.

    This is the arrangement all seven honeybee GEMs ship in today -- their
    ``C_c``/``C_p``/``C_e`` compartments match no curation file, so every ψ is
    0.0 mV. They are refused one gate earlier, by
    ``assert_thermodynamic_instance``, for carrying no thermodynamic database at
    all; this gate binds on them the moment a compartment file resolves.
    """
    model = _model(
        charges={"h_c": 0, "h_e": 0, "glc_c": 0},
        compartments={"h_c": "c", "h_e": "e", "glc_c": "c"},
        potentials={"c": 0.0, "e": 0.0},
    )
    model.prepare_thermo_data()
    assert model.charge_annotation_gate["fatal"] is False


def test_a_partially_annotated_column_warns_and_does_not_raise() -> None:
    """The decided answer for partial annotation: WARN, never refuse.

    Measured 2026-08-10, non-zero-charge fraction over every model in the
    repository: yeast9 0.4166, Recon3D 0.6015, iJN1462 0.6821, iJO1366 0.6848,
    iML1515 0.6899, e_coli_core 0.7778 -- against iSO783 and both uranium toys
    at exactly 0.0000. **Nothing between 0 and 0.4166 has ever been observed**,
    so a fractional threshold would sit in an interval no model occupies, and
    the honest predicate is the exact one: zero informative charges.

    What is left over is the model below -- charges present, protons right, and
    yet no reaction able to produce a non-zero ``F Sum(nu z psi)`` because the
    charge that is annotated never crosses. No model in this repository is in
    that state, so there is nothing to calibrate a refusal against and it warns.
    """
    from stoika.thermo.calculations import CHARGE_FINDING_MEMBRANE_DEAD

    # atp_c/adp_c carry real charges but stay in the cytosol; the only species
    # crossing c/e is water, which is genuinely uncharged.
    model = ThermoModel(id_or_model="partial_charge_probe")
    mets = []
    for met_id, comp, charge in (
        ("h2o_c", "c", 0),
        ("h2o_e", "e", 0),
        ("atp_c", "c", -4),
        ("adp_c", "c", -3),
        ("h_c", "c", 1),
    ):
        met = StoikaMetabolite(id_=met_id, name=met_id, compartment=comp)
        met.charge = charge
        mets.append(met)
    model.add_metabolites(mets)
    transport = StoikaReaction(id_="H2Ot", name="H2Ot")
    transport.add_metabolites({mets[0]: 1.0, mets[1]: -1.0})
    internal = StoikaReaction(id_="ATPH", name="ATPH")
    internal.add_metabolites({mets[2]: -1.0, mets[3]: 1.0, mets[4]: 1.0})
    model.add_reactions([transport, internal])
    model.compartment_potential_mv.update({"c": -150.0, "e": 0.0})

    model.prepare_thermo_data()

    report = model.charge_annotation_report
    assert report["n_charge_informative"] == 3
    assert report["n_reactions_with_membrane_term"] == 0
    codes = {f["code"] for f in report["findings"]}
    assert codes == {CHARGE_FINDING_MEMBRANE_DEAD}
    assert model.charge_annotation_gate["fatal"] is False
    assert model.charge_annotation_gate["warning_codes"] == [
        CHARGE_FINDING_MEMBRANE_DEAD
    ]
    # ...and strict=True is the setting that makes even this fatal.
    strict = model.copy()
    strict._thermo_data_loaded = False
    with pytest.raises(ModelError):
        strict.prepare_thermo_data(strict_charge_annotation=True)


def test_a_live_membrane_term_emits_no_warning() -> None:
    """The control for the test above: one charged species crossing is enough."""
    model = ThermoModel(id_or_model="live_membrane_probe")
    mets = []
    for met_id, comp, charge in (
        ("h_c", "c", 1),
        ("h_e", "e", 1),
        ("glc_c", "c", 0),
        ("glc_e", "e", 0),
    ):
        met = StoikaMetabolite(id_=met_id, name=met_id, compartment=comp)
        met.charge = charge
        mets.append(met)
    model.add_metabolites(mets)
    symport = StoikaReaction(id_="GLCt2pp", name="GLCt2pp")
    symport.add_metabolites(
        {mets[1]: -1.0, mets[3]: -1.0, mets[0]: 1.0, mets[2]: 1.0}
    )
    model.add_reactions([symport])
    model.compartment_potential_mv.update({"c": -150.0, "e": 0.0})
    model.prepare_thermo_data()
    assert model.charge_annotation_report["ok"]
    assert model.charge_annotation_report["n_reactions_with_membrane_term"] == 1


def test_report_is_none_before_the_audit_has_run() -> None:
    """``None`` means "not audited", which is not the same as "clean"."""
    model = ThermoModel(id_or_model="never_prepared")
    assert model.charge_annotation_report is None
    assert model.charge_annotation_repair is None
    # And the gate's verdict likewise: "the gate never ran" is a different
    # claim from "the gate passed", and a manifest has to be able to say which.
    assert model.charge_annotation_gate is None
    assert model.allow_uninformative_charge_vector is False


# ---------------------------------------------------------------------------
# the v2 compartment-data contract
# ---------------------------------------------------------------------------
def _compartment_files() -> list[Path]:
    return sorted(COMPARTMENT_DATA_DIR.glob("*.json"))


@pytest.mark.parametrize("path", _compartment_files(), ids=lambda p: p.stem)
def test_membrane_potentials_are_antisymmetric(path: Path) -> None:
    raw = json.loads(path.read_text(encoding="utf-8"))
    for a, b in itertools.permutations(raw, 2):
        m_ab = (raw[a].get("membranePot") or {}).get(b)
        m_ba = (raw[b].get("membranePot") or {}).get(a)
        if m_ab is None or m_ba is None:
            continue
        assert float(m_ab) + float(m_ba) == pytest.approx(0.0, abs=1e-9), (
            f"{path.name}: membranePot[{a}][{b}] and membranePot[{b}][{a}] "
            f"are not opposites"
        )


@pytest.mark.parametrize("path", _compartment_files(), ids=lambda p: p.stem)
def test_declared_potentials_reproduce_the_difference_matrix(path: Path) -> None:
    """The v2 contract, checked only on files that have adopted it.

    A file that declares an absolute ``potential`` promises that
    ``membranePot`` is exactly its difference matrix — which forces triangle
    closure, since differences of a scalar field always close. Files still on
    the v1 differences-only schema are skipped rather than asserted against,
    so this test starts guarding a file the moment it is repaired.
    """
    raw = json.loads(path.read_text(encoding="utf-8"))
    psi = {c: d["potential"] for c, d in raw.items() if "potential" in d}
    if not psi:
        pytest.skip(f"{path.name} is still on the v1 differences-only schema")
    assert set(psi) == set(raw), (
        f"{path.name}: some compartments declare 'potential' and some do not; "
        f"the fixed-point pass would then run on a partly-pinned matrix"
    )
    for a, data in raw.items():
        for b, declared in (data.get("membranePot") or {}).items():
            assert float(declared) == pytest.approx(psi[a] - psi[b], abs=1e-9), (
                f"{path.name}: membranePot[{a}][{b}] = {declared} but "
                f"potential[{a}] - potential[{b}] = {psi[a] - psi[b]}"
            )


@pytest.mark.parametrize("stem", ["human", "cho", "yeast"])
def test_v2_files_close_every_triangle(stem: str) -> None:
    """Antisymmetry is necessary and nowhere near sufficient.

    All three defective files satisfied antisymmetry perfectly. What they
    failed is triangle closure — 150 ordered triples on human, 120 on CHO —
    and that is the property that decides whether any assignment of absolute
    potentials can reproduce the matrix at all.
    """
    raw = json.loads((COMPARTMENT_DATA_DIR / f"{stem}.json").read_text("utf-8"))
    for a, b, c in itertools.permutations(raw, 3):
        total = (
            raw[a]["membranePot"][b]
            + raw[b]["membranePot"][c]
            + raw[c]["membranePot"][a]
        )
        assert total == pytest.approx(0.0, abs=1e-9), f"{stem}.json: {a}->{b}->{c}"


def test_cho_matrix_is_negative_to_the_cytosol() -> None:
    """The 2026-08-09 CHO repair, stated as assertions.

    The previous revision resolved to psi_m = +5 mV — a POSITIVE
    mitochondrial matrix, which reverses every proton pump in the
    CHO medium-design organism. Anchored on iCHO2291's ATPS4m; see
    docs/compartment_data_sources.md.
    """
    raw = json.loads((COMPARTMENT_DATA_DIR / "cho.json").read_text("utf-8"))
    psi = {c: d["potential"] for c, d in raw.items()}
    assert psi["e"] == 0.0
    assert psi["c"] - psi["e"] == pytest.approx(-30.0)
    assert psi["m"] - psi["c"] == pytest.approx(-155.0)
    assert psi["n"] - psi["c"] == pytest.approx(-15.0)
    # Deliberately lumen-positive, and unchanged by the repair.
    assert psi["l"] - psi["c"] == pytest.approx(+19.0)
    assert psi["x"] - psi["c"] == pytest.approx(+12.0)
    # Same numbers as human.json, which covers the same compartments minus 'i'.
    human = json.loads((COMPARTMENT_DATA_DIR / "human.json").read_text("utf-8"))
    for comp in raw:
        assert psi[comp] == pytest.approx(human[comp]["potential"]), (
            f"cho.json and human.json disagree on psi_{comp}; both are mammalian "
            f"and the CHO section of the docs sources human's values from CHO's"
        )


def test_human_matrix_closes_and_the_matrix_is_negative_to_the_cytosol() -> None:
    """The two facts the 2026-08-09 repair turns on, stated as assertions.

    Closure is the mechanical half. The matrix sign is the literature half:
    Recon3D's ``ATPS4mi`` is forward-only, so a matrix positive to the cytosol
    makes ATP synthesis endergonic.
    """
    raw = json.loads((COMPARTMENT_DATA_DIR / "human.json").read_text("utf-8"))
    psi = {c: d["potential"] for c, d in raw.items()}
    for a, b, c in itertools.permutations(raw, 3):
        total = (
            raw[a]["membranePot"][b]
            + raw[b]["membranePot"][c]
            + raw[c]["membranePot"][a]
        )
        assert total == pytest.approx(0.0, abs=1e-9)
    assert psi["e"] == 0.0
    assert psi["c"] - psi["e"] == pytest.approx(-30.0)
    assert psi["m"] - psi["c"] == pytest.approx(-155.0)
    assert psi["n"] - psi["c"] == pytest.approx(-15.0)
    # Deliberately lumen-positive and deliberately untouched; see
    # docs/compartment_data_sources.md.
    assert psi["l"] - psi["c"] == pytest.approx(+19.0)
    assert psi["x"] - psi["c"] == pytest.approx(+12.0)
