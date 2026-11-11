# tests/unit/core/test_compartment_condition_provenance.py
"""What "no curation file was loaded" does and does not prove.

THE INCIDENT
------------
The Arm-A/Arm-B pilot logged, on every run:

    NO COMPARTMENT CURATION FILE was loaded for model 'iML1515' ... the
    electrochemical term F*sum(nu*z*psi) is IDENTICALLY ZERO on every transport
    reaction

Both halves were misleading. The flag it fires on
(`compartment_curation_coverage is None`) says the file was not read IN THAT
PROCESS — a model reloaded from a checkpoint arrives that way however
thoroughly curated the artifact is. And the "identically zero" clause was
asserted rather than checked: the function computed `uniform_psi` and used it
only to append a hedge.

Measured on iML1515: psi(c) = -150 mV was present, and 304 of 833 transport
reactions carried a non-zero electrochemical term, while the warning claimed
the opposite. It cost a full provenance audit to establish that nothing was
wrong.

So these tests pin the distinction the old wording could not express:
inherited-curated is not uncurated, and the strong claim is made only when it
has been verified.
"""

from __future__ import annotations

import logging

import pytest


class _Met:
    def __init__(self, mid, compartment):
        self.id, self.compartment = mid, compartment


def _model(potentials, ph=None, ionic=None):
    """A ThermoModel stub carrying only what the audit reads."""
    from stoika.core.thermo_model import ThermoModel

    m = ThermoModel.__new__(ThermoModel)
    m.id = "toy"
    m.compartment_curation_coverage = None          # not read in THIS process
    m.compartment_potential_mv = dict(potentials)
    m.compartment_ph = dict(ph or {c: 7.0 for c in potentials})
    m.compartment_ionic_strength = dict(ionic or {c: 0.25 for c in potentials})
    m.compartment_conditions_report = None
    m.metabolites = [_Met(f"m_{c}", c) for c in potentials]
    return m


def _audit(model):
    from stoika.core.thermo_model import ThermoModel

    return ThermoModel.report_uncurated_compartment_conditions(model)


# ── the distinction the incident turned on ────────────────────────────────

def test_non_uniform_potentials_are_INHERITED_CURATED_not_uncurated(caplog):
    """The iML1515 case: no file read in-process, but psi(c) = -150 mV."""
    m = _model({"c": -150.0, "p": 0.0, "e": 0.0},
               ph={"c": 7.6, "p": 7.0, "e": 7.0})
    with caplog.at_level(logging.INFO):
        rec = _audit(m)

    assert rec["provenance_state"] == "inherited_curated"
    assert rec["electrochemical_term_identically_zero"] is False
    assert rec["uniform_potential"] is False

    text = caplog.text
    assert "IDENTICALLY ZERO" not in text, (
        "the false claim that cost a provenance audit")
    assert "NOT zero" in text or "inherited" in text
    # And it must not be logged at WARNING, which is what made it look urgent.
    assert not [r for r in caplog.records if r.levelno >= logging.WARNING]


def test_uniform_potentials_DO_warn_and_the_strong_claim_is_then_earned(caplog):
    m = _model({"c": 0.0, "p": 0.0, "e": 0.0})
    with caplog.at_level(logging.INFO):
        rec = _audit(m)

    assert rec["provenance_state"] == "uncurated_uniform_default"
    assert rec["electrochemical_term_identically_zero"] is True
    assert [r for r in caplog.records if r.levelno >= logging.WARNING]
    assert "IS identically zero" in caplog.text


def test_the_resolved_potentials_are_recorded_not_just_described():
    """A future reader must not have to rerun the audit to see the values."""
    m = _model({"c": -150.0, "p": 0.0, "e": 0.0})
    rec = _audit(m)
    assert rec["resolved_potential_mV"] == {"c": -150.0, "p": 0.0, "e": 0.0}


def test_a_single_compartment_model_is_not_a_curation_failure(caplog):
    m = _model({"c": 0.0})
    with caplog.at_level(logging.INFO):
        _audit(m)
    assert not [r for r in caplog.records if r.levelno >= logging.WARNING], (
        "with one compartment there is no membrane to cross")


def test_one_differing_compartment_is_enough_to_be_non_uniform():
    m = _model({"c": 0.0, "p": 0.0, "e": -1e-9})
    rec = _audit(m)
    assert rec["uniform_potential"] is False


def test_gibbs_rows_are_not_evidence_of_curation():
    """A model can carry thousands of Gibbs rows with every potential at zero.

    The audit must key on the POTENTIALS, never on the presence of thermo rows —
    that inference is what makes an uncurated model look fine.
    """
    import inspect

    from stoika.core.thermo_model import ThermoModel

    src = inspect.getsource(ThermoModel.report_uncurated_compartment_conditions)
    for forbidden in ("GIBBS", "dG_prime_o_r", "is_thermo_calculated"):
        assert forbidden not in src, (
            f"the audit reads {forbidden}; curation must be judged from the "
            f"compartment conditions, not from thermo-row presence")
