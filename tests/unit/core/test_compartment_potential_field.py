"""The ``membranePot`` table must define ONE consistent potential field.

Defect found 2026-09-09 while auditing why a published iJO1366 thermodynamic
case proved optimal at zero growth.

``membranePot[src][dest]`` states a difference, ``V_src - V_dest``. A table of
differences pins absolute potentials only if the differences agree: every cycle
has to close. The previous resolver relaxed towards agreement and OVERWROTE on
conflict, so a contradictory table never failed -- it settled on whichever value
happened to be written last, which depended on dictionary order. Two builds of
the same file resolved to -300 mV and +300 mV.

The consequence was silent and total. A contradictory table collapses to a
UNIFORM potential, which makes the electrical work term F.sum(nu_i z_i psi_i)
identically zero on every charge-balanced reaction in the model. No missing-data
path is taken, because a curation file *was* supplied and did load. Measured on
iJO1366: transplanting only the contradictory ``membranePot`` block into an
otherwise good package took the biomass optimum from 0.9865144469530 to exactly
zero.

pyTFA reads the same field with the OPPOSITE sign convention and never needs the
table to agree with itself, because it uses each entry pairwise per reaction and
never derives absolute potentials. So a table can serve pyTFA and still be
unusable here, which is exactly what the ETFL-distributed file turned out to be.
"""

from __future__ import annotations

import json

import pytest

from stoika.core.thermo_model import ThermoModel
from stoika.utils.exceptions import (
    CompartmentPotentialError,
    ThermodynamicDataError,
)


class _Model:
    """Just enough of a ThermoModel for the resolver under test."""

    def __init__(self, compartments, potentials=None):
        self.compartments = dict(compartments)
        self.compartment_potential_mv = dict(
            potentials or {c: 0.0 for c in compartments}
        )

    resolve = ThermoModel._resolve_compartment_potentials
    _potential_reference_compartment = (
        ThermoModel._potential_reference_compartment)
    POTENTIAL_REFERENCE_COMPARTMENT_ID = (
        ThermoModel.POTENTIAL_REFERENCE_COMPARTMENT_ID)
    POTENTIAL_AGREEMENT_TOLERANCE_MV = (
        ThermoModel.POTENTIAL_AGREEMENT_TOLERANCE_MV)


COMPARTMENTS = {"c": "cytosol", "p": "periplasm", "e": "extracellular"}

#: This repository's own curation, written in this package's convention.
#: V_c - V_p = -150, so the cytosol sits 150 mV below the periplasm.
CONSISTENT = {
    "c": {"membranePot": {"c": 0, "p": -150, "e": -150}},
    "p": {"membranePot": {"c": 150, "p": 0, "e": 0}},
    "e": {"membranePot": {"c": 150, "p": 0, "e": 0}},
}

#: The ETFL-distributed table. Self-consistent for pyTFA's pairwise use, but it
#: writes unspecified pairs as 0, so read as a field it asserts BOTH
#: V_c - V_p = 150 and (via e) V_c = V_e = V_p. Those cannot both hold.
CONTRADICTORY = {
    "e": {"membranePot": {"e": 0, "p": 0, "c": 0}},
    "p": {"membranePot": {"e": 0, "p": 0, "c": -150}},
    "c": {"membranePot": {"e": 0, "p": 150, "c": 0}},
}


def _resolve(data, compartments=COMPARTMENTS, potentials=None):
    m = _Model(compartments, potentials)
    m.resolve(data)
    return m.compartment_potential_mv


# --- the good file still resolves, and to the same physics ---------------

def test_a_consistent_table_resolves_to_the_physiological_field():
    psi = _resolve(CONSISTENT)
    assert psi == {"c": -150.0, "p": 0.0, "e": 0.0}


def test_resolution_does_not_depend_on_key_order():
    """The old resolver's answer depended on dict iteration order."""
    import itertools
    seen = set()
    for order in itertools.permutations(CONSISTENT):
        reordered = {k: CONSISTENT[k] for k in order}
        seen.add(tuple(sorted(_resolve(reordered).items())))
    assert len(seen) == 1, f"order-dependent results: {seen}"


def test_placeholder_zeros_are_not_mistaken_for_known_potentials():
    """Every compartment arrives pre-initialised to 0.0 mV. Treating those
    placeholders as facts makes every non-zero difference look like a
    contradiction, which is a way to fail on a perfectly good file."""
    psi = _resolve(CONSISTENT, potentials={"c": 0.0, "p": 0.0, "e": 0.0})
    assert psi["c"] == -150.0


def test_an_explicit_potential_anchors_the_field():
    data = {**CONSISTENT, "e": {**CONSISTENT["e"], "potential": 20.0}}
    psi = _resolve(data, potentials={"c": 0.0, "p": 0.0, "e": 20.0})
    assert psi == {"c": -130.0, "p": 20.0, "e": 20.0}


# --- the contradictory file is refused, not silently flattened -----------

def test_a_contradictory_table_raises_instead_of_resolving():
    with pytest.raises(CompartmentPotentialError) as exc:
        _resolve(CONTRADICTORY)
    msg = str(exc.value)
    assert "does not define one consistent potential field" in msg
    assert "150" in msg


def test_the_contradiction_message_names_the_offending_entry():
    """A message that does not say which entries disagree cannot be acted on."""
    with pytest.raises(CompartmentPotentialError) as exc:
        _resolve(CONTRADICTORY)
    msg = str(exc.value)
    assert "membranePot['c']['p']" in msg or "membranePot['p']['c']" in msg
    assert "unspecified pairs are written as 0" in msg


def test_an_antisymmetry_violation_is_caught_before_the_walk():
    broken = {
        "c": {"membranePot": {"p": -150}},
        "p": {"membranePot": {"c": -150}},   # should be +150
        "e": {"membranePot": {}},
    }
    with pytest.raises(CompartmentPotentialError, match="not antisymmetric"):
        _resolve(broken)


def test_a_uniform_field_from_non_zero_differences_is_refused():
    """The specific catastrophe: the electrical term dies model-wide."""
    with pytest.raises(CompartmentPotentialError):
        _resolve(CONTRADICTORY)


def test_a_genuinely_uniform_table_is_accepted():
    """All-zero differences are a real statement, not a failure."""
    flat = {c: {"membranePot": {d: 0 for d in COMPARTMENTS}} for c in COMPARTMENTS}
    assert _resolve(flat) == {"c": 0.0, "p": 0.0, "e": 0.0}


# --- the error must reach the caller ------------------------------------

def test_the_error_is_a_thermodynamic_data_error():
    """Callers that catch ThermodynamicDataError must see this one too."""
    assert issubclass(CompartmentPotentialError, ThermodynamicDataError)


def test_the_error_is_tagged_to_propagate_past_lenient_file_handling():
    """`model_setup.thermo_setup._load_compartment_data` downgrades file
    failures to warnings. A table that loaded fine and then described
    impossible physics must not be downgraded with them -- that is precisely
    how iJN1462 came to run at 0 mV while reporting a successful load."""
    assert CompartmentPotentialError.compartment_potential_failure is True
    err = CompartmentPotentialError("x")
    assert getattr(err, "compartment_potential_failure", False) is True


# --- unreachable compartments are reported, not silently defaulted ------

def test_a_disconnected_compartment_is_warned_about(caplog):
    data = {
        "c": {"membranePot": {"e": -150}},
        "e": {"membranePot": {"c": 150}},
        "p": {"membranePot": {}},          # connected to nothing
    }
    with caplog.at_level("WARNING"):
        psi = _resolve(data)
    assert psi["c"] == -150.0
    assert any("not connected to any known potential" in r.message
               for r in caplog.records)
