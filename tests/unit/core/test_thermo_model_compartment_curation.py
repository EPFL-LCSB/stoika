# tests/unit/core/test_thermo_model_compartment_curation.py
"""Negative tests for compartment-curation coverage in :mod:`core.thermo_model`.

Defect 1, fixed 2026-08-06. ``data/compartment_data/<organism>.json`` entries
were matched against the model strictly by identifier, with no report when they
matched nothing. A model whose compartments are named ``Cytosol`` /
``Periplasm`` / ``Extra_organism`` (iJN1462 as published) therefore took the
engine defaults -- pH 7.0, I = 0.15 M, potential 0 mV -- for *every*
compartment, so every transport reaction lost its z.F.dPsi term, while the
loader logged only a cheerful "Adding with name ..." for each curated key it
had just registered on a compartment holding no metabolites. The model loaded,
the MILP built and the solver returned a number.

The replacement grades the outcome three ways:

* nothing landed  -> ``ModelError``, in strict and lenient mode alike;
* some landed     -> ERROR naming each gap, fatal only under
  ``strict_compartment_coverage=True``;
* a curated key holds no metabolites -> WARNING (legitimate: ``e_coli.json``
  curates ``p``, and ``e_coli_core`` has no periplasm).

Matching is by case-folded identifier only. The name fallback is gone: curated
names are free text, so a name match would land on some compartments and not
others -- a partly-curated model, which is the very failure being caught.
"""

from __future__ import annotations

from collections import Counter
import logging

import pytest

from stoika.core.thermo_model import (
    DEFAULT_COMPARTMENT_IONIC_STRENGTH_M,
    DEFAULT_COMPARTMENT_PH,
    DEFAULT_COMPARTMENT_POTENTIAL_MV,
    ThermoModel,
)
from stoika.utils.exceptions import ModelError
from tests.helpers.thermoguard import (
    ECOLI_COMPARTMENTS_JSON,
    IJN1462_ANNOTATED_SBML,
    IJN1462_SBML,
    PSEUDOMONAS_COMPARTMENTS_JSON,
    load_core_model,
    load_sbml_as_base_model,
    log_text,
)

# Curated values for the cytosol in data/compartment_data/e_coli.json.
CURATED_CYTOSOL_PH = 7.6
CURATED_CYTOSOL_IONIC_STRENGTH_M = 0.25
CURATED_CYTOSOL_POTENTIAL_MV = -150.0

# Metabolite counts per compartment in the as-published iJN1462.
IJN1462_CYTOSOL_METABOLITES = 1341
IJN1462_PERIPLASM_METABOLITES = 464
IJN1462_EXTRACELLULAR_METABOLITES = 348


# --------------------------------------------------------------------- fixtures
@pytest.fixture
def core_thermo_model() -> ThermoModel:
    """``e_coli_core`` as a ThermoModel, compartments ``c`` / ``e`` untouched."""
    return ThermoModel(id_or_model=load_core_model(), name="core_curated")


@pytest.fixture
def renamed_core_thermo_model() -> ThermoModel:
    """``e_coli_core`` with iJN1462's compartment names -- the reproduction.

    Neither ``Cytosol`` nor ``Extra_organism`` appears in ``e_coli.json``, and
    the case-folded fallback cannot rescue them either, so the curation lands
    on nothing at all.
    """
    return ThermoModel(
        id_or_model=load_core_model({"c": "Cytosol", "e": "Extra_organism"}),
        name="core_renamed",
    )


@pytest.fixture
def upper_cased_core_thermo_model() -> ThermoModel:
    """``e_coli_core`` with compartments ``C`` / ``E`` -- a case-only mismatch."""
    return ThermoModel(
        id_or_model=load_core_model({"c": "C", "e": "E"}), name="core_uppercase"
    )


@pytest.fixture
def partially_uncovered_core_thermo_model() -> ThermoModel:
    """``e_coli_core`` plus one invented compartment holding one metabolite.

    Stands in for the real case this tier exists for: a model carrying a minor
    compartment the organism-level curation file does not describe (iCHO2441's
    single-metabolite ``sv``).
    """
    model = load_core_model()
    model.compartments["zz"] = "invented"
    next(iter(model.metabolites)).compartment = "zz"
    return ThermoModel(id_or_model=model, name="core_partial")






# ------------------------------------------------------- nothing landed at all
def test_curation_that_lands_nowhere_raises_model_error(
    renamed_core_thermo_model: ThermoModel,
) -> None:
    """A curation file matching no occupied compartment must refuse to load.

    Asking for engine defaults is spelled "pass no compartment file"; a file
    that lands nowhere is a configuration error, not a default.
    """
    with pytest.raises(ModelError) as excinfo:
        renamed_core_thermo_model.load_lexicon_and_compartment_data(
            None, str(ECOLI_COMPARTMENTS_JSON)
        )

    msg = str(excinfo.value)
    assert "the curation landed nowhere" in msg
    # Names every uncovered compartment with its metabolite count, so the
    # reader can tell "one minor compartment" from "the whole model".
    held = Counter(met.compartment for met in renamed_core_thermo_model.metabolites)
    assert f"'Cytosol': {held['Cytosol']}" in msg
    assert f"'Extra_organism': {held['Extra_organism']}" in msg
    assert "Curated keys: ['c', 'e', 'p']" in msg  # the keys that missed
    # Tagged as a coverage failure so callers that legitimately tolerate an
    # absent curation file still cannot swallow one that applied to nothing.
    assert getattr(excinfo.value, "compartment_coverage_failure", False) is True


def test_landed_nowhere_error_names_the_lost_electrochemical_term(
    renamed_core_thermo_model: ThermoModel,
) -> None:
    """The message must state the consequence, not just the mismatch.

    The pre-fix warning said "Adding with name Cytosol", which reads like
    success. What the reader needs is that every transport reaction has lost
    its z.F.dPsi term and every compartment is back on the engine defaults.
    """
    with pytest.raises(ModelError) as excinfo:
        renamed_core_thermo_model.load_lexicon_and_compartment_data(
            None, str(ECOLI_COMPARTMENTS_JSON)
        )

    msg = str(excinfo.value)
    assert "z*F*dPsi" in msg
    assert f"pH={DEFAULT_COMPARTMENT_PH}" in msg
    assert f"I={DEFAULT_COMPARTMENT_IONIC_STRENGTH_M} M" in msg
    assert f"potential={DEFAULT_COMPARTMENT_POTENTIAL_MV} mV" in msg






# ----------------------------------------------------- case-only mismatch tier
def test_case_only_mismatch_is_remapped_and_the_curation_applies(
    upper_cased_core_thermo_model: ThermoModel,
) -> None:
    """``c`` -> ``C`` is unambiguous, so it is resolved rather than refused.

    The narrowness is the point: an exact case-folded identifier match with
    exactly one candidate. Anything looser reintroduces the partial-curation
    failure this whole guard exists to prevent.
    """
    upper_cased_core_thermo_model.load_lexicon_and_compartment_data(
        None, str(ECOLI_COMPARTMENTS_JSON)
    )

    assert upper_cased_core_thermo_model.compartment_ph["C"] == CURATED_CYTOSOL_PH
    assert (
        upper_cased_core_thermo_model.compartment_ionic_strength["C"]
        == CURATED_CYTOSOL_IONIC_STRENGTH_M
    )
    # Derived from the remapped membranePot block, so this also proves the
    # inner keys of ``membranePot`` were translated, not only the outer ones.
    assert (
        upper_cased_core_thermo_model.compartment_potential_mv["C"]
        == CURATED_CYTOSOL_POTENTIAL_MV
    )
    coverage = upper_cased_core_thermo_model.compartment_curation_coverage
    assert coverage is not None
    assert coverage["uncovered"] == {}


def test_case_remap_is_announced_at_warning(
    upper_cased_core_thermo_model: ThermoModel, caplog: pytest.LogCaptureFixture
) -> None:
    """A silent remap would be a second way to be quietly mis-configured."""
    caplog.set_level(logging.DEBUG, logger="stoika")

    upper_cased_core_thermo_model.load_lexicon_and_compartment_data(
        None, str(ECOLI_COMPARTMENTS_JSON)
    )

    warnings_text = log_text(caplog, logging.WARNING)
    assert "re-mapped onto the model by an" in warnings_text
    assert "case-insensitive identifier match" in warnings_text
    # The translation itself is reported, not just the fact that one happened.
    assert "'c': 'C'" in warnings_text
    assert "'e': 'E'" in warnings_text


# ---------------------------------------------------------- partial-miss tier
def test_partial_miss_is_reported_at_error_and_the_run_continues(
    partially_uncovered_core_thermo_model: ThermoModel,
    caplog: pytest.LogCaptureFixture,
) -> None:
    """One uncovered compartment: loud, named, counted -- but not fatal."""
    caplog.set_level(logging.DEBUG, logger="stoika")

    partially_uncovered_core_thermo_model.load_lexicon_and_compartment_data(
        None, str(ECOLI_COMPARTMENTS_JSON)
    )

    errors_text = log_text(caplog, logging.ERROR)
    assert "does not cover every" in errors_text
    assert "'zz': 1" in errors_text
    assert "strict_compartment_coverage=False" in errors_text
    # The compartments that *did* match still carry their curated conditions.
    assert (
        partially_uncovered_core_thermo_model.compartment_ph["c"]
        == CURATED_CYTOSOL_PH
    )


def test_partial_miss_coverage_report_is_left_on_the_model(
    partially_uncovered_core_thermo_model: ThermoModel,
) -> None:
    """The gap survives as machine-readable state, not only as a log line.

    A log line is overwritten by the next run; ``compartment_curation_coverage``
    is what a workflow can assert on.
    """
    partially_uncovered_core_thermo_model.load_lexicon_and_compartment_data(
        None, str(ECOLI_COMPARTMENTS_JSON)
    )

    coverage = partially_uncovered_core_thermo_model.compartment_curation_coverage
    assert coverage is not None
    assert coverage["uncovered"] == {"zz": 1}
    assert coverage["covered"] == ["c", "e"]
    assert coverage["curated_keys"] == ["c", "e", "p"]
    assert coverage["filepath"] == str(ECOLI_COMPARTMENTS_JSON)


def test_strict_compartment_coverage_makes_a_partial_miss_fatal(
    partially_uncovered_core_thermo_model: ThermoModel,
) -> None:
    """Callers that cannot tolerate any gap get to say so."""
    with pytest.raises(ModelError) as excinfo:
        partially_uncovered_core_thermo_model.load_lexicon_and_compartment_data(
            None,
            str(ECOLI_COMPARTMENTS_JSON),
            strict_compartment_coverage=True,
        )

    msg = str(excinfo.value)
    assert "strict_compartment_coverage=True, so this is fatal" in msg
    assert "'zz': 1" in msg
    assert getattr(excinfo.value, "compartment_coverage_failure", False) is True


# ------------------------------------------------------ curated-but-empty tier
def test_curated_but_empty_compartment_warns_and_does_not_raise(
    core_thermo_model: ThermoModel, caplog: pytest.LogCaptureFixture
) -> None:
    """``e_coli.json`` curates ``p``; ``e_coli_core`` has no periplasm.

    One organism file serving several models of that organism is normal, so
    this tier must stay a warning. Promoting it would break every core-model
    run for no gain -- an entry on an empty compartment constrains nothing.
    """
    caplog.set_level(logging.DEBUG, logger="stoika")

    core_thermo_model.load_lexicon_and_compartment_data(
        None, str(ECOLI_COMPARTMENTS_JSON)
    )

    coverage = core_thermo_model.compartment_curation_coverage
    assert coverage is not None
    assert coverage["curated_but_empty"] == ["p"]
    assert coverage["covered"] == ["c", "e"]
    assert coverage["uncovered"] == {}
    assert "hold no metabolites" in log_text(caplog, logging.WARNING)
    # Explicitly *not* escalated: the partial-miss diagnostic must be absent.
    assert "does not cover every" not in log_text(caplog, logging.ERROR)


# ------------------------------------------------ no curation file at all (F2)
#
# The three tiers above all presuppose a file. The fourth route to pH 7.0 /
# 0 mV is passing no file, and until 2026-08-09 it was the silent one: nothing
# logged, nothing recorded, every membrane term identically zero. It is the
# route all nine of the no-thermo runs of another workflow took (seven honeybee gut models,
# two uranium toy models), and it travels with finding F1 because a config that
# omits `thermo_data:` almost always omits `compartment_data:` too.
def test_no_curation_file_at_all_warns_and_names_every_compartment(
    core_thermo_model: ThermoModel, caplog: pytest.LogCaptureFixture
) -> None:
    """No file is not the same as a file that covers everything.

    The warning has to carry the ids and their metabolite counts, because
    "some compartment is uncurated" is not actionable and "'c': 51, 'e': 21 are
    uncurated" is.
    """
    caplog.set_level(logging.DEBUG, logger="stoika")

    record = core_thermo_model.report_uncurated_compartment_conditions()

    warnings_text = log_text(caplog, logging.WARNING)
    assert "NO COMPARTMENT CURATION FILE" in warnings_text
    # Names the ids and their metabolite counts.
    assert "'c':" in warnings_text
    assert "'e':" in warnings_text
    # Names the consequence in the terms that matter, not as "defaults used".
    # Wording changed 2026-08-18: the claim is now made ONLY when the potentials
    # were checked and found uniform, which is this fixture's case. Previously
    # it was asserted unconditionally, and on iML1515 -- reloaded from a curated
    # checkpoint with psi(c) = -150 mV and 304 non-zero transport terms -- it
    # was simply false.
    assert "identically zero" in warnings_text.lower()
    assert record["uniform_potential"] is True
    assert record["provenance_state"] == "uncurated_uniform_default"
    assert record["electrochemical_term_identically_zero"] is True
    # Names the file that would fix it.
    assert "data/compartment_data/<organism>.json" in warnings_text
    # And leaves the same thing as machine-readable state.
    assert record is not None
    assert record["filepath"] is None
    assert record["covered"] == []
    assert set(record["uncovered"]) == {"c", "e"}
    assert record["defaults_in_force"] == {
        "pH": DEFAULT_COMPARTMENT_PH,
        "ionic_strength_M": DEFAULT_COMPARTMENT_IONIC_STRENGTH_M,
        "potential_mV": DEFAULT_COMPARTMENT_POTENTIAL_MV,
    }


def test_a_loaded_curation_file_does_not_trigger_the_no_file_warning(
    core_thermo_model: ThermoModel, caplog: pytest.LogCaptureFixture
) -> None:
    """The two reports must not double up.

    ``_evaluate_compartment_coverage`` already grades a file that loaded; a
    second warning saying "no file" on top of it would be false and would train
    the reader to ignore both.
    """
    core_thermo_model.load_lexicon_and_compartment_data(
        None, str(ECOLI_COMPARTMENTS_JSON)
    )
    caplog.clear()
    caplog.set_level(logging.DEBUG, logger="stoika")

    record = core_thermo_model.report_uncurated_compartment_conditions()

    assert "NO COMPARTMENT CURATION FILE" not in log_text(caplog, logging.WARNING)
    assert record is core_thermo_model.compartment_curation_coverage
    assert record["covered"] == ["c", "e"]


def test_a_single_compartment_model_is_reported_at_info_not_warning(
    caplog: pytest.LogCaptureFixture,
) -> None:
    """With one compartment there is no membrane, so there is nothing to lose.

    Worth pinning: warning here would be crying wolf on every toy model, and a
    warning that fires when nothing is wrong is how the F2 report would get
    filtered out again.
    """
    model = load_core_model()
    for met in model.metabolites:
        met.compartment = "c"
    model.compartments = {"c": "cytosol"}
    thermo_model = ThermoModel(id_or_model=model, name="single_compartment")
    caplog.set_level(logging.DEBUG, logger="stoika")

    record = thermo_model.report_uncurated_compartment_conditions()

    assert "NO COMPARTMENT CURATION FILE" not in log_text(caplog, logging.WARNING)
    assert "no membrane to cross" in log_text(caplog, logging.INFO)
    assert set(record["uncovered"]) == {"c"}
