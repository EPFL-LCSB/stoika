# tests/unit/model_setup/test_thermo_setup_load_outcomes.py
"""Negative tests for the ``*_loaded`` flags in :mod:`model_setup.thermo_setup`.

Defect 2, fixed 2026-08-06. ``ThermoSetupResult.lexicon_loaded`` and
``.compartment_data_loaded`` were assigned *after* the load from
``Path(...).exists()``, so they answered "is there a file on disk?" rather than
"did the load do anything?". A curation file that was present but unreadable
reported ``compartment_data_loaded=True``. Worse, the two loads shared one
``try`` block, so a compartment failure jumped past the lexicon entirely -- and
still reported ``lexicon_loaded=True``, again from the path.

The replacement makes each load independent and each flag report its own
outcome, and adds the count that turns "the file loaded" into "the file did
something": ``lexicon_annotations_applied``. A lexicon that parses but matches
no metabolite is reported at ERROR, because every metabolite then falls through
to the identity fallbacks and any that fail those get the ``BIGM_DG`` sentinel.

Discriminating cases, i.e. the ones that would have passed before the fix:

* a file that **exists but does not parse** -- the flag must read ``False``
  (``Path.exists()`` said ``True``);
* a compartment failure that must leave the lexicon **still loaded**;
* a lexicon that loaded and matched nothing -- previously uncounted and
  unreported.

The "absent file" cases are kept for completeness but are marked below as the
weak ones: ``Path.exists()`` also returned ``False`` for those.
"""

from __future__ import annotations

import logging

import pytest

from stoika.model_setup.thermo_setup import (
    ThermoSetupConfig,
    ThermoSetupResult,
    setup_thermo_model,
)
from tests.helpers.thermoguard import (
    CORE_LEXICON_CSV,
    ECOLI_COMPARTMENTS_JSON,
    REPO_ROOT,
    UNMATCHED_LEXICON_CSV,
    load_core_model,
    log_text,
)

ABSENT_COMPARTMENT_FILE = REPO_ROOT / "data/compartment_data/does_not_exist.json"
# e_coli_core carries 72 metabolites; models/e_coli/e_coli_core/lexicon.csv names 68.
CORE_METABOLITES = 72
CORE_LEXICON_MATCHES = 68


def _metabolites_the_lexicon_rewrote(thermo_model) -> list[str]:
    """Ids of metabolites whose ``seed.compound`` the lexicon actually replaced.

    Counting metabolites that merely *carry* a ``seed.compound`` proves nothing
    here: ``e_coli_core.json`` ships one for all 72 of them, so that count is 72
    whether the lexicon matched everything or nothing. The loader moves any
    pre-existing value to ``original_seed.compound`` before writing its own, so
    that key is the signature of a metabolite the lexicon touched -- which is
    also why ``lexicon_annotations_applied`` had to exist at all.
    """
    return sorted(
        met.id
        for met in thermo_model.metabolites
        if "original_seed.compound" in (met.annotation or {})
    )


def _setup(model_suffix: str, **config_kwargs) -> ThermoSetupResult:
    """Run the setup helper on a fresh ``e_coli_core``.

    ``allow_fba_as_tfba=True`` throughout: these tests are about the lexicon
    and compartment flags, so the thermodynamic database is deliberately out of
    the picture, and declaring the arm keeps defect 3's ERROR out of
    ``result.warnings`` where it would blur the assertions below. Defect 3 has
    its own file.
    """
    config_kwargs.setdefault("allow_fba_as_tfba", True)
    return setup_thermo_model(
        load_core_model(),
        ThermoSetupConfig(**config_kwargs),
        model_name_suffix=model_suffix,
    )


@pytest.fixture(scope="module")
def result_with_unreadable_compartment_file(tmp_path_factory) -> ThermoSetupResult:
    """Setup against a compartment file that exists and is not JSON.

    Module-scoped: three tests read this one result rather than each rebuilding
    a model. Nothing here mutates it.
    """
    broken = tmp_path_factory.mktemp("thermoguard") / "malformed_compartments.json"
    broken.write_text('{"c": {"pH": 7.6}', encoding="utf-8")  # unterminated
    assert broken.is_file()  # the whole point: the path does exist
    return _setup(
        "unreadable_comp",
        compartment_data_filepath=broken,
        lexicon_filepath=CORE_LEXICON_CSV,
    )


@pytest.fixture(scope="module")
def result_with_absent_compartment_file() -> ThermoSetupResult:
    """Setup against a compartment file that is not there at all."""
    assert not ABSENT_COMPARTMENT_FILE.exists()
    return _setup(
        "absent_comp",
        compartment_data_filepath=ABSENT_COMPARTMENT_FILE,
        lexicon_filepath=CORE_LEXICON_CSV,
    )


@pytest.fixture(scope="module")
def result_with_unmatched_lexicon() -> ThermoSetupResult:
    """Setup against a lexicon that parses and names nothing in the model."""
    return _setup(
        "unmatched_lex",
        compartment_data_filepath=ECOLI_COMPARTMENTS_JSON,
        lexicon_filepath=UNMATCHED_LEXICON_CSV,
    )


# ------------------------------------------- the flag reports an outcome, not a stat()
def test_compartment_flag_is_false_for_a_file_that_exists_but_will_not_parse(
    result_with_unreadable_compartment_file: ThermoSetupResult,
) -> None:
    """The discriminating case for defect 2.

    The path exists, so the old ``Path(...).exists()`` assignment reported
    ``True`` for a curation that never reached the model. Nothing was applied,
    so the flag has to say ``False`` and the coverage report has to stay
    ``None`` -- there is no coverage to report when the file never parsed.
    """
    result = result_with_unreadable_compartment_file

    assert result.compartment_data_loaded is False
    assert result.compartment_coverage is None
    assert result.thermo_model.compartment_curation_coverage is None
    # Recorded, not merely returned: the failure survives into the summary a
    # workflow writes to its manifest.
    assert result.summary()["compartment_data_loaded"] is False
    assert any("Error loading compartment data" in w for w in result.warnings)


def test_lexicon_flag_is_false_for_a_file_that_exists_but_will_not_parse(
    tmp_path,
) -> None:
    """The same discrimination on the lexicon side.

    An empty file exists and ``pandas`` refuses it, so the load raises inside
    the helper. ``lexicon_loaded`` must follow the load, not the ``stat()``.
    """
    empty = tmp_path / "empty_lexicon.csv"
    empty.write_text("", encoding="utf-8")
    assert empty.is_file()

    result = _setup(
        "empty_lex",
        compartment_data_filepath=ECOLI_COMPARTMENTS_JSON,
        lexicon_filepath=empty,
    )

    assert result.lexicon_loaded is False
    # None, not 0: no lexicon was successfully read, which is a different
    # statement from "a lexicon was read and matched nothing".
    assert result.lexicon_annotations_applied is None
    assert any("Error loading lexicon data" in w for w in result.warnings)


def test_compartment_flag_is_false_when_no_file_is_there(
    result_with_absent_compartment_file: ThermoSetupResult,
) -> None:
    """The original check. Weak on its own -- ``Path.exists()`` also said
    ``False`` here -- so it is kept only to pin the absent-file branch, and the
    two tests above carry the regression protection.
    """
    result = result_with_absent_compartment_file

    assert result.compartment_data_loaded is False
    assert result.compartment_coverage is None


# ---------------------------------------------- the two loads are independent
def test_a_compartment_failure_no_longer_suppresses_the_lexicon(
    result_with_absent_compartment_file: ThermoSetupResult,
) -> None:
    """Both loads used to sit in one ``try``; the first failure skipped the second.

    Asserting ``lexicon_loaded is True`` alone would not prove the lexicon ran,
    because the flag itself used to be a path check. The count is what proves
    it: the lexicon replaced the ``seed.compound`` on 68 metabolites, and each
    of those carries the ``original_seed.compound`` it displaced.
    """
    result = result_with_absent_compartment_file

    assert result.compartment_data_loaded is False
    assert result.lexicon_loaded is True
    assert result.lexicon_annotations_applied == CORE_LEXICON_MATCHES

    # And the annotations really are on the metabolites, not only in a counter.
    assert len(_metabolites_the_lexicon_rewrote(result.thermo_model)) == (
        CORE_LEXICON_MATCHES
    )


def test_an_unreadable_compartment_file_also_leaves_the_lexicon_loaded(
    result_with_unreadable_compartment_file: ThermoSetupResult,
) -> None:
    """The independence holds for a parse failure, not just an absent file."""
    result = result_with_unreadable_compartment_file

    assert result.compartment_data_loaded is False
    assert result.lexicon_loaded is True
    assert result.lexicon_annotations_applied == CORE_LEXICON_MATCHES


# ------------------------------------------------ a lexicon that matched nothing
def test_a_lexicon_that_matches_no_metabolite_is_reported_at_error(
    caplog: pytest.LogCaptureFixture,
) -> None:
    """Loaded is not the same as applied, and only the count can tell them apart.

    The file parses, so ``lexicon_loaded`` is legitimately ``True``. What is
    wrong is that it wrote nothing: every metabolite then falls through to the
    identity fallbacks, and any that fail those get the ``BIGM_DG`` sentinel --
    a model with no dG at all, which used to be silent.
    """
    caplog.set_level(logging.DEBUG, logger="stoika")

    result = _setup(
        "unmatched_lex_logged",
        compartment_data_filepath=ECOLI_COMPARTMENTS_JSON,
        lexicon_filepath=UNMATCHED_LEXICON_CSV,
    )

    assert result.lexicon_loaded is True
    assert result.lexicon_annotations_applied == 0

    errors_text = log_text(caplog, logging.ERROR)
    assert f"matched 0 of {CORE_METABOLITES} metabolites" in errors_text
    assert "BIGM_DG" in errors_text
    assert any("matched 0 of" in w for w in result.warnings)


def test_the_unmatched_lexicon_rewrote_no_metabolite(
    result_with_unmatched_lexicon: ThermoSetupResult,
) -> None:
    """The counter is not lying: the lexicon replaced nothing.

    Without this the ``== 0`` assertion above could pass on a counter wired to
    a constant. It also shows why the counter was needed: all 72 metabolites
    still carry a ``seed.compound`` from ``e_coli_core.json``, so any check
    phrased as "does the model have SEED ids?" reads the same here as after a
    lexicon that matched everything.
    """
    result = result_with_unmatched_lexicon

    assert _metabolites_the_lexicon_rewrote(result.thermo_model) == []
    carrying_a_seed_id = [
        met
        for met in result.thermo_model.metabolites
        if (met.annotation or {}).get("seed.compound")
    ]
    assert len(carrying_a_seed_id) == CORE_METABOLITES


def test_a_lexicon_that_does_match_is_not_reported_at_error(
    caplog: pytest.LogCaptureFixture,
) -> None:
    """The control arm, so the ERROR above cannot be unconditional.

    The real ``e_coli_core`` lexicon over the real ``e_coli_core`` is the
    configuration these tests exist to protect; it must stay quiet.
    """
    caplog.set_level(logging.DEBUG, logger="stoika")

    result = _setup(
        "matched_lex",
        compartment_data_filepath=ECOLI_COMPARTMENTS_JSON,
        lexicon_filepath=CORE_LEXICON_CSV,
    )

    assert result.lexicon_loaded is True
    assert result.lexicon_annotations_applied == CORE_LEXICON_MATCHES
    assert result.compartment_data_loaded is True
    assert "matched 0 of" not in log_text(caplog, logging.ERROR)
