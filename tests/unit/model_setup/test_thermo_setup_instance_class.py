# tests/unit/model_setup/test_thermo_setup_instance_class.py
"""Negative tests for the instance-class guard in :mod:`model_setup.thermo_setup`.

Defect 3, fixed 2026-08-06. A ``thermo_data_filepath`` that failed to load was
downgraded to a warning and the caller got back a ``ThermoModel`` carrying no
dG data. That object is not an FBA model and not a TFBA model: the problem
builder still emits an ``LC_<met>`` variable per metabolite and a directionality
binary pair per reaction, and gates only the ``DGSTD`` / ``GIBBS`` /
``TD_FEAS`` rows on ``is_thermo_calculated``. So the caller who asked for
thermodynamics received an MILP with the whole log-concentration layer and zero
thermodynamic constraints -- same LP optimum as FBA, a different matrix, and no
sign that anything had gone wrong.

Finding F1, fixed 2026-08-09, closed the remaining half of it. The 2026-08-06
guard graded three outcomes and raised on only one of them:

* data loaded                      -> ``"tfba"``, INFO;
* a file was requested and failed  -> ``ThermodynamicDataError``, unless
  ``allow_fba_as_tfba=True`` declares the degraded instance acceptable;
* no file was requested at all     -> ``"fba_as_tfba"``, ERROR **and continue**.

That third line was the F1 hole, and this file's
``test_no_thermo_file_at_all_is_reported_but_not_raised`` **asserted it**: it
pinned "the caller never asked, so refusing would be wrong". Its reasoning was
sound for a library call and wrong for a run. An ERROR that does not stop
anything produced nine models' worth of shipped results that are plain FBA
labelled TFBA (seven honeybee gut models, two uranium toy models: measured
2026-08-09 at 0 GIBBS rows, 0 DGSTD columns, every compartment pH 7.0 /
psi 0 mV). The test has therefore been INVERTED, not weakened -- see
``test_no_thermo_file_at_all_raises`` below, which is the same configuration
with the opposite expectation.

The grading now keys on the **outcome** rather than on the configuration: how
many non-exchange reactions ended up carrying ``is_thermo_calculated``, which is
exactly what ``problem_builder`` gates ``GIBBS``/``TD_FEAS`` on. That closes a
fourth route the old grading could not see -- a database that loads cleanly and
resolves to no reaction at all.

``instance_class`` and ``thermo_data_requested`` together are what tell the
cases apart afterwards, which is why every test below asserts on both.
"""

from __future__ import annotations

import logging

import pytest

from stoika.model_setup.thermo_setup import (
    ThermoSetupConfig,
    ThermoSetupResult,
    setup_thermo_model,
)
from stoika.utils.exceptions import ThermodynamicDataError
from tests.helpers.thermoguard import (
    CORE_THERMO_DB_JSON,
    ECOLI_COMPARTMENTS_JSON,
    REPO_ROOT,
    load_core_model,
    log_text,
)

ABSENT_THERMO_DB = REPO_ROOT / "data/equilibrator_thermo/does_not_exist.json"

# data/equilibrator_thermo/ is gitignored, so the positive control skips rather than fails when the
# curated database has not been built.
requires_core_thermo_db = pytest.mark.skipif(
    not CORE_THERMO_DB_JSON.is_file(),
    reason=(
        f"{CORE_THERMO_DB_JSON} is absent; data/equilibrator_thermo/ is "
        "gitignored and regenerable"
    ),
)


def _setup(model_suffix: str, **config_kwargs) -> ThermoSetupResult:
    """Run the setup helper on a fresh ``e_coli_core``."""
    config_kwargs.setdefault("compartment_data_filepath", ECOLI_COMPARTMENTS_JSON)
    return setup_thermo_model(
        load_core_model(),
        ThermoSetupConfig(**config_kwargs),
        model_name_suffix=model_suffix,
    )


@pytest.fixture(scope="module")
def declared_degraded_result() -> ThermoSetupResult:
    """A requested-and-failed load, with the degraded instance declared."""
    return _setup(
        "declared_degraded",
        thermo_data_filepath=ABSENT_THERMO_DB,
        allow_fba_as_tfba=True,
    )


@pytest.fixture(scope="module")
def no_file_requested_result() -> ThermoSetupResult:
    """No thermodynamic file was ever named, and the arm is declared.

    Undeclared, this configuration now raises -- that is F1. The declaration is
    what makes the object obtainable for the comparisons below.
    """
    return _setup("no_thermo_file", allow_fba_as_tfba=True)


# --------------------------------------------- a file was requested and failed
def test_a_requested_but_missing_thermo_database_raises() -> None:
    """Asking for thermodynamics and not getting them must not be a warning.

    The message has to carry both halves: that the requested file did not
    load, and what the resulting object actually is -- otherwise the reader
    reaches for "well, it fell back to FBA", which is exactly the wrong
    conclusion.
    """
    assert not ABSENT_THERMO_DB.exists()

    with pytest.raises(ThermodynamicDataError) as excinfo:
        _setup("missing_thermo", thermo_data_filepath=ABSENT_THERMO_DB)

    msg = str(excinfo.value)
    assert "did NOT load" in msg
    assert str(ABSENT_THERMO_DB) in msg  # names the file it could not read
    assert "not an FBA model either" in msg
    assert "0 GIBBS rows" in msg
    # The escape hatch is advertised in the message, so the reader does not
    # have to find it in the source.
    assert "allow_fba_as_tfba" in msg


def test_allow_fba_as_tfba_preserves_the_declared_control_arm(
    declared_degraded_result: ThermoSetupResult,
) -> None:
    """The degraded instance stays reachable -- it just has to be asked for.

    ``thermo_data_requested`` is what separates this from the "no file named"
    case below; both report ``instance_class == "fba_as_tfba"``, and only the
    pair distinguishes "I asked and did not get it" from "I never asked".
    """
    result = declared_degraded_result

    assert result.instance_class == "fba_as_tfba"
    assert result.thermo_data_requested is True
    assert result.thermo_data_loaded is False
    # Declared, not silent: the caller opted into a degraded instance, so the
    # reason is still recorded on the result for the manifest to pick up.
    assert any("did NOT load" in w for w in result.warnings)
    assert result.summary()["instance_class"] == "fba_as_tfba"


def test_the_declared_arm_really_carries_no_thermodynamic_data(
    declared_degraded_result: ThermoSetupResult,
) -> None:
    """``instance_class`` is not a label pasted onto a model that loaded fine.

    Without this the string assertions above would pass on a constant.
    """
    thermo_model = declared_degraded_result.thermo_model

    assert thermo_model._thermo_data_loaded is False
    # Not one reaction can contribute a GIBBS / TD_FEAS row, which is what
    # ``problem_builder`` gates on.
    assert not any(
        rxn.thermo.get("is_thermo_calculated", False) for rxn in thermo_model.reactions
    )


# ------------------------------------------------- no file was requested at all
def test_no_thermo_file_at_all_raises() -> None:
    """THIS TEST WAS INVERTED on 2026-08-09, and that is the point of it.

    It used to be ``test_no_thermo_file_at_all_is_reported_but_not_raised`` and
    asserted that this exact configuration does NOT raise, on the reasoning
    that "the caller never asked, so refusing would be wrong". That reasoning
    encoded finding F1: an ERROR that stops nothing is a log line, and log
    lines are what nine models' worth of shipped FBA results were labelled TFBA
    behind. A run that will emit zero GIBBS rows must stop.

    The message has to carry four things, because each answers a question the
    reader would otherwise have to answer by reading source: what is missing,
    what the object actually is, which file would supply it, and how to say
    "yes, I meant it".
    """
    with pytest.raises(ThermodynamicDataError) as excinfo:
        _setup("no_thermo_file_raises")

    msg = str(excinfo.value)
    assert "No thermodynamic database was named" in msg
    assert "0 GIBBS rows" in msg
    assert "data/equilibrator_thermo/<model>.json" in msg
    assert "allow_fba_as_tfba: true" in msg


def test_declaring_the_arm_makes_the_refusal_a_recorded_decision(
    caplog: pytest.LogCaptureFixture,
) -> None:
    """The refusal is a prompt to declare the arm, so declaring it must pass.

    A gate with no door is a gate people route around.
    """
    caplog.set_level(logging.DEBUG, logger="stoika")

    result = _setup("declared_no_thermo_file", allow_fba_as_tfba=True)

    assert result.instance_class == "fba_as_tfba"
    assert result.thermo_data_requested is False
    assert "DECLARED via allow_fba_as_tfba=True" in log_text(caplog, logging.WARNING)


def test_the_declaration_is_recorded_for_the_manifest(
    caplog: pytest.LogCaptureFixture,
) -> None:
    """Opting in has to leave a trace, or the opt-in is just a quieter hole.

    ``thermo_instance`` is what Step 1 copies into ``manifest.json``; if the
    declaration did not reach it, a saved FBA result would again be
    indistinguishable from a TFBA one after the fact -- which is the actual
    harm F1 caused, not the missing exception.
    """
    result = _setup("declared_recorded", allow_fba_as_tfba=True)

    record = result.thermo_instance
    assert record["instance_class"] == "fba_as_tfba"
    assert record["declared_fba_as_tfba"] is True
    assert record["allow_fba_as_tfba"] is True
    assert record["thermo_data_requested"] is False
    assert record["n_reactions_with_dg"] == 0
    assert record["n_reactions_non_exchange"] > 0
    assert record["thermo_reaction_coverage"] == 0.0
    # It has to survive json.dumps: the checkpoint writer and the manifest
    # writer both serialise it, and an object here would silently become a repr.
    import json

    assert json.loads(json.dumps(record))["instance_class"] == "fba_as_tfba"


def test_the_undeclared_and_declared_arms_build_the_same_object(
    no_file_requested_result: ThermoSetupResult,
    declared_degraded_result: ThermoSetupResult,
) -> None:
    """``allow_fba_as_tfba`` changes the report, never the model.

    Worth pinning: a flag that quietly changed what got built would make the
    control arm incomparable with the arm it is controlling for.
    """
    undeclared = no_file_requested_result.thermo_model
    declared = declared_degraded_result.thermo_model

    assert undeclared._thermo_data_loaded is False
    assert declared._thermo_data_loaded is False
    assert len(undeclared.reactions) == len(declared.reactions)
    assert len(undeclared.metabolites) == len(declared.metabolites)


# ------------------------------------------------------ the positive control
@requires_core_thermo_db
def test_a_thermo_database_that_loads_reports_instance_class_tfba(
    caplog: pytest.LogCaptureFixture,
) -> None:
    """The arm every assertion above is defined against.

    Without it ``instance_class == "fba_as_tfba"`` could be a hard-coded
    string: this is the only test in the file that can ever see ``"tfba"``.
    """
    caplog.set_level(logging.DEBUG, logger="stoika")

    result = _setup("real_thermo_db", thermo_data_filepath=CORE_THERMO_DB_JSON)

    assert result.instance_class == "tfba"
    assert result.thermo_data_requested is True
    assert result.thermo_data_loaded is True
    assert result.thermo_model._thermo_data_loaded is True
    # There are dG rows to build, which is the whole difference between the
    # two instance classes.
    assert any(
        rxn.thermo.get("is_thermo_calculated", False)
        for rxn in result.thermo_model.reactions
    )
    # The whole point of the guard is that this arm is the quiet one.
    assert "would build with ZERO thermodynamic constraints" not in log_text(
        caplog, logging.ERROR
    )
    assert "Instance class: TFBA" in log_text(caplog, logging.INFO)
    # e_coli_core is the best-curated model in the tree, so its coverage must
    # sit far above the low-coverage floor. Without this the floor could be set
    # anywhere and no test would notice. Not pinned to 1.0: the charge-balance
    # refusal legitimately removes the biomass pseudo-reaction, and pinning the
    # exact value here would make this test a tripwire for unrelated work.
    record = result.thermo_instance
    coverage = record["thermo_reaction_coverage"]
    assert coverage is not None and coverage > 0.9, coverage
    assert coverage > record["coverage_floor_fraction"]
    assert record["coverage_below_floor"] is False
    assert record["declared_fba_as_tfba"] is False
    assert record["n_reactions_with_dg"] > 0


@requires_core_thermo_db
def test_a_database_that_loads_and_resolves_to_nothing_also_raises(
    tmp_path,
) -> None:
    """The weaker sibling: a load that succeeds and lands on no compound.

    ``thermo_data_loaded`` is True here, which is exactly why grading on the
    configuration could not catch this. The database is real and parses; its
    metabolite ids simply are not this model's.

    MEASURED, and the reason the gate counts transformed metabolites and not
    only reactions: this arrangement does NOT produce zero GIBBS rows. 0 of 72
    ``e_coli_core`` metabolites transform, and **18 reactions still come out
    with a Delta_r G'o** -- ``H2Ot``, ``NH4t``, ``SUCCt3``, ``O2t`` and the
    other pure translocations, whose metabolite terms cancel identically so
    their value is the compartment frame alone, at sigma = 0 exactly. A gate
    keyed only on "are there GIBBS rows" would have called this a TFBA model,
    and 18 transport directions would have been hard-pinned by the frame with
    no compound data behind them.
    """
    import json

    real = json.loads(CORE_THERMO_DB_JSON.read_text())
    renamed = dict(real)
    # Both the key AND the entry's own ``id`` have to move: the loader stores
    # each entry under ``data.get("id", seed_id)``, so renaming only the outer
    # key changes nothing. (Learned the hard way -- the first version of this
    # test silently built a fully thermodynamic model.)
    renamed["metabolites"] = {
        f"nothing_matches_{key}": {**value, "id": f"nothing_matches_{key}"}
        for key, value in (real.get("metabolites") or {}).items()
    }
    assert renamed["metabolites"], "the fixture database must not be empty"
    unmatchable = tmp_path / "unmatchable_thermo.json"
    unmatchable.write_text(json.dumps(renamed), encoding="utf-8")

    with pytest.raises(ThermodynamicDataError) as excinfo:
        _setup("resolves_to_nothing", thermo_data_filepath=unmatchable)

    msg = str(excinfo.value)
    assert "LOADED, but resolved to nothing" in msg
    assert "0 of 72 metabolites were transformed" in msg
    # The frame-only diagnosis, not a generic "no thermo" line: the reader has
    # to learn that the surviving reactions are *worse* than absent ones.
    assert "sigma = 0 EXACTLY" in msg
    assert "pure translocations" in msg

    # And it is reachable when declared, like the other two routes.
    declared = _setup(
        "resolves_to_nothing_declared",
        thermo_data_filepath=unmatchable,
        allow_fba_as_tfba=True,
    )
    assert declared.thermo_data_loaded is True  # the load really did succeed
    assert declared.instance_class == "fba_as_tfba"  # and it bought nothing
    record = declared.thermo_instance
    assert record["n_metabolites_transformed"] == 0
    # The frame-only survivors, pinned down so a change in their number is a
    # deliberate act rather than a surprise.
    assert record["n_reactions_with_dg"] == 18
    frame_only = [
        rxn.id
        for rxn in declared.thermo_model.reactions
        if rxn.thermo.get("is_thermo_calculated")
    ]
    assert "H2Ot" in frame_only and "NH4t" in frame_only
    assert all(
        rxn.thermo.get("dG_prime_o_r_unc") == 0.0
        for rxn in declared.thermo_model.reactions
        if rxn.thermo.get("is_thermo_calculated")
    ), "frame-only reactions carry sigma = 0 exactly, which is the danger"


# ------------------------------------------------------- the coverage floor
@requires_core_thermo_db
def test_low_coverage_warns_and_never_raises(
    caplog: pytest.LogCaptureFixture,
) -> None:
    """Coverage is graded, not gated -- and the message has to say why.

    There is no measured instance in this repository of a curation that landed
    partially, so the whole interval between "nothing resolved" and the worst
    curated model (Recon3D, 54.1 % on 2026-08-09) is unobserved. A threshold
    inside an unobserved interval is invented, and inventing one that *raises*
    would stop work on evidence nobody has. So: warn, and say in the warning
    what the lowest legitimate observed value is, so the reader can judge.

    Driven by setting the floor rather than by degrading the database: the
    mechanism is what is under test, and a fixture engineered to land in a
    narrow band would be a knife-edge that unrelated work keeps knocking over.
    """
    caplog.set_level(logging.DEBUG, logger="stoika")

    result = _setup(
        "low_coverage",
        thermo_data_filepath=CORE_THERMO_DB_JSON,
        low_thermo_coverage_warn_fraction=0.999,
    )

    assert result.instance_class == "tfba"  # not degraded: this is not a gate
    assert result.thermo_instance["coverage_below_floor"] is True
    warnings_text = log_text(caplog, logging.WARNING)
    assert "below the 100 % floor" in warnings_text
    assert "runs UNCONSTRAINED" in warnings_text
    assert "This is a WARNING, not a refusal" in warnings_text
    # The justification travels with the warning, not only with the source.
    assert "54.1 %" in warnings_text
    assert any("below the" in w for w in result.warnings)


@requires_core_thermo_db
def test_the_shipped_floor_does_not_fire_on_a_curated_model() -> None:
    """The floor has to be unreachable by anything legitimate.

    ``e_coli_core`` at ~98.7 % is the easy end; the binding case is Recon3D at
    54.1 %, measured by an unpublished measurement script. Both sit
    far above the shipped 25 %.
    """
    from stoika.model_setup.thermo_setup import (
        LOW_THERMO_COVERAGE_WARN_FRACTION,
    )

    result = _setup("floor_default", thermo_data_filepath=CORE_THERMO_DB_JSON)

    assert LOW_THERMO_COVERAGE_WARN_FRACTION == 0.25
    assert result.thermo_instance["coverage_floor_fraction"] == 0.25
    assert result.thermo_instance["thermo_reaction_coverage"] > 0.25
    assert result.thermo_instance["coverage_below_floor"] is False
