# src/stoika/model_setup/thermo_setup.py
"""
Thermodynamic model initialization and setup module.

This module handles the creation and configuration of ThermoModel instances
from base metabolic models, including thermodynamic data loading and
compartment condition setup.
"""

import json
import logging
import math
from pathlib import Path
from typing import Any, Dict, Optional, Union

from stoika.core import ThermoModel
from stoika.core.base_metabolic_model import BaseMetabolicModel
from stoika.thermo.units import (
    DEFAULT_MAX_LOG_CONCENTRATION_LN_M,
    DEFAULT_MIN_LOG_CONCENTRATION_LN_M,
)
from stoika.utils.exceptions import ThermodynamicDataError

logger = logging.getLogger(__name__)

# Molarity of pure water. A log-concentration ceiling above this describes a
# solution that cannot exist, so it is worth saying so out loud.
PURE_WATER_MOLARITY: float = 55.5

#: Below this fraction of non-exchange reactions carrying a dG, the setup warns.
#:
#: NOT derived from an observed failure. There is no measured instance in this
#: repository of a curation that landed partially; the whole interval between
#: "nothing resolved" and "the worst curated model" is unobserved, so any
#: threshold inside it would be invented. The floor is therefore placed where
#: nothing legitimate can reach it, and it WARNS -- it never raises.
#:
#: Measured 2026-08-09 by an unpublished measurement script,
#: fraction of NON-EXCHANGE reactions carrying ``is_thermo_calculated``:
#: e_coli_core 0.9867, iJO1366 0.7332, iSO783 0.6955, iJN1462 0.6213,
#: yeast9 0.6090, Recon3D 0.5412. The floor sits 2.2x below the lowest of them.
#: A model under it has lost three quarters of its thermodynamics, which is a
#: curation failure rather than a point on the coverage gradient.
#:
#: Zero is handled elsewhere and differently: zero is not low coverage, it is no
#: thermodynamics, and that RAISES (``assert_thermodynamic_instance``).
LOW_THERMO_COVERAGE_WARN_FRACTION: float = 0.25

#: Where a missing thermodynamic database comes from, quoted in the refusal so
#: the reader does not have to go looking.
THERMO_DB_PROVENANCE = (
    "data/equilibrator_thermo/<model>.json, built by "
    "`stoika-build-thermodb-from-equilibrator`"
)


def describe_thermodynamic_instance(
    thermo_model: ThermoModel,
    *,
    thermo_data_requested: bool | None = None,
    thermo_data_loaded: bool | None = None,
    thermo_data_filepath: Union[str, Path, None] = None,
    allow_fba_as_tfba: bool = False,
    coverage_floor_fraction: float = LOW_THERMO_COVERAGE_WARN_FRACTION,
) -> Dict[str, Any]:
    """Say what kind of optimisation instance a model actually is.

    Graded on the **outcome**, not on the configuration, on two counts:

    ``n_reactions_with_dg``
        non-exchange reactions carrying ``is_thermo_calculated``. That is the
        exact predicate ``problem_builder.py`` gates ``GIBBS``/``TD_FEAS`` on
        (``if not rxn.is_exchange and rxn.thermo.get("is_thermo_calculated")``),
        so zero here means the built MILP contains zero ``GIBBS`` rows and zero
        ``DGSTD`` columns -- whatever the configuration claimed.

    ``n_metabolites_transformed``
        metabolites whose ``transform_path`` is not ``"undefined"``, i.e. that
        actually got a Delta_f G'o out of the database.

    The second count is needed because the first can be non-zero on a database
    that matched **nothing**. Measured on ``e_coli_core`` against a database
    whose ids had all been renamed: 0 of 72 metabolites transformed, and yet 18
    reactions came out ``is_thermo_calculated``, all of them pure
    translocations (``H2Ot``, ``NH4t``, ``SUCCt3``, ...) whose Delta_r G'o is
    the compartment frame alone -- the ``z F psi`` and ``-RT ln10 h pH`` terms,
    which do not depend on the compound data at all -- with ``sigma = 0``
    exactly. A sigma of exactly zero is a hard directional pin no relaxation can
    move (§4.5 of the thermo methods), so an unmatched database does not merely
    buy nothing: it pins 18 transport directions on frame terms alone. An
    instance in that state is graded ``fba_as_tfba``.

    Grading on the outcome is also what catches the weaker sibling of the
    missing-file case: a database that loads cleanly and resolves to nothing.
    That run reports ``thermo_data_loaded=True`` and is still, chemically, FBA.

    Returns a plain JSON-serialisable dict so it can be written to a checkpoint
    and a manifest unchanged.
    """
    reactions = list(thermo_model.reactions)
    non_exchange = [r for r in reactions if not getattr(r, "is_exchange", False)]
    with_dg = [
        r for r in non_exchange if (getattr(r, "thermo", None) or {}).get(
            "is_thermo_calculated", False
        )
    ]
    metabolites = list(thermo_model.metabolites)
    transformed = [
        m
        for m in metabolites
        if (getattr(m, "thermo", None) or {}).get("transform_path")
        not in (None, "", "undefined")
    ]
    coverage = (len(with_dg) / len(non_exchange)) if non_exchange else None

    if thermo_data_loaded is None:
        thermo_data_loaded = bool(getattr(thermo_model, "_thermo_data_loaded", False))
    if thermo_data_requested is None:
        thermo_data_requested = thermo_data_filepath is not None

    return {
        "instance_class": "tfba" if (with_dg and transformed) else "fba_as_tfba",
        "thermo_data_requested": bool(thermo_data_requested),
        "thermo_data_loaded": bool(thermo_data_loaded),
        "thermo_data_filepath": (
            str(thermo_data_filepath) if thermo_data_filepath is not None else None
        ),
        "allow_fba_as_tfba": bool(allow_fba_as_tfba),
        "n_reactions": len(reactions),
        "n_reactions_non_exchange": len(non_exchange),
        "n_reactions_with_dg": len(with_dg),
        "n_metabolites": len(metabolites),
        "n_metabolites_transformed": len(transformed),
        "thermo_reaction_coverage": (
            round(coverage, 6) if coverage is not None else None
        ),
        "coverage_floor_fraction": float(coverage_floor_fraction),
        "coverage_below_floor": bool(
            coverage is not None and 0.0 < coverage < coverage_floor_fraction
        ),
        "compartment_curation": (
            getattr(thermo_model, "compartment_conditions_report", None)
            or getattr(thermo_model, "compartment_curation_coverage", None)
        ),
        "compartment_ph": dict(getattr(thermo_model, "compartment_ph", {}) or {}),
        "compartment_potential_mv": dict(
            getattr(thermo_model, "compartment_potential_mv", {}) or {}
        ),
        # The charge-vector liveness gate's verdict, carried into the same
        # record for the same reason: an FBA result must not be confusable with
        # a TFBA one afterwards, and a TFBA result with no electrochemistry must
        # not be confusable with one that has it. ``None`` means the gate never
        # ran, which is what a model with no thermodynamic data looks like.
        "charge_annotation": getattr(thermo_model, "charge_annotation_gate", None),
    }


def _degraded_instance_prose(record: Dict[str, Any], model_id: str) -> str:
    """What the caller is actually holding, stated once."""
    if record["n_reactions_with_dg"]:
        # The frame-only case: reactions got a number, but not from the
        # chemistry. Say which reactions and why the number is not information.
        head = (
            f"Model {model_id!r} would build with NO CHEMICAL thermodynamic "
            f"content: 0 of its {record['n_metabolites']} metabolites were "
            f"transformed (every one is transform_path='undefined'), so the "
            f"only {record['n_reactions_with_dg']} reactions carrying a "
            f"Delta_r G'o are ones whose metabolite terms cancel identically "
            f"-- pure translocations, whose value is the compartment frame "
            f"(z F psi and -RT ln10 h pH) alone, at sigma = 0 EXACTLY. A "
            f"sigma of exactly zero is a hard directional pin that no "
            f"relaxation can move, so this is worse than no thermodynamics: "
            f"it pins {record['n_reactions_with_dg']} transport directions on "
            f"frame terms with no compound data behind them. "
        )
    else:
        head = (
            f"Model {model_id!r} would build with ZERO thermodynamic "
            f"constraints: 0 of its {record['n_reactions_non_exchange']} "
            f"non-exchange reactions carry a Delta_r G'o, so the problem "
            f"builder emits 0 GIBBS rows and 0 DGSTD columns. "
        )
    return (
        f"{head}The result is not an FBA model either: it still emits "
        f"a log-concentration variable for each of its "
        f"{record['n_metabolites']} metabolites and a directionality binary "
        f"pair for each of its {record['n_reactions']} reactions. The LP "
        f"relaxation has the same optimum as FBA, but the matrix, the solve "
        f"time and the degeneracy structure are those of a mixed-integer "
        f"program. Reporting it as 'FBA' misstates the computation; reporting "
        f"it as 'TFBA' misstates the constraints."
    )


def assert_thermodynamic_instance(
    thermo_model: ThermoModel,
    *,
    allow_fba_as_tfba: bool = False,
    context: str = "this run",
    thermo_data_requested: bool | None = None,
    thermo_data_loaded: bool | None = None,
    thermo_data_filepath: Union[str, Path, None] = None,
    coverage_floor_fraction: float = LOW_THERMO_COVERAGE_WARN_FRACTION,
    warnings: Optional[list] = None,
) -> Dict[str, Any]:
    """Refuse a run that would emit zero ``GIBBS`` rows, and record why.

    This is the gate for finding **F1** of
    ``docs/strata/methods_thermo_generation.md`` §7.1: omitting ``thermo_data:``
    from a config used to produce a run with no thermodynamics at all, no
    warning, no gate, labelled TFBA. Nine models' worth of shipped results
    (seven honeybee gut models, two uranium toy models) are plain FBA because of
    it.

    Three degraded routes reach the same object and each gets its own sentence,
    because the repair differs:

    * **no database was named** -- supply ``thermo_data_filepath``;
    * **a database was named and did not load** -- fix the path or the file;
    * **a database loaded and resolved to nothing** -- the ids do not match the
      model, or every reaction was dropped; re-curate. Note that this route can
      still leave a handful of reactions with a Delta_r G'o: see
      :func:`describe_thermodynamic_instance` on why frame-only translocations
      make it *more* dangerous rather than less.

    All three raise ``ThermodynamicDataError`` unless ``allow_fba_as_tfba=True``
    declares the FBA-as-TFBA arm deliberate. The declaration is returned in the
    record (``allow_fba_as_tfba`` / ``declared_fba_as_tfba``) so the caller can
    write it into a manifest: an FBA result must never again be indistinguishable
    from a TFBA one after the fact.

    Returns the record from :func:`describe_thermodynamic_instance`, with
    ``declared_fba_as_tfba`` added.
    """
    record = describe_thermodynamic_instance(
        thermo_model,
        thermo_data_requested=thermo_data_requested,
        thermo_data_loaded=thermo_data_loaded,
        thermo_data_filepath=thermo_data_filepath,
        allow_fba_as_tfba=allow_fba_as_tfba,
        coverage_floor_fraction=coverage_floor_fraction,
    )
    record["declared_fba_as_tfba"] = bool(
        allow_fba_as_tfba and record["instance_class"] == "fba_as_tfba"
    )

    if record["instance_class"] == "tfba":
        _report_thermo_coverage(record, thermo_model.id, warnings=warnings)
        logger.info(
            "Instance class: TFBA. %s: %d/%d non-exchange reactions carry a "
            "Delta_r G'o (%.1f %%).",
            context,
            record["n_reactions_with_dg"],
            record["n_reactions_non_exchange"],
            100.0 * (record["thermo_reaction_coverage"] or 0.0),
        )
        return record

    what_you_got = _degraded_instance_prose(record, thermo_model.id)

    if not record["thermo_data_requested"]:
        cause = (
            "No thermodynamic database was named. In a workflow config that is "
            "an omitted `thermo_data:` key; in code it is "
            "ThermoSetupConfig(thermo_data_filepath=None)."
        )
        repair = f"Supply one -- {THERMO_DB_PROVENANCE}."
    elif not record["thermo_data_loaded"]:
        cause = (
            f"A thermodynamic database WAS named "
            f"({record['thermo_data_filepath']!r}) and did NOT load."
        )
        repair = (
            "Check the path exists and the JSON parses; rebuild it with "
            "`stoika-build-thermodb-from-equilibrator` if it does not."
        )
    else:
        cause = (
            f"A thermodynamic database was named "
            f"({record['thermo_data_filepath']!r}) and LOADED, but resolved to "
            f"nothing: 0 of {record['n_metabolites']} metabolites were "
            f"transformed and "
            f"{record['n_reactions_with_dg']}/"
            f"{record['n_reactions_non_exchange']} non-exchange reactions came "
            f"out with a Delta_r G'o. A load that lands on no compound is not "
            f"a thermodynamic model."
        )
        repair = (
            "Check that the database's metabolite ids are this model's ids "
            "(the JSON is keyed by MODEL metabolite id, so it is not portable "
            "between models), and read the run's refusal counts -- missing "
            "hydrogen counts, H-imbalance and pseudoisomer mismatches each "
            "refuse a reaction."
        )

    msg = (
        f"{cause} {what_you_got} {repair} If a run with no thermodynamics is a "
        f"deliberate control arm, declare it: `allow_fba_as_tfba: true` in the "
        f"run's YAML (`--allow-fba-as-tfba` on the engine, "
        f"`allow_fba_as_tfba=True` in code). Declaring it is recorded in the "
        f"run manifest, so the result can be told apart from a thermodynamic "
        f"one afterwards. Context: {context}."
    )

    if not allow_fba_as_tfba:
        logger.error(msg)
        raise ThermodynamicDataError(msg)

    logger.warning(
        "Instance class: FBA-as-TFBA, DECLARED via allow_fba_as_tfba=True. %s",
        msg,
    )
    if warnings is not None:
        warnings.append(msg)
    return record


def _report_thermo_coverage(
    record: Dict[str, Any],
    model_id: str,
    *,
    warnings: Optional[list] = None,
) -> None:
    """Warn -- never raise -- when curation landed on very little.

    See :data:`LOW_THERMO_COVERAGE_WARN_FRACTION` for why this is a warning and
    why the threshold is where it is.
    """
    if not record["coverage_below_floor"]:
        return
    msg = (
        f"Thermodynamic coverage of model {model_id!r} is "
        f"{100.0 * (record['thermo_reaction_coverage'] or 0.0):.1f} % "
        f"({record['n_reactions_with_dg']}/"
        f"{record['n_reactions_non_exchange']} non-exchange reactions carry a "
        f"Delta_r G'o), below the "
        f"{100.0 * record['coverage_floor_fraction']:.0f} % floor. Every "
        f"uncovered reaction runs UNCONSTRAINED, so the MILP is looser than a "
        f"reader of the word 'TFBA' will assume, and any claim of the form "
        f"'the thermodynamic layer did not change the answer' is confounded "
        f"with 'the thermodynamic layer was mostly absent'. This is a WARNING, "
        f"not a refusal: the lowest coverage measured on a curated model in "
        f"this repository is 54.1 % (Recon3D, 2026-08-09), so nothing "
        f"legitimate has ever been observed near this floor and there is no "
        f"measurement on which to base making it fatal. Check the curation "
        f"run's metabolite-resolution counts "
        f"(a separate analysis)."
    )
    logger.warning(msg)
    if warnings is not None:
        warnings.append(msg)


class ThermoSetupConfig:
    """Configuration class for thermodynamic model setup."""

    def __init__(
        self,
        temperature_k: float = 298.15,
        min_log_concentration_ln_M: float = DEFAULT_MIN_LOG_CONCENTRATION_LN_M,
        max_log_concentration_ln_M: float = DEFAULT_MAX_LOG_CONCENTRATION_LN_M,
        compartment_conditions_override: Optional[Dict[str, Dict[str, float]]] = None,
        thermo_data_filepath: Optional[Path] = None,
        lexicon_filepath: Optional[Path] = None,
        compartment_data_filepath: Optional[Path] = None,
        strict_compartment_coverage: bool = False,
        allow_fba_as_tfba: bool = False,
        allow_uninformative_charge_vector: bool = False,
        low_thermo_coverage_warn_fraction: float = LOW_THERMO_COVERAGE_WARN_FRACTION,
    ):
        """
        Initialize thermodynamic setup configuration.

        Args:
            temperature_k: Temperature in Kelvin
            min_log_concentration_ln_M: Minimum log concentration in ln(M).
                Defaults to ``stoika.thermo.units`` -- 1 uM -- which is the
                same window a directly-constructed ``ThermoModel`` uses. Binds
                only on compartments whose curation file gives no ``c_min``.
            max_log_concentration_ln_M: Maximum log concentration in ln(M).
                Defaults to ``stoika.thermo.units`` -- 100 mM.
            compartment_conditions_override: Override compartment conditions
            thermo_data_filepath: Path to thermodynamic database file
            lexicon_filepath: Path to compound lexicon file
            compartment_data_filepath: Path to compartment data file
            strict_compartment_coverage: Make *any* compartment holding
                metabolites but absent from the curation file fatal. A file
                that covers none of them is fatal either way.
            allow_fba_as_tfba: Declare that a ``ThermoModel`` carrying no
                thermodynamic data is an intended arm of the study. Without
                it, ANY route to a model that would emit zero ``GIBBS`` rows
                raises -- no database named, a named database that did not
                load, or one that loaded and resolved to no reaction. With it,
                the same model is returned and the declaration is recorded in
                ``result.thermo_instance`` for the manifest. See
                ``assert_thermodynamic_instance``.
            allow_uninformative_charge_vector: Declare that a model whose
                charge column cannot support a membrane term is an intended arm.
                Without it, ``prepare_thermo_data`` RAISES on such a model --
                every ``F*Sum(nu z psi)`` in it is identically 0.0, which is
                indistinguishable from a correct answer for an uncharged
                translocation. iSO783 (713/713 charges at zero) and both uranium
                ReMIND toys (charge unset everywhere) need this to load once a
                compartment file gives them a real psi. The declaration is
                recorded in ``model.charge_annotation_gate`` and in
                ``result.thermo_instance['charge_annotation']``. See
                ``ThermoModel._check_charge_annotation``.
            low_thermo_coverage_warn_fraction: Fraction of non-exchange
                reactions that must carry a dG before the setup stops warning.
                Warns only; see ``LOW_THERMO_COVERAGE_WARN_FRACTION`` for why
                it is not fatal and why it sits where it does.
        """
        self.temperature_k = temperature_k
        self.min_log_concentration_ln_M = min_log_concentration_ln_M
        self.max_log_concentration_ln_M = max_log_concentration_ln_M
        self.compartment_conditions_override = compartment_conditions_override or {}
        # Coerced HERE, at assignment, so the invariant holds from construction
        # rather than from whenever `validate()` happens to run. The loader
        # calls `.exists()` on these attributes, and a `str` raises
        # AttributeError there — an exception that is caught and downgraded to
        # a warning, after which the model builds with ZERO Gibbs rows. That is
        # a silent demotion from TFA to FBA, and under `allow_fba_as_tfba=True`
        # the instance guard is deliberately quiet, so nothing objects at all.
        # Measured on yeast9: `str` -> 0 of 2806 metabolites carry data and 0
        # GIBBS rows; `Path` -> 2806 of 2806 and 2348 GIBBS rows.
        self.thermo_data_filepath = (
            Path(thermo_data_filepath) if thermo_data_filepath is not None else None
        )
        self.lexicon_filepath = (
            Path(lexicon_filepath) if lexicon_filepath is not None else None
        )
        self.compartment_data_filepath = (
            Path(compartment_data_filepath)
            if compartment_data_filepath is not None
            else None
        )
        self.strict_compartment_coverage = strict_compartment_coverage
        self.allow_fba_as_tfba = allow_fba_as_tfba
        self.allow_uninformative_charge_vector = allow_uninformative_charge_vector
        self.low_thermo_coverage_warn_fraction = float(
            low_thermo_coverage_warn_fraction
        )

    def validate(self) -> None:
        """Validate configuration parameters."""
        if self.temperature_k <= 0:
            raise ValueError(f"Temperature must be positive, got: {self.temperature_k}")

        if self.min_log_concentration_ln_M >= self.max_log_concentration_ln_M:
            raise ValueError(
                f"Min log concentration ({self.min_log_concentration_ln_M}) must be "
                f"less than max log concentration ({self.max_log_concentration_ln_M})"
            )

        if self.max_log_concentration_ln_M > math.log(PURE_WATER_MOLARITY):
            logger.warning(
                "max_log_concentration_ln_M = %.4g ln(M) is %.3g M, above the "
                "molarity of pure water (%.1f M). This is not a physiological "
                "concentration window; it binds on any compartment whose "
                "curation file gives no c_max. The engine default is %.4f "
                "ln(M) = %.3g M.",
                self.max_log_concentration_ln_M,
                math.exp(self.max_log_concentration_ln_M),
                PURE_WATER_MOLARITY,
                DEFAULT_MAX_LOG_CONCENTRATION_LN_M,
                math.exp(DEFAULT_MAX_LOG_CONCENTRATION_LN_M),
            )

        # Coerce to Path, THEN validate. The coercion is not cosmetic: the
        # loader calls `.exists()` on this attribute, so a `str` raises
        # AttributeError there. That exception is caught and downgraded to a
        # warning, and the model then builds with ZERO Gibbs rows — a silent
        # demotion from TFA to FBA. Combined with `allow_fba_as_tfba=True` it
        # passes the instance guard too, so nothing at all objects.
        #
        # Until 2026-08-12 this loop coerced a LOCAL copy and never wrote it
        # back, so the existence check passed on a Path while the attribute
        # kept the str. Measured on yeast9: str -> 0 of 2806 metabolites carry
        # thermodynamic data and the built problem has 0 GIBBS rows; Path ->
        # 2806 of 2806 and 2348 GIBBS rows. `MOPHUConfig` coerces already, so
        # YAML- and CLI-driven runs were never exposed; direct callers of this
        # class (scripts, notebooks, tests) were.
        for filepath_attr, filepath_name in [
            ("thermo_data_filepath", "thermodynamic data"),
            ("lexicon_filepath", "lexicon"),
            ("compartment_data_filepath", "compartment data"),
        ]:
            filepath = getattr(self, filepath_attr)
            if filepath is not None:
                filepath = Path(filepath)
                setattr(self, filepath_attr, filepath)
                if not filepath.exists():
                    logger.warning(f"{filepath_name} file not found: {filepath}")


class ThermoSetupResult:
    """Result container for thermodynamic model setup.

    Every ``*_loaded`` flag reports the **outcome of the load**, never the
    presence of a file on disk. ``compartment_data_loaded is True`` therefore
    means the curation file parsed and its conditions were written onto the
    model; pair it with ``compartment_coverage`` to see which compartments
    they actually reached.
    """

    def __init__(
        self,
        thermo_model: ThermoModel,
        warnings: Optional[list] = None,
        thermo_data_loaded: bool = False,
        lexicon_loaded: bool = False,
        compartment_data_loaded: bool = False,
        thermo_data_requested: bool = False,
        instance_class: str = "fba_as_tfba",
        lexicon_annotations_applied: Optional[int] = None,
        compartment_coverage: Optional[Dict[str, Any]] = None,
        thermo_instance: Optional[Dict[str, Any]] = None,
    ):
        """
        Initialize setup result.

        Args:
            thermo_model: The configured ThermoModel
            warnings: List of warning messages during setup
            thermo_data_loaded: Whether thermodynamic data actually loaded
            lexicon_loaded: Whether the lexicon actually loaded
            compartment_data_loaded: Whether compartment data actually loaded
            thermo_data_requested: Whether a thermo_data_filepath was given
            instance_class: ``"tfba"`` when the model carries dG rows,
                ``"fba_as_tfba"`` when it carries the directionality binaries
                and the log-concentration layer but no dG rows
            lexicon_annotations_applied: Metabolites the lexicon matched and
                wrote a ``seed.compound`` annotation for, or ``None`` if no
                lexicon was requested. Zero means the lexicon touched nothing.
            compartment_coverage: Which compartments the curation reached
            thermo_instance: The record from
                :func:`assert_thermodynamic_instance` -- plain, JSON-serialisable,
                and meant to be copied verbatim into a run manifest. It is the
                only durable evidence of whether a saved result was TFBA or
                FBA-as-TFBA, and of whether the latter was declared.
        """
        self.thermo_model = thermo_model
        self.warnings = warnings or []
        self.thermo_data_loaded = thermo_data_loaded
        self.lexicon_loaded = lexicon_loaded
        self.compartment_data_loaded = compartment_data_loaded
        self.thermo_data_requested = thermo_data_requested
        self.instance_class = instance_class
        self.lexicon_annotations_applied = lexicon_annotations_applied
        self.compartment_coverage = compartment_coverage
        self.thermo_instance = thermo_instance or {}

    def summary(self) -> Dict[str, Any]:
        """Get setup summary."""
        return {
            "model_id": self.thermo_model.id,
            "num_reactions": len(self.thermo_model.reactions),
            "num_metabolites": len(self.thermo_model.metabolites),
            "temperature_k": self.thermo_model.temperature_k,
            "thermo_data_loaded": self.thermo_data_loaded,
            "thermo_data_requested": self.thermo_data_requested,
            "instance_class": self.instance_class,
            "thermo_instance": self.thermo_instance,
            "lexicon_loaded": self.lexicon_loaded,
            "lexicon_annotations_applied": self.lexicon_annotations_applied,
            "compartment_data_loaded": self.compartment_data_loaded,
            "compartment_coverage": self.compartment_coverage,
            "num_warnings": len(self.warnings),
        }


def setup_thermo_model(
    base_model: BaseMetabolicModel,
    config: ThermoSetupConfig,
    model_name_suffix: str = "thermo",
) -> ThermoSetupResult:
    """
    Set up a thermodynamic model from a base metabolic model.

    Args:
        base_model: Base metabolic model to convert
        config: Thermodynamic setup configuration
        model_name_suffix: Suffix to add to model name

    Returns:
        ThermoSetupResult containing the configured model and metadata

    Raises:
        ValueError: If configuration is invalid
        RuntimeError: If model setup fails
        ModelError: If the compartment curation file covers no compartment
            that holds metabolites (or, under
            ``config.strict_compartment_coverage``, any such compartment)
        ThermodynamicDataError: If the model would build with zero ``GIBBS``
            rows -- no database named, a named database that did not load, or
            one that loaded and resolved to no reaction -- unless
            ``config.allow_fba_as_tfba`` declares that arm

    Note on models with no thermodynamic data
    ----------------------------------------
    A ``ThermoModel`` that carries no dG data is **not** an FBA model. The
    problem builder emits an ``LC_<met>`` variable for every metabolite and a
    directionality binary for every reaction regardless; only the
    ``DGSTD`` / ``GIBBS`` / ``TD_FEAS`` rows are gated on
    ``is_thermo_calculated``. What you get is an MILP with the whole
    log-concentration layer and zero dG rows -- same LP optimum as FBA, a
    different matrix and a much larger search. That is a legitimate control
    arm, so it is still reachable; it just has to be asked for
    (``allow_fba_as_tfba=True``) rather than arrived at by a missing file.
    ``result.instance_class`` records which one you got, and
    ``result.thermo_instance`` is the record to copy into a manifest.
    """
    logger.info("Setting up thermodynamic model...")

    # Validate configuration
    try:
        config.validate()
    except ValueError as e:
        logger.error(f"Invalid configuration: {e}")
        raise

    warnings = []

    # Create ThermoModel
    try:
        model_id = f"{base_model.id}_{model_name_suffix}"
        thermo_model = ThermoModel(
            base_model,
            name=model_id,
            temperature_k=config.temperature_k,
            min_log_concentration=config.min_log_concentration_ln_M,
            max_log_concentration=config.max_log_concentration_ln_M,
        )

        # Set BEFORE anything can call prepare_thermo_data, and on the model
        # rather than on the call, because ProblemBuilder re-prepares with no
        # arguments whenever the model is dirty. See
        # ThermoModel._check_charge_annotation.
        thermo_model.allow_uninformative_charge_vector = bool(
            config.allow_uninformative_charge_vector
        )

        logger.info(
            f"Created ThermoModel '{model_id}' with {len(thermo_model.reactions)} reactions"
        )
    except Exception as e:
        error_msg = f"Failed to create ThermoModel: {e}"
        logger.error(error_msg)
        raise RuntimeError(error_msg)

    # Set compartment conditions
    try:
        _setup_compartment_conditions(thermo_model, config, warnings)
    except Exception as e:
        error_msg = f"Failed to set compartment conditions: {e}"
        logger.error(error_msg)
        raise RuntimeError(error_msg)

    # Load compartment data and lexicon. Independent of each other: a
    # compartment-data failure used to abort the whole helper before the
    # lexicon was even attempted, and both flags still read True afterwards.
    compartment_data_loaded, compartment_coverage = _load_compartment_data(
        thermo_model, config, warnings
    )
    lexicon_loaded, lexicon_annotations_applied = _load_lexicon(
        thermo_model, config, warnings
    )

    # Finding F2, said at setup time as well as at transform time: a model with
    # no curation file at all has every compartment at psi = 0 mV, which zeroes
    # every membrane term in the model without leaving a trace.
    if not compartment_data_loaded:
        thermo_model._uncurated_compartment_report_emitted = True
        thermo_model.report_uncurated_compartment_conditions()

    # Load thermodynamic data
    thermo_data_requested = bool(config.thermo_data_filepath)
    thermo_data_loaded = False
    if config.thermo_data_filepath:
        try:
            thermo_data_loaded = _load_thermodynamic_data(
                thermo_model, config, warnings
            )
        except Exception as e:
            # The charge-vector liveness gate propagates; see the same test in
            # ``_load_thermodynamic_data``. A gate that a broad ``except``
            # downgrades to a warning is not a gate.
            if getattr(e, "charge_annotation_failure", False):
                raise
            # The most common cause is a non-Path filepath — e.g. a string
            # passed to MOPHUConfig from a notebook. The config now coerces
            # strings to Paths in its __init__; this branch is the safety
            # net for unforeseen failure modes.
            warning_msg = (
                f"Failed to load thermodynamic data ({type(e).__name__}: {e}). "
                "Check that thermo_data_filepath is a valid Path and the file "
                "exists and parses."
            )
            logger.error(warning_msg)
            warnings.append(warning_msg)

    # The gate for finding F1. Graded on the built object -- how many
    # non-exchange reactions actually carry a dG -- not on whether a file was
    # named, so it also catches a database that loaded and landed on nothing.
    thermo_instance = assert_thermodynamic_instance(
        thermo_model,
        allow_fba_as_tfba=config.allow_fba_as_tfba,
        context=f"setup_thermo_model({thermo_model.id})",
        thermo_data_requested=thermo_data_requested,
        thermo_data_loaded=thermo_data_loaded,
        thermo_data_filepath=config.thermo_data_filepath,
        coverage_floor_fraction=config.low_thermo_coverage_warn_fraction,
        warnings=warnings,
    )
    instance_class = thermo_instance["instance_class"]

    # Log summary
    summary = {
        "model_id": thermo_model.id,
        "reactions": len(thermo_model.reactions),
        "metabolites": len(thermo_model.metabolites),
        "temperature_k": thermo_model.temperature_k,
        "thermo_data_loaded": thermo_data_loaded,
        "instance_class": instance_class,
        "warnings": len(warnings),
    }

    logger.info(f"Thermo setup complete: {summary}")

    if warnings:
        logger.info(f"Setup completed with {len(warnings)} warnings")
        for warning in warnings:
            logger.warning(f"  - {warning}")

    return ThermoSetupResult(
        thermo_model=thermo_model,
        warnings=warnings,
        thermo_data_loaded=thermo_data_loaded,
        lexicon_loaded=lexicon_loaded,
        compartment_data_loaded=compartment_data_loaded,
        thermo_data_requested=thermo_data_requested,
        instance_class=instance_class,
        lexicon_annotations_applied=lexicon_annotations_applied,
        compartment_coverage=compartment_coverage,
        thermo_instance=thermo_instance,
    )


def _setup_compartment_conditions(
    thermo_model: ThermoModel,
    config: ThermoSetupConfig,
    warnings: list,
) -> None:
    """Set up compartment thermodynamic conditions."""
    if config.compartment_conditions_override:
        logger.info("Applying compartment condition overrides...")

        conditions_applied = 0
        for comp_id, conditions_dict in config.compartment_conditions_override.items():
            # Ensure compartment exists
            if comp_id not in thermo_model.compartments:
                thermo_model.compartments[comp_id] = f"comp_{comp_id}_user"
                logger.debug(f"Added compartment: {comp_id}")

            # Apply conditions
            for condition, value in conditions_dict.items():
                try:
                    if condition == "pH":
                        thermo_model.compartment_ph[comp_id] = value
                        conditions_applied += 1
                        logger.debug(f"Set {comp_id} pH: {value}")
                    elif condition == "ionic_strength_M":
                        thermo_model.compartment_ionic_strength[comp_id] = value
                        conditions_applied += 1
                        logger.debug(f"Set {comp_id} ionic strength: {value}")
                    elif condition == "potential_mV":
                        thermo_model.compartment_potential_mv[comp_id] = value
                        conditions_applied += 1
                        logger.debug(f"Set {comp_id} potential: {value}")
                    else:
                        warning_msg = f"Unknown compartment condition: {condition}"
                        logger.warning(warning_msg)
                        warnings.append(warning_msg)
                except Exception as e:
                    warning_msg = f"Failed to set {comp_id}.{condition}={value}: {e}"
                    logger.warning(warning_msg)
                    warnings.append(warning_msg)

        logger.info(f"Applied {conditions_applied} compartment conditions")

    else:
        # Use default compartment conditions
        logger.info("Using default compartment conditions")
        try:
            thermo_model._initialize_compartment_thermo_conditions()
        except Exception as e:
            warning_msg = f"Failed to initialize default compartment conditions: {e}"
            logger.warning(warning_msg)
            warnings.append(warning_msg)


def _load_compartment_data(
    thermo_model: ThermoModel,
    config: ThermoSetupConfig,
    warnings: list,
) -> tuple[bool, Optional[Dict[str, Any]]]:
    """Load the compartment curation file.

    Returns ``(loaded, coverage)`` where ``loaded`` reports whether the file
    parsed and its conditions were written onto the model -- not whether the
    file exists -- and ``coverage`` is the model's report of which
    compartments the curation actually reached.

    A **coverage** failure propagates -- downgrading it to a warning is what
    let ``iJN1462`` run at 0 mV while reporting
    ``compartment_data_loaded=True``. A **potential-field** failure propagates
    for the same reason: a ``membranePot`` table that does not define one
    consistent field otherwise resolves to a uniform potential, which zeroes
    the electrical work term on every charge-balanced reaction in the model. A **file** failure (absent, unreadable,
    malformed) keeps the historical downgrade-to-warning behaviour, but now
    reports ``loaded=False`` and no longer prevents the lexicon from loading.
    """
    if not config.compartment_data_filepath:
        return False, None

    compartment_path_str = str(config.compartment_data_filepath)
    try:
        thermo_model.load_lexicon_and_compartment_data(
            None,
            compartment_path_str,
            strict_compartment_coverage=config.strict_compartment_coverage,
        )
    except Exception as e:
        warning_msg = f"Error loading compartment data: {e}"
        logger.error(warning_msg)
        warnings.append(warning_msg)
        if getattr(e, "compartment_coverage_failure", False) or getattr(
            e, "compartment_potential_failure", False
        ):
            raise
        return False, getattr(thermo_model, "compartment_curation_coverage", None)

    coverage = getattr(thermo_model, "compartment_curation_coverage", None)
    logger.info(
        "Loaded compartment data from %s (covered: %s)",
        compartment_path_str,
        (coverage or {}).get("covered"),
    )
    return True, coverage


def _load_lexicon(
    thermo_model: ThermoModel,
    config: ThermoSetupConfig,
    warnings: list,
) -> tuple[bool, Optional[int]]:
    """Load the metabolite lexicon.

    Independent of the compartment load, so one failing no longer prevents
    the other. Returns ``(loaded, annotations_changed)``. A load that leaves
    **no** metabolite carrying a SEED id is reported at ERROR level, because
    every metabolite then falls through to the identity fallbacks and any
    that fail those get the ``BIGM_DG`` sentinel -- i.e. no dG at all.
    """
    if not config.lexicon_filepath:
        return False, None

    lexicon_path_str = str(config.lexicon_filepath)

    def _seed_annotations() -> Dict[str, Any]:
        # Values, not just presence: the lexicon moves any pre-existing
        # 'seed.compound' to 'original_seed.compound' and writes its own, so a
        # presence count would report zero on a model that already carried
        # annotations even when every one of them was replaced. The
        # 'original_*' key is the second half of that signature: it appears
        # exactly when a lexicon row matched a metabolite that already had an
        # annotation, so together the two detect every metabolite the lexicon
        # touched, including one it rewrote to the same value.
        return {
            met.id: (
                repr((met.annotation or {}).get("seed.compound")),
                "original_seed.compound" in (met.annotation or {}),
            )
            for met in thermo_model.metabolites
        }

    before = _seed_annotations()
    try:
        thermo_model.load_lexicon_and_compartment_data(lexicon_path_str, None)
    except Exception as e:
        warning_msg = f"Error loading lexicon data from {lexicon_path_str}: {e}"
        logger.error(warning_msg)
        warnings.append(warning_msg)
        return False, None

    after = _seed_annotations()
    matched = sum(1 for met_id, val in after.items() if before.get(met_id) != val)
    resolved = sum(1 for val in after.values() if val[0] != repr(None))
    n_mets = len(thermo_model.metabolites)

    if matched == 0:
        warning_msg = (
            f"Lexicon {lexicon_path_str} loaded but matched 0 of {n_mets} "
            f"metabolites — not one annotation was written. Those metabolites "
            f"fall through to the identity fallbacks, and any that fail those "
            f"get the BIGM_DG sentinel, i.e. no dG. Check that the lexicon's "
            f"index matches the model's metabolite ids. ({resolved} "
            f"metabolites carry a 'seed.compound' from some other source.)"
        )
        logger.error(warning_msg)
        warnings.append(warning_msg)
    else:
        logger.info(
            "Loaded lexicon data from %s: it wrote a 'seed.compound' for "
            "%d/%d metabolites; %d carry one in total.",
            lexicon_path_str,
            matched,
            n_mets,
            resolved,
        )
    return True, matched


def _load_thermodynamic_data(
    thermo_model: ThermoModel,
    config: ThermoSetupConfig,
    warnings: list,
) -> bool:
    """Load thermodynamic database."""
    if not config.thermo_data_filepath or not config.thermo_data_filepath.exists():
        warning_msg = "Thermodynamic data file not found or not provided"
        logger.warning(warning_msg)
        warnings.append(warning_msg)
        return False

    try:
        with open(config.thermo_data_filepath, encoding="utf-8") as f:
            thermo_data = json.load(f)

        thermo_model.load_thermo_data_from_dict(thermo_data)
        thermo_model.prepare_thermo_data(
            assume_input_dgf_units=thermo_model.thermo_db_units
        )

        logger.info(f"Loaded thermodynamic data from: {config.thermo_data_filepath}")
        return True

    except json.JSONDecodeError as e:
        warning_msg = f"Invalid JSON in thermodynamic data file: {e}"
        logger.warning(warning_msg)
        warnings.append(warning_msg)
        return False

    except Exception as e:
        warning_msg = f"Error loading thermodynamic data: {e}"
        # A charge-annotation refusal PROPAGATES, exactly as a compartment
        # coverage failure does in ``_load_compartment_data``. Downgrading it to
        # a warning here would route around the gate for every caller of
        # ``setup_thermo_model``: the run would continue, report
        # ``thermo_data_loaded=False``, and then be refused -- or not -- by the
        # FBA-as-TFBA gate under a message about a database that in fact loaded
        # fine. Told apart by the tag, so every other failure keeps the
        # historical downgrade.
        if getattr(e, "charge_annotation_failure", False):
            logger.error(warning_msg)
            raise
        logger.warning(warning_msg)
        warnings.append(warning_msg)
        return False


def create_thermo_config_from_dict(config_dict: Dict[str, Any]) -> ThermoSetupConfig:
    """
    Create ThermoSetupConfig from dictionary.

    This is useful for loading configuration from JSON files or CLI arguments.

    Args:
        config_dict: Dictionary containing configuration parameters

    Returns:
        ThermoSetupConfig instance
    """
    # Convert string paths to Path objects
    for path_key in [
        "thermo_data_filepath",
        "lexicon_filepath",
        "compartment_data_filepath",
    ]:
        if path_key in config_dict and config_dict[path_key] is not None:
            config_dict[path_key] = Path(config_dict[path_key])

    return ThermoSetupConfig(**config_dict)


# Convenience function for backwards compatibility
def initialize_thermo_model(
    base_model: BaseMetabolicModel,
    temperature_k: float = 298.15,
    min_log_concentration_ln_M: float = DEFAULT_MIN_LOG_CONCENTRATION_LN_M,
    max_log_concentration_ln_M: float = DEFAULT_MAX_LOG_CONCENTRATION_LN_M,
    compartment_conditions_override: Optional[Dict[str, Dict[str, float]]] = None,
    thermo_data_filepath: Optional[Union[str, Path]] = None,
    lexicon_filepath: Optional[Union[str, Path]] = None,
    compartment_data_filepath: Optional[Union[str, Path]] = None,
    strict_compartment_coverage: bool = False,
    allow_fba_as_tfba: bool = False,
    allow_uninformative_charge_vector: bool = False,
    low_thermo_coverage_warn_fraction: float = LOW_THERMO_COVERAGE_WARN_FRACTION,
) -> ThermoModel:
    """
    Convenience function to initialize a thermodynamic model.

    This function provides a simpler interface for basic use cases.
    For more control, use setup_thermo_model() with ThermoSetupConfig.

    Returns:
        Configured ThermoModel instance
    """
    config = ThermoSetupConfig(
        temperature_k=temperature_k,
        min_log_concentration_ln_M=min_log_concentration_ln_M,
        max_log_concentration_ln_M=max_log_concentration_ln_M,
        compartment_conditions_override=compartment_conditions_override,
        strict_compartment_coverage=strict_compartment_coverage,
        allow_fba_as_tfba=allow_fba_as_tfba,
        allow_uninformative_charge_vector=allow_uninformative_charge_vector,
        low_thermo_coverage_warn_fraction=low_thermo_coverage_warn_fraction,
        thermo_data_filepath=(
            Path(thermo_data_filepath) if thermo_data_filepath else None
        ),
        lexicon_filepath=Path(lexicon_filepath) if lexicon_filepath else None,
        compartment_data_filepath=(
            Path(compartment_data_filepath) if compartment_data_filepath else None
        ),
    )

    result = setup_thermo_model(base_model, config)
    return result.thermo_model
