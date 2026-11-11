# src/stoika/core/thermo_model.py
"""
Defines the ThermoModel class, extending BaseMetabolicModel with
thermodynamic capabilities.
"""

from collections.abc import Callable, Iterable
import copy
import json
import logging
import os
from pathlib import Path
from typing import Any, cast, Dict, List, Optional, Tuple, Union
import math  # Ensure math is imported

import pandas as pd

from stoika.io.thermodb_importer import load_thermodb_to_dict
from stoika.thermo import calculations as thermo_calc
from stoika.thermo.data import MetaboliteThermoData, ReactionThermoData
from stoika.thermo.microspecies import DEFAULT_P_MG, PATH_UNDEFINED
from stoika.thermo.transform_uncertainty import (
    DEFAULT_PKA_SIGMA,
    TRANSFORM_UNC_NO_TABLE,
)
from stoika.thermo.units import (
    DEFAULT_MAX_LOG_CONCENTRATION_LN_M,
    DEFAULT_MIN_LOG_CONCENTRATION_LN_M,
    DEFAULT_TEMPERATURE_K,
)
from stoika.utils.exceptions import (
    CompartmentPotentialError,
    ModelError,
    ThermodynamicDataError,
)
from stoika.utils.numerics import BIGM_DG, DG_UNC_CI_FACTOR, EPSILON, MAX_THERMO_UNC

from .base_metabolic_model import BaseMetabolicModel
from .metabolite import StoikaMetabolite
from .reaction import StoikaReaction


logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())

CompartmentPhDict = Dict[str, float]
CompartmentIonicStrengthDict = Dict[str, float]
CompartmentPotentialDict = Dict[str, float]

# Engine fallbacks applied to any compartment the curation file is silent
# about. Named so the coverage report can quote the exact conditions a
# compartment ended up running on. A compartment sitting on all three of
# these that you did not curate to them has NOT been curated.
DEFAULT_COMPARTMENT_PH: float = 7.0
DEFAULT_COMPARTMENT_IONIC_STRENGTH_M: float = 0.15
DEFAULT_COMPARTMENT_POTENTIAL_MV: float = 0.0

#: Environment variable declaring the uninformative-charge-vector arm for a
#: whole process.
#:
#: The declaration also lives on the model
#: (``ThermoModel.allow_uninformative_charge_vector``), and that is the form to
#: prefer, because it is the one that ends up in the run manifest. This variable
#: exists for the case the attribute cannot reach: this codebase's parallelism
#: is ``ProcessPoolExecutor`` with **spawn**, so a worker rebuilds its model from
#: scratch and inherits the environment but not the object. Same reasoning, and
#: the same direction of safety, as ``STOIKA_CHARGE_BALANCE_REFUSAL``.
UNINFORMATIVE_CHARGE_ENV = "STOIKA_ALLOW_UNINFORMATIVE_CHARGE_VECTOR"

_UNINFORMATIVE_CHARGE_ENV_TRUE = frozenset({"1", "true", "yes", "on"})

ThermoDataDict = Dict[str, Any]
# Called by keyword throughout (``calc_dgf_func(**calc_args)``), and the
# keyword set grew when the microspecies transform added ``p_mg``. Spelling it
# positionally would be a fiction, so the argument list is left open.
CalcDgfFuncType = Callable[..., dict[str, Any]]
CalcDgrFuncType = Callable[
    [StoikaReaction, float, dict[str, float] | None, dict[str, float] | None],
    tuple[float, float],
]


class ThermoModel(BaseMetabolicModel):
    """ThermoModel extends BaseMetabolicModel with thermodynamic capabilities."""

    def __init__(
        self,
        id_or_model: str | BaseMetabolicModel | None = None,
        name: str | None = None,
        temperature_k: float = DEFAULT_TEMPERATURE_K,
        min_log_concentration: float = DEFAULT_MIN_LOG_CONCENTRATION_LN_M,  # Global default
        max_log_concentration: float = DEFAULT_MAX_LOG_CONCENTRATION_LN_M,  # Global default
        compartment_ph: CompartmentPhDict | None = None,
        compartment_ionic_strength: CompartmentIonicStrengthDict | None = None,
        compartment_potential_mv: CompartmentPotentialDict | None = None,
        custom_thermo_data: ThermoDataDict | None = None,
        p_mg: float = DEFAULT_P_MG,
    ):
        # Initialize ThermoModel-specific attributes that might be accessed
        # during super().__init__() if id_or_model is a BaseMetabolicModel instance.
        # These are attributes used by _initialize_compartment_thermo_conditions.
        self.temperature_k: float = temperature_k
        #: ``-log10`` of free [Mg²⁺]. Read by the microspecies transform only;
        #: the pKa ladder has no magnesium term. The default is eQuilibrator's
        #: ``default_pMg`` = 10, which means magnesium binding is not modelled.
        #: Set it to ~3 (≈1 mM free Mg²⁺) to model it: on iML1515 that moves
        #: the 470 of 1513 transformable compounds that have a magnesiated
        #: microspecies — by more than 1 kJ/mol on 52 of them, 11.1 on dTTP,
        #: 9.8 on PPi, 4.5 on ATP — and leaves the other 1043 untouched.
        #:
        #: Model-level rather than per-compartment because no compartment
        #: curation file in ``data/compartment_data/`` carries a pMg; adding
        #: one is a literature-citation exercise, not a code change.
        self.p_mg: float = p_mg
        self.min_log_concentration: float = min_log_concentration
        self.max_log_concentration: float = max_log_concentration

        self.compartment_ph: CompartmentPhDict = (
            compartment_ph if compartment_ph is not None else {}
        )
        self.compartment_ionic_strength: CompartmentIonicStrengthDict = (
            compartment_ionic_strength if compartment_ionic_strength is not None else {}
        )
        self.compartment_potential_mv: CompartmentPotentialDict = (
            compartment_potential_mv if compartment_potential_mv is not None else {}
        )
        self.compartment_log_concentration_bounds: Dict[str, Tuple[float, float]] = {}

        # Now call the superclass constructor
        super().__init__(id_or_model, name)
        # If id_or_model is a BaseMetabolicModel, super().__init__ will call
        # self._init_from_base_model_instance, which calls self.add_metabolites.
        # ThermoModel.add_metabolites calls self._initialize_compartment_thermo_conditions.
        # Now, self.min_log_concentration and self.max_log_concentration are available.

        # Initialize other ThermoModel attributes that are NOT needed during superclass construction
        self._metabolite_thermo: dict[str, MetaboliteThermoData] = {}
        self._reaction_thermo: dict[str, ReactionThermoData] = {}
        self._thermo_problem_dirty: bool = True
        self._thermo_data_loaded: bool = False
        self.thermo_db_units: str = "kj/mol"
        # Filled in by _load_compartment_data. ``None`` means no compartment
        # curation file was ever loaded, which is itself worth knowing: every
        # compartment is then on the engine defaults above.
        self.compartment_curation_coverage: dict[str, Any] | None = None
        # One-shot latch for report_uncurated_compartment_conditions, which
        # prepare_thermo_data calls. prepare_thermo_data runs again on every
        # build that finds the model dirty, and a warning repeated on every
        # build is a warning nobody reads.
        self._uncurated_compartment_report_emitted: bool = False
        # Set by _evaluate_compartment_coverage (file loaded) OR by
        # report_uncurated_compartment_conditions (no file). Unlike
        # compartment_curation_coverage, which stays None when no file was
        # loaded, this is populated in BOTH cases -- so a manifest can record
        # "on the engine defaults, uncurated" rather than a bare null that
        # reads as "not measured".
        self.compartment_conditions_report: dict[str, Any] | None = None
        # Filled in by prepare_thermo_data via _check_charge_annotation.
        # ``None`` means the audit has not run yet — which is not the same as
        # "the charges are fine", so a harness must check for the dict rather
        # than for a falsy value.
        self.charge_annotation_report: dict[str, Any] | None = None
        # Filled in by the same audit when it repairs z(H+) 0 -> +1. ``None``
        # means no repair was made — either the protons were already right or
        # the whole charge vector was uninformative, in which case repairing
        # one species would have manufactured charge imbalance rather than
        # removed it. Records what was changed and what it cost.
        self.charge_annotation_repair: dict[str, Any] | None = None
        # Declare that a model whose charge column cannot support a membrane
        # term is an intended arm of the study. Without it, such a model RAISES
        # at prepare_thermo_data (finding F3 of
        # docs/strata/methods_thermo_generation.md §7.1). Set it on the model
        # rather than per call, because ProblemBuilder.build_tfba_problem
        # re-runs prepare_thermo_data with no arguments whenever the model is
        # dirty: an attribute survives that, a keyword does not.
        self.allow_uninformative_charge_vector: bool = False
        # Filled in by _check_charge_annotation on every run of the gate --
        # pass or fail, declared or not. Plain and JSON-serialisable, and meant
        # to be copied into a run manifest verbatim: it is the only durable
        # evidence afterwards that a result was produced with no
        # electrochemistry, and that somebody said so on purpose.
        self.charge_annotation_gate: dict[str, Any] | None = None
        # Filled in by prepare_thermo_data, after the metabolite transform: does
        # each metabolite's (formula, charge) describe the same pseudoisomer
        # group as its curated (nH_transformed, charge_transformed)? ``None``
        # means the audit has not run. See
        # thermo.calculations.audit_pseudoisomer_consistency.
        self.pseudoisomer_consistency_report: dict[str, Any] | None = None
        # Set by load_thermo_data_from_dict. ``None`` means the loaded thermo
        # data carried no Component-Contribution provenance, so its stored
        # compound vectors (if any) cannot be shown to match the installed
        # basis and must not be used. See thermo/cc_basis.py.
        self.cc_basis_provenance: dict[str, Any] | None = None
        # Set by load_thermo_data_from_dict. See thermo/microspecies.py.
        self.microspecies_provenance: dict[str, Any] | None = None
        # Set by prepare_thermo_data: {transform_path: count} over metabolites.
        # This is how a caller tells which transform produced the numbers it is
        # holding, without re-deriving it. Empty until curation has run.
        self.thermo_transform_paths: dict[str, int] = {}
        self.thermo_db_conditions: dict[str, Any] = {}

        # --- correlated ΔG′° uncertainty ------------------------------------
        #: Tri-state. ``None`` (default) means "decide from the data": the
        #: correlated basis is used when the loaded thermo JSON carries a
        #: ``cc_basis`` block that verifies against the installed Component-
        #: Contribution parameters. ``True`` / ``False`` force it. Forcing
        #: ``True`` without a verifiable basis is an error, not a downgrade —
        #: silently falling back to the scalar path is how a run ends up
        #: measuring something other than what it claims.
        self.use_correlated_dg_uncertainty: bool | None = None
        #: Floor on each reaction's correlated σ, kJ/mol. ``None`` resolves to
        #: ``cc_basis.default_sigma_floor_kj()`` (0 — the shared transform
        #: block replaces the old flat floor). A non-zero value is an
        #: *independent* per-reaction residual and lets closed loops leak.
        self.cc_sigma_floor_kj: float | None = None
        #: Assumed pKa standard deviation behind the derived transform
        #: uncertainty, in pH units. See thermo/transform_uncertainty.py.
        self.cc_pka_sigma: float = DEFAULT_PKA_SIGMA
        #: Set by ``prepare_thermo_data`` when the correlated path runs: the
        #: rank-reduced covariance square root over the thermo-constrained
        #: reactions. ``None`` means the MILP layer gets independent DGSTD
        #: boxes, as it always did.
        self.cc_uncertainty_basis: Any | None = None
        #: Per-component widening applied by the relaxation, ``{k: s_k}``.
        #: Read by the problem builder, which widens ``Z_CC_k`` to
        #: ``±(ci_factor + s_k)``.
        self.cc_component_slack: dict[int, float] = {}
        #: Diagnostics from the last correlated build, for provenance.
        self.cc_basis_report: dict[str, Any] = {}
        #: Half-width of the ``DGSTD`` bracket in units of σ. ``None`` uses
        #: ``DG_UNC_CI_FACTOR`` (1.96). It also sets the ``±`` bound on the
        #: shared ``z`` variables and is read by the σ / bracket drop rule, so
        #: one number governs all three and they cannot drift apart.
        self.dg_unc_ci_factor: float | None = None

        # Call _initialize_compartment_thermo_conditions again AFTER super().__init__
        # This ensures that if the model was created new (not from an existing id_or_model),
        # or if compartments were added by super().__init__, they all get initialized.
        # The method uses setdefault, so it's safe to call multiple times.
        self._initialize_compartment_thermo_conditions()

        if custom_thermo_data:
            self.load_thermo_data_from_dict(custom_thermo_data)

        logger.info(f"ThermoModel '{self.id}' initialized.")

    def _initialize_compartment_thermo_conditions(self) -> None:
        default_ph = DEFAULT_COMPARTMENT_PH
        default_ionic_strength = DEFAULT_COMPARTMENT_IONIC_STRENGTH_M  # Molar
        default_potential = DEFAULT_COMPARTMENT_POTENTIAL_MV  # mV

        # Ensure all model compartments have default thermo conditions
        for comp_id in list(self.compartments.keys()):  # Iterate over a copy
            self.compartment_ph.setdefault(comp_id, default_ph)
            self.compartment_ionic_strength.setdefault(comp_id, default_ionic_strength)
            self.compartment_potential_mv.setdefault(comp_id, default_potential)
            if comp_id not in self.compartment_log_concentration_bounds:
                self.compartment_log_concentration_bounds[comp_id] = (
                    self.min_log_concentration,  # Use global model default
                    self.max_log_concentration,  # Use global model default
                )

        # Also ensure any compartments mentioned in user-provided thermo dicts (but not yet in model.compartments)
        # get added to model.compartments and initialized here.
        all_user_thermo_comps = (
            set(self.compartment_ph.keys())
            | set(self.compartment_ionic_strength.keys())
            | set(self.compartment_potential_mv.keys())
            | set(self.compartment_log_concentration_bounds.keys())
        )
        for comp_id in all_user_thermo_comps:
            if comp_id not in self.compartments:
                self.compartments[comp_id] = comp_id  # Add to model's compartment list
            # Set defaults if not already present from user input
            self.compartment_ph.setdefault(comp_id, default_ph)
            self.compartment_ionic_strength.setdefault(comp_id, default_ionic_strength)
            self.compartment_potential_mv.setdefault(comp_id, default_potential)
            if comp_id not in self.compartment_log_concentration_bounds:
                self.compartment_log_concentration_bounds[comp_id] = (
                    self.min_log_concentration,
                    self.max_log_concentration,
                )

    def load_thermo_data_from_thermodb_file(self, filepath: str | Path) -> None:
        logger.info(f"Loading thermodynamic data from .thermodb file: {filepath}")
        thermo_data_dict = load_thermodb_to_dict(filepath)
        self.load_thermo_data_from_dict(thermo_data_dict)

    def load_thermo_data_from_dict(self, thermo_data: ThermoDataDict) -> None:
        db_name = thermo_data.get("name", "custom_thermo_db")
        self.thermo_db_units = thermo_data.get("units", "kj/mol").lower()
        if self.thermo_db_units not in ["kj/mol", "kcal/mol"]:
            msg = f"Unsupported units '{self.thermo_db_units}' in thermo_data."
            raise ThermodynamicDataError(msg)

        metabolites_raw_data = thermo_data.get("metabolites", {})
        if not isinstance(metabolites_raw_data, dict):
            msg = "Metabolites data in thermo_data must be a dictionary."
            raise ThermodynamicDataError(msg)

        loaded_count = 0
        for seed_id, data in metabolites_raw_data.items():
            if not isinstance(data, dict):
                logger.warning(
                    f"Skipping invalid data for SEED ID '{seed_id}'. Not a dict."
                )
                continue
            mtd = MetaboliteThermoData(
                id=data.get("id", seed_id),
                dg0_f=data.get("deltaGf_std"),
                dg0_f_uncertainty=data.get("deltaGf_err"),
                pkas=data.get("pKa", []),
                charge_reference=data.get("charge_std"),
                num_protons_reference=data.get("nH_std"),
                formula=data.get("formula"),
                mass=data.get("mass_std"),
                custom_data={
                    "original_db_error": data.get("error"),
                    "struct_cues": data.get("struct_cues"),
                    # Component-Contribution vector x, for the correlated
                    # ΔG′° uncertainty path (thermo/cc_basis.py). Absent from
                    # thermo JSONs built before 2026-08, in which case only
                    # the scalar quadrature path is available.
                    "cc_compound_vector": data.get("cc_compound_vector"),
                    "cc_vector_status": data.get("cc_vector_status"),
                    # eQuilibrator's microspecies table. Present routes the
                    # metabolite to the microspecies transform; absent leaves
                    # it on the legacy pKa ladder. Absent from thermo JSONs
                    # built before 2026-08 and from every
                    # ``stoika-convert-thermodb`` (SEED/GCM) database,
                    # which is the supported legacy route, not a degraded one.
                    "microspecies": data.get("microspecies"),
                    "microspecies_status": data.get("microspecies_status"),
                },
            )
            self._metabolite_thermo[mtd.id] = mtd
            loaded_count += 1
        # Provenance for the stored compound vectors. Held as-is; callers that
        # intend to USE the vectors must run
        # ``thermo.cc_basis.check_basis_compatibility`` against it first.
        self.cc_basis_provenance = thermo_data.get("cc_basis")
        # Provenance for the stored microspecies tables. ``None`` means the
        # loaded data carries none, so every metabolite will take the pKa
        # ladder — check it before claiming a model was transformed by
        # eQuilibrator's own route.
        self.microspecies_provenance = thermo_data.get("microspecies_source")
        self.thermo_db_conditions = thermo_data.get("conditions") or {}
        units_info = f"(units: {self.thermo_db_units})"
        logger.info(
            f"Loaded raw thermodynamic data for {loaded_count} metabolite species "
            f"from '{db_name}' {units_info}."
        )
        self._thermo_data_loaded = True
        self._thermo_problem_dirty = True
        self._solver_problem_dirty = True

    def load_lexicon_and_compartment_data(
        self,
        lexicon_filepath: str | None = None,
        compartment_data_filepath: str | None = None,
        *,
        strict_compartment_coverage: bool = False,
    ) -> None:
        """Load the compartment-curation file and/or the metabolite lexicon.

        Parameters
        ----------
        strict_compartment_coverage:
            When ``True``, *any* compartment that holds metabolites but is
            absent from the curation file raises ``ModelError``. When
            ``False`` (default) such a gap is reported at ``ERROR`` level and
            the run continues on the engine defaults for those compartments.
            A curation file that matches **no** occupied compartment at all
            raises in both modes -- see ``_evaluate_compartment_coverage``.
        """
        if compartment_data_filepath:
            self._load_compartment_data(
                compartment_data_filepath,
                strict_coverage=strict_compartment_coverage,
            )
        if lexicon_filepath:
            self._load_lexicon_data(lexicon_filepath)

    def _normalize_id_for_lexicon(
        self, model_met_id: str, model_compartment_suffixes: List[str]
    ) -> list[str]:
        base_forms = {model_met_id}
        sorted_comp_suffixes = sorted(
            list(set(model_compartment_suffixes)), key=len, reverse=True
        )
        temp_id_for_stripping = model_met_id
        for suffix in sorted_comp_suffixes:
            if temp_id_for_stripping.endswith(suffix):
                stripped_id = temp_id_for_stripping[: -len(suffix)].strip("_")
                if stripped_id:
                    base_forms.add(stripped_id)
                break
        all_generated_candidates = set()
        for base_id in list(base_forms):
            current_processing_set = {base_id}
            new_from_double_underscore = set()
            for an_id in list(current_processing_set):
                if "__" in an_id:
                    new_from_double_underscore.add(an_id.replace("__", "-"))
            current_processing_set.update(new_from_double_underscore)
            new_from_stereo = set()
            patterns = [
                ("__D_", "-D-"),
                ("_D_", "-D-"),
                ("__L_", "-L-"),
                ("_L_", "-L-"),
                ("__R_L_", "-R-L-"),
                ("_R_L_", "-R-L-"),
                ("__S_", "-S-"),
                ("_S_", "-S-"),
                ("__R_", "-R-"),
                ("_R_", "-R-"),
                ("_L", "-L"),
                ("_D", "-D"),
                ("_R", "-R"),
                ("_S", "-S"),
            ]
            for an_id_for_stereo in list(current_processing_set):
                temp_id_stereo = an_id_for_stereo
                for old, new in patterns:
                    if old in temp_id_stereo:
                        new_from_stereo.add(temp_id_stereo.replace(old, new))
            current_processing_set.update(new_from_stereo)
            new_from_single_underscore = set()
            for an_id_for_hyphen in list(current_processing_set):
                if "_" in an_id_for_hyphen:
                    if not any(
                        patt in an_id_for_hyphen
                        for patt in ["-D-", "-L-", "-R-", "-S-"]
                    ):
                        new_from_single_underscore.add(
                            an_id_for_hyphen.replace("_", "-")
                        )
                    else:
                        id_hyphenated = an_id_for_hyphen.replace("_", "-")
                        if id_hyphenated != an_id_for_hyphen:
                            new_from_single_underscore.add(id_hyphenated)
            current_processing_set.update(new_from_single_underscore)
            all_generated_candidates.update(current_processing_set)
        ordered_final_candidates = []

        def add_if_new_and_valid(item_id_str, lst_to_add_to):
            if item_id_str and item_id_str not in lst_to_add_to:
                lst_to_add_to.append(item_id_str)

        add_if_new_and_valid(model_met_id, ordered_final_candidates)
        primary_stripped_id_found = None
        temp_id_for_stripping_recheck = model_met_id
        for suffix in sorted_comp_suffixes:
            if temp_id_for_stripping_recheck.endswith(suffix):
                primary_stripped_id_found = temp_id_for_stripping_recheck[
                    : -len(suffix)
                ].strip("_")
                if primary_stripped_id_found:
                    add_if_new_and_valid(
                        primary_stripped_id_found, ordered_final_candidates
                    )
                break
        remaining_to_add = sorted(
            list(all_generated_candidates - set(ordered_final_candidates))
        )
        for cand in remaining_to_add:
            add_if_new_and_valid(cand, ordered_final_candidates)
        logger.debug(
            f"Metabolite '{model_met_id}': Final ordered lexicon lookup candidates: {ordered_final_candidates}"
        )
        return ordered_final_candidates

    def _occupied_compartments(self) -> Dict[str, int]:
        """Compartments that actually hold metabolites, with their counts.

        These are the only compartments whose thermodynamic conditions can
        affect a single number in the problem. A curated entry on any other
        compartment has no effect.
        """
        counts: Dict[str, int] = {}
        for met in self.metabolites:
            comp = getattr(met, "compartment", None)
            key = comp if comp else ""
            counts[key] = counts.get(key, 0) + 1
        return counts

    def report_uncurated_compartment_conditions(self) -> Dict[str, Any] | None:
        """Name the compartments running on engine defaults, loudly.

        Finding **F2** of ``docs/strata/methods_thermo_generation.md`` §7.1.
        When no curation file is loaded at all, every compartment silently
        takes pH 7.0, I 0.15 M and psi **0.0 mV**. Uniform psi makes the
        electrical work

            W_el = F * sum_i nu_i z_i psi_c(i)

        identically zero on **every** reaction in the model, transport
        included -- and a zero is indistinguishable from a correctly computed
        zero, so nothing downstream can detect it. Uniform pH likewise
        collapses the proton-bath term to zero on every reaction, by the
        model's own hydrogen mass balance.

        Three outcomes, mirroring ``_evaluate_compartment_coverage``:

        * **a file was loaded** -- that method already reported the coverage,
          named every uncovered id and raised when nothing landed. Nothing to
          add, so this returns its report unchanged and stays quiet.
        * **no file, and more than one occupied compartment** -- WARNING naming
          every compartment, its metabolite count and the defaults now in
          force. This is the case that produced nine models' worth of results
          at psi = 0 mV.
        * **no file, and one occupied compartment** -- INFO. There is no
          membrane to cross, so psi cannot enter any reaction; only pH and
          ionic strength are affected, and both are then uniform.

        PROPOSED, NOT IMPLEMENTED -- an owner decision, with its cost measured
        so it can be taken on evidence rather than on taste. The natural
        escalation is: **raise** when a thermodynamic database IS supplied, the
        model has more than one occupied compartment, and no curation matched.
        Asking for thermodynamics on a multi-compartment model and accepting
        psi = 0 mV everywhere is not a thing anyone chooses deliberately.

        Measured over every run in ``configs/`` on 2026-08-09: 116 runs split
        cleanly into 84 that supply BOTH a thermodynamic database and a
        compartment file, and 32 that supply NEITHER (the four declared
        FBA-as-TFBA configs). Zero runs supply a database without a compartment
        file. So the proposed error would break **nothing that runs today**.
        The broader form -- raise whenever a multi-compartment model has no
        curation, database or not -- would break exactly those 32 and would
        need its own declaration alongside ``allow_fba_as_tfba``. The narrow
        form is the one worth taking.

        Returns the record it logged, and leaves it on
        ``compartment_conditions_report`` so a caller can put it in a manifest.
        The record matters more than the log line here: ``stoika``'s library
        loggers carry no handler of their own, and only
        a separate workflow and ``model_setup.medium_setup``
        attach one -- so a WARNING raised in this module reaches a workflow run's
        log file only if that run echoes it. Measured: the pre-existing
        partial-coverage ERROR in ``_evaluate_compartment_coverage`` does not
        appear in a workflow run log for exactly this reason.
        """
        if self.compartment_curation_coverage is not None:
            self.compartment_conditions_report = self.compartment_curation_coverage
            return self.compartment_curation_coverage

        occupied = self._occupied_compartments()
        if not occupied:
            self.compartment_conditions_report = None
            return None

        record: Dict[str, Any] = {
            "filepath": None,
            "curated_keys": [],
            "occupied_compartments": dict(sorted(occupied.items())),
            "covered": [],
            "uncovered": dict(sorted(occupied.items())),
            "curated_but_empty": [],
            "defaults_in_force": {
                "pH": DEFAULT_COMPARTMENT_PH,
                "ionic_strength_M": DEFAULT_COMPARTMENT_IONIC_STRENGTH_M,
                "potential_mV": DEFAULT_COMPARTMENT_POTENTIAL_MV,
            },
        }
        self.compartment_conditions_report = record

        resolved_psi = {c: self.compartment_potential_mv.get(c) for c in occupied}
        uniform_psi = len(set(resolved_psi.values())) <= 1

        if len(occupied) <= 1:
            logger.info(
                "No compartment curation file was loaded for model '%s'. Its "
                "single occupied compartment %s runs on the engine defaults "
                "pH=%s, I=%s M, potential=%s mV. With one compartment there is "
                "no membrane to cross, so the electrical term cannot enter any "
                "reaction; pH and ionic strength are uniform by construction.",
                self.id,
                sorted(occupied),
                DEFAULT_COMPARTMENT_PH,
                DEFAULT_COMPARTMENT_IONIC_STRENGTH_M,
                DEFAULT_COMPARTMENT_POTENTIAL_MV,
            )
            return record

        # WHAT THIS CAN AND CANNOT SEE.
        # `compartment_curation_coverage is None` means the file was not read
        # IN THIS PROCESS. It does NOT mean the model is uncurated: a model
        # reloaded from a checkpoint carries its conditions in the artifact and
        # arrives here with coverage None. Measured 2026-08-18 on iML1515: the
        # warning fired immediately after `Loaded checkpoint: model_setup`
        # while psi(c) = -150 mV was present and 304 of 833 transport reactions
        # carried a NON-ZERO electrochemical term.
        #
        # The previous text asserted "the electrochemical term is IDENTICALLY
        # ZERO on every transport reaction" without checking, using
        # `uniform_psi` only to append a hedge. That claim sent a reader
        # hunting a physics defect that did not exist. So the two cases are now
        # separated, and the strong claim is made only when it has been
        # verified.
        if uniform_psi:
            logger.warning(
                "NO COMPARTMENT CURATION FILE was loaded for model '%s' and its "
                "%d occupied compartments %s ALL share one potential (%s mV), so "
                "the electrochemical term F*sum(nu*z*psi) IS identically zero on "
                "every transport reaction — and a zero from a uniform potential "
                "is indistinguishable from a correctly computed one. Supply "
                "data/compartment_data/<organism>.json (cited per "
                "docs/compartment_data_sources.md) via compartment_data_filepath "
                "/ --compartment-data. Resolved potentials: %s.",
                self.id, len(occupied), dict(sorted(occupied.items())),
                DEFAULT_COMPARTMENT_POTENTIAL_MV, resolved_psi,
            )
        else:
            logger.info(
                "No compartment curation file was read IN THIS PROCESS for model "
                "'%s', but its %d occupied compartments %s carry NON-UNIFORM "
                "potentials %s, so the conditions were inherited from the loaded "
                "artifact and the electrochemical term is NOT zero. This is the "
                "normal state after a checkpoint reload. pH %s, ionic strength "
                "%s.",
                self.id, len(occupied), dict(sorted(occupied.items())),
                resolved_psi,
                {c: self.compartment_ph.get(c) for c in sorted(occupied)},
                {c: self.compartment_ionic_strength.get(c) for c in sorted(occupied)},
            )

        record["resolved_potential_mV"] = resolved_psi
        record["uniform_potential"] = uniform_psi
        # `inherited_curated` is the state the old wording could not express.
        record["provenance_state"] = (
            "uncurated_uniform_default" if uniform_psi else "inherited_curated")
        record["electrochemical_term_identically_zero"] = uniform_psi

        return record

    def _resolve_compartment_keys_case_insensitively(
        self, comp_data_from_json: Dict[str, Dict[str, Any]]
    ) -> Dict[str, Dict[str, Any]]:
        """Re-key curation entries onto model compartments differing only in case.

        Deliberately narrow. Only an **exact, unambiguous case-folded match**
        of the identifier is accepted: JSON key ``'c'`` onto model compartment
        ``'C'``, and only when exactly one model compartment case-folds to that
        key. Names are never consulted, because curated names are free text
        ("Extracellular (M9 medium)") and a name-based match would land on some
        compartments and not others -- leaving a partly-curated model, which is
        the failure this whole check exists to prevent. A mismatch that cannot
        be resolved this way is reported, not guessed at.
        """
        unmatched = [k for k in comp_data_from_json if k not in self.compartments]
        if not unmatched:
            return comp_data_from_json

        by_casefold: Dict[str, List[str]] = {}
        for comp_id in self.compartments:
            by_casefold.setdefault(str(comp_id).casefold(), []).append(str(comp_id))

        translation: Dict[str, str] = {}
        for json_key in unmatched:
            candidates = by_casefold.get(str(json_key).casefold(), [])
            if len(candidates) == 1:
                translation[json_key] = candidates[0]
            elif len(candidates) > 1:
                logger.error(
                    "Compartment curation key %r case-folds onto several model "
                    "compartments %s. Refusing to guess; %r is left uncurated.",
                    json_key,
                    sorted(candidates),
                    json_key,
                )

        if not translation:
            return comp_data_from_json

        logger.warning(
            "Compartment curation keys re-mapped onto the model by an "
            "unambiguous case-insensitive identifier match: %s. Rename the "
            "model's compartments or the curation file's keys to make this "
            "explicit.",
            {k: v for k, v in sorted(translation.items())},
        )

        remapped: Dict[str, Dict[str, Any]] = {}
        for json_key, data in comp_data_from_json.items():
            new_key = translation.get(json_key, json_key)
            new_data = dict(data) if isinstance(data, dict) else data
            if isinstance(new_data, dict) and isinstance(
                new_data.get("membranePot"), dict
            ):
                new_data["membranePot"] = {
                    translation.get(dest, dest): val
                    for dest, val in new_data["membranePot"].items()
                }
            remapped[new_key] = new_data
        return remapped

    @staticmethod
    def _compartment_coverage_error(msg: str) -> ModelError:
        """A ``ModelError`` tagged as a coverage failure, not a file failure.

        Callers that legitimately tolerate a missing or unreadable curation
        file still must not tolerate one that loaded and applied to nothing,
        so the two are told apart by ``err.compartment_coverage_failure``.
        """
        err = ModelError(msg)
        err.compartment_coverage_failure = True  # type: ignore[attr-defined]
        return err

    def _evaluate_compartment_coverage(
        self,
        filepath: str,
        curated_keys: Iterable[str],
        *,
        strict_coverage: bool,
    ) -> None:
        """Report -- and where warranted refuse -- a curation that did not land.

        Three distinct outcomes, because they carry very different weight:

        * **Nothing landed.** The file names compartments and the model holds
          metabolites, but not one occupied compartment is curated. Every
          compartment is on the engine defaults, so every transport reaction
          has lost its z.F.dPsi term. Raises, in both strict and lenient mode:
          a curation file that matches nothing is a configuration error, and
          the way to ask for engine defaults is to pass no file at all.
        * **Some landed, some did not.** Legitimate for a model carrying a
          minor compartment the organism-level file does not describe (CHO
          iCHO2441's single-metabolite ``sv``). Reported at ERROR level naming
          each gap, its metabolite count and the defaults now in force.
          Raises only under ``strict_coverage``.
        * **A curated key holds no metabolites.** The entry has no effect.
          Legitimate when one organism file serves several models (``e_coli``
          curates ``p``; ``e_coli_core`` has no periplasm). Reported at
          WARNING level.
        """
        curated = {str(k) for k in curated_keys}
        occupied = self._occupied_compartments()
        self.compartment_curation_coverage = {
            "filepath": str(filepath),
            "curated_keys": sorted(curated),
            "occupied_compartments": dict(sorted(occupied.items())),
            "covered": sorted(c for c in occupied if c in curated),
            "uncovered": dict(sorted((c, n) for c, n in occupied.items() if c not in curated)),
            "curated_but_empty": sorted(curated - set(occupied)),
        }
        cov = self.compartment_curation_coverage
        # Same key the no-file path writes, so a caller has one place to look
        # for "what conditions did this model end up on, and from where".
        self.compartment_conditions_report = cov

        if not occupied:
            logger.debug(
                "Compartment coverage not evaluated for %s: the model holds no "
                "metabolites yet.",
                filepath,
            )
            return

        if cov["curated_but_empty"]:
            logger.warning(
                "Compartment curation from %s names %s, which hold no "
                "metabolites in model '%s'. Those entries have no effect on "
                "any constraint; they were added to the compartment list only "
                "so the potential derivation can reference them.",
                filepath,
                cov["curated_but_empty"],
                self.id,
            )

        if not cov["uncovered"]:
            logger.info(
                "Compartment curation from %s covers all %d compartment(s) "
                "holding metabolites: %s.",
                filepath,
                len(cov["covered"]),
                cov["covered"],
            )
            return

        blank = "" in cov["uncovered"]
        consequence = (
            f"They keep the engine defaults pH={DEFAULT_COMPARTMENT_PH}, "
            f"I={DEFAULT_COMPARTMENT_IONIC_STRENGTH_M} M, "
            f"potential={DEFAULT_COMPARTMENT_POTENTIAL_MV} mV, so every "
            f"transport reaction crossing them loses its electrochemical "
            f"(z*F*dPsi) term and their metabolite pins move with the pH."
        )
        detail = (
            f"Compartment curation from '{filepath}' does not cover every "
            f"compartment holding metabolites in model '{self.id}'. "
            f"Curated keys: {cov['curated_keys']}. "
            f"Uncovered (compartment -> metabolites): {cov['uncovered']}. "
            f"{consequence}"
        )
        if blank:
            detail += (
                " One uncovered compartment has an EMPTY id, which means the "
                "model file left `compartment` unset on those metabolites; "
                "repair the model before curating it."
            )

        if not cov["covered"]:
            msg = (
                f"{detail} NOT ONE curated compartment holds a metabolite, so "
                f"the curation landed nowhere. Refusing to continue: rename "
                f"the model's compartments to the file's keys, add correctly "
                f"keyed entries to the file, or pass no compartment file at "
                f"all if the engine defaults are what you want."
            )
            logger.error(msg)
            raise self._compartment_coverage_error(msg)

        if strict_coverage:
            msg = f"{detail} strict_compartment_coverage=True, so this is fatal."
            logger.error(msg)
            raise self._compartment_coverage_error(msg)

        logger.error(
            "%s Continuing because strict_compartment_coverage=False; pass "
            "True to make this fatal.",
            detail,
        )

    def _load_compartment_data(
        self, filepath: str, *, strict_coverage: bool = False
    ) -> None:
        resolved_keys: List[str] = []
        try:
            with open(filepath, encoding="utf-8") as f:
                comp_data_from_json: Dict[str, Dict[str, Any]] = json.load(f)

            comp_data_from_json = self._resolve_compartment_keys_case_insensitively(
                comp_data_from_json
            )
            resolved_keys = list(comp_data_from_json)

            for comp_id_json in comp_data_from_json:
                if comp_id_json not in self.compartments:
                    logger.warning(
                        f"Compartment '{comp_id_json}' from compartment_data.json is not one of the "
                        f"model's compartments {sorted(self.compartments)}. Registering it as an "
                        f"additional compartment named "
                        f"'{comp_data_from_json[comp_id_json].get('name', comp_id_json)}' so its "
                        f"conditions can be recorded -- but it holds no metabolites unless the model "
                        f"already had one by that id, so its curated values may constrain nothing. "
                        f"Coverage is reported once loading completes."
                    )
                    self.compartments[comp_id_json] = comp_data_from_json[
                        comp_id_json
                    ].get("name", comp_id_json)
            self._initialize_compartment_thermo_conditions()

            for comp_id, data in comp_data_from_json.items():
                if comp_id not in self.compartments:
                    logger.warning(
                        f"Compartment '{comp_id}' from JSON data somehow not in model after pre-check. Skipping."
                    )
                    continue

                if "pH" in data:
                    self.compartment_ph[comp_id] = float(data["pH"])

                if "ionicStr" in data:
                    self.compartment_ionic_strength[comp_id] = float(data["ionicStr"])
                    if (
                        isinstance(data["ionicStr"], str)
                        and "mV" in data["ionicStr"].lower()
                    ):
                        logger.warning(
                            f"Compartment '{comp_id}': 'ionicStr' value '{data['ionicStr']}' "
                            f"contains 'mV' in JSON, but interpreting as Molar for calculations."
                        )

                if "potential" in data:
                    self.compartment_potential_mv[comp_id] = float(data["potential"])
                    logger.debug(
                        f"Compartment {comp_id}: Set absolute potential_mv directly to {data['potential']} from JSON."
                    )

                c_min_molar = data.get("c_min")
                c_max_molar = data.get("c_max")

                current_ln_min, current_ln_max = (
                    self.compartment_log_concentration_bounds.get(
                        comp_id,
                        (self.min_log_concentration, self.max_log_concentration),
                    )
                )
                new_ln_min, new_ln_max = current_ln_min, current_ln_max

                if c_min_molar is not None:
                    try:
                        c_min_val = float(c_min_molar)
                        if c_min_val > EPSILON:
                            new_ln_min = math.log(c_min_val)
                        else:
                            logger.warning(
                                f"Compartment {comp_id} has c_min ({c_min_val}) <= {EPSILON}. "
                                f"Using existing/default min_log_concentration ({new_ln_min:.3f} ln(M))."
                            )
                    except (ValueError, TypeError):
                        logger.warning(
                            f"Invalid c_min value '{c_min_molar}' for compartment {comp_id}. "
                            f"Using existing/default ({new_ln_min:.3f} ln(M))."
                        )

                if c_max_molar is not None:
                    try:
                        c_max_val = float(c_max_molar)
                        if c_max_val > EPSILON:
                            new_ln_max = math.log(c_max_val)
                        else:
                            logger.warning(
                                f"Compartment {comp_id} has c_max ({c_max_val}) <= {EPSILON}. "
                                f"Using existing/default max_log_concentration ({new_ln_max:.3f} ln(M))."
                            )
                    except (ValueError, TypeError):
                        logger.warning(
                            f"Invalid c_max value '{c_max_molar}' for compartment {comp_id}. "
                            f"Using existing/default ({new_ln_max:.3f} ln(M))."
                        )

                if new_ln_min <= new_ln_max - EPSILON:
                    self.compartment_log_concentration_bounds[comp_id] = (
                        new_ln_min,
                        new_ln_max,
                    )
                    if (
                        abs(new_ln_min - current_ln_min) > EPSILON
                        or abs(new_ln_max - current_ln_max) > EPSILON
                    ):
                        logger.info(
                            f"Set LC bounds for compartment '{comp_id}' to [{new_ln_min:.3f}, {new_ln_max:.3f}] ln(M) from JSON."
                        )
                else:
                    logger.warning(
                        f"Derived LC bounds for {comp_id} inconsistent ([{new_ln_min:.3f}, {new_ln_max:.3f}]). "
                        f"Kept existing/default: [{current_ln_min:.3f}, {current_ln_max:.3f}] ln(M)."
                    )

            REFERENCE_COMPARTMENT_ID = self.POTENTIAL_REFERENCE_COMPARTMENT_ID
            if REFERENCE_COMPARTMENT_ID in self.compartment_potential_mv:
                if self.compartment_potential_mv[REFERENCE_COMPARTMENT_ID] != 0.0:
                    ref_comp_data_json = comp_data_from_json.get(
                        REFERENCE_COMPARTMENT_ID, {}
                    )
                    if (
                        "potential" not in ref_comp_data_json
                    ):  # Only warn if not explicitly set to non-zero
                        logger.warning(
                            f"Reference compartment '{REFERENCE_COMPARTMENT_ID}' potential is "
                            f"{self.compartment_potential_mv[REFERENCE_COMPARTMENT_ID]:.1f} mV (not 0.0) and was not "
                            f"set by a direct 'potential' key in JSON. Potentials derived from 'membranePot' "
                            f"will be relative to this value. For absolute potentials assuming V_e=0, "
                            f"ensure 'e' has `\"potential\": 0.0` or it defaults to 0 if no direct potential is given for it."
                        )
            elif REFERENCE_COMPARTMENT_ID in self.compartments:
                self.compartment_potential_mv[REFERENCE_COMPARTMENT_ID] = 0.0
                logger.info(
                    f"Defaulted potential of reference compartment '{REFERENCE_COMPARTMENT_ID}' to 0.0 mV as it was not specified."
                )
            else:
                logger.warning(
                    f"Reference compartment '{REFERENCE_COMPARTMENT_ID}' for potential derivation "
                    "not found in model's compartment list. Cannot reliably derive potentials from 'membranePot'."
                )

            # A membranePot table states DIFFERENCES, so it pins absolute
            # potentials only if those differences agree with one another. The
            # previous implementation relaxed towards agreement and OVERWROTE
            # on conflict, so a contradictory table never failed: it settled on
            # whichever value was written last, which depended on dictionary
            # order. Two builds of the same file resolved to -300 mV and
            # +300 mV. Resolution is now one deterministic walk, and a revisit
            # that disagrees is a contradiction rather than an update.
            self._resolve_compartment_potentials(comp_data_from_json)

            # Final log of all conditions
            logger.info(f"Final compartment pH conditions: {self.compartment_ph}")
            logger.info(
                f"Final compartment ionic strengths (M): {self.compartment_ionic_strength}"
            )
            logger.info(
                f"Final compartment potentials (mV): {self.compartment_potential_mv}"
            )
            logger.info(
                f"Final compartment log-concentration bounds (ln(M)): {self.compartment_log_concentration_bounds}"
            )

            self._thermo_problem_dirty = True

        except FileNotFoundError as e:
            msg = f"Compartment data file not found: {filepath}"
            raise ModelError(msg) from e
        except PermissionError as e:
            msg = f"Permission denied for compartment data: {filepath}"
            raise ModelError(msg) from e
        except json.JSONDecodeError as e:
            msg = f"Invalid JSON in compartment data: {filepath}"
            raise ModelError(msg) from e
        except CompartmentPotentialError:
            # Not a file-loading failure: the file parsed and its numbers were
            # read. Wrapping it below would re-label impossible physics as a
            # bad file, and would drop the tag that makes callers propagate it.
            raise
        except Exception as e:
            msg = f"Error loading compartment data from {filepath}: {e}"
            logger.error(msg, exc_info=True)
            raise ModelError(msg) from e

        # Deliberately outside the try/except: this is not a file-loading
        # failure, it is a report on whether the file that loaded fine
        # actually applied to anything. Wrapping it above would re-label a
        # coverage error as a parse error.
        self._evaluate_compartment_coverage(
            filepath, resolved_keys, strict_coverage=strict_coverage
        )

    #: The compartment the derived potential field is anchored to, at 0 mV
    #: unless it carries an explicit ``potential``.
    POTENTIAL_REFERENCE_COMPARTMENT_ID = "e"

    def _potential_reference_compartment(self) -> Optional[str]:
        """The model's own key for the reference compartment, or ``None``.

        Compartment curation keys are remapped onto the model by a case-folded
        identifier match, so a model whose compartments are ``C``/``E`` gets its
        ``e`` curation applied to ``E``. The reference has to follow the same
        rule or the field ends up unanchored on exactly those models.
        """
        wanted = self.POTENTIAL_REFERENCE_COMPARTMENT_ID
        if wanted in self.compartments:
            return wanted
        matches = [c for c in self.compartments if c.casefold() == wanted.casefold()]
        return matches[0] if len(matches) == 1 else None

    #: Two potentials that differ by less than this (mV) are the same value.
    #: Generous next to float noise, tight next to any real membrane potential.
    POTENTIAL_AGREEMENT_TOLERANCE_MV = 1e-6

    def _resolve_compartment_potentials(self, comp_data_from_json: dict) -> None:
        """Derive absolute compartment potentials from the stated differences.

        ``membranePot[src][dest]`` means ``V_src - V_dest`` in this package.
        pyTFA reads the same field as ``V_dest - V_src``, so a table written for
        pyTFA states the mirrored physics here. pyTFA never needs the table to
        agree with itself because it uses each entry pairwise, per reaction, and
        never derives absolute potentials; this package does derive them, so the
        table has to define a genuine potential field.

        The walk is breadth-first from whatever is already known -- an explicit
        ``potential`` key, or the reference compartment defaulted to 0 mV -- so
        the result does not depend on dictionary order. An entry that
        contradicts an already-derived potential raises
        :class:`CompartmentPotentialError` instead of overwriting it.
        """
        from collections import deque

        tol = self.POTENTIAL_AGREEMENT_TOLERANCE_MV

        # the stated differences, restricted to compartments this model has
        stated: dict[str, dict[str, float]] = {}
        for comp_id, data in comp_data_from_json.items():
            if comp_id not in self.compartments:
                continue
            membrane_pot_data = data.get("membranePot")
            if not isinstance(membrane_pot_data, dict):
                continue
            for dest, raw in membrane_pot_data.items():
                if dest not in self.compartments or dest == comp_id:
                    continue
                try:
                    stated.setdefault(comp_id, {})[dest] = float(raw)
                except (ValueError, TypeError):
                    logger.warning(
                        f"Invalid membranePot value for {comp_id} -> {dest}; ignored."
                    )

        if not stated:
            logger.info(
                "No usable 'membranePot' entries; compartment potentials left "
                "as initialised."
            )
            return

        # V_src - V_dest = -(V_dest - V_src): a table that fails this states two
        # different values for one difference and is wrong before any walk.
        for src, row in stated.items():
            for dest, val in row.items():
                mirror = stated.get(dest, {}).get(src)
                if mirror is not None and abs(val + mirror) > tol:
                    raise CompartmentPotentialError(
                        f"'membranePot' is not antisymmetric: "
                        f"membranePot['{src}']['{dest}'] = {val:g} mV and "
                        f"membranePot['{dest}']['{src}'] = {mirror:g} mV, which "
                        f"state V_{src} - V_{dest} = {val:g} and "
                        f"= {-mirror:g} simultaneously. In this package "
                        f"membranePot[src][dest] means V_src - V_dest; pyTFA "
                        f"uses the opposite sign, so check which convention the "
                        f"file was written for."
                    )

        # Only two things count as KNOWN before the walk: a compartment given an
        # explicit 'potential', and the reference compartment, which anchors the
        # field at 0 mV. Every other entry of compartment_potential_mv is a
        # placeholder -- they are pre-initialised to 0.0, not left at None -- and
        # treating a placeholder as a fact makes every non-zero difference look
        # like a contradiction.
        anchors = {
            c
            for c, d in comp_data_from_json.items()
            if isinstance(d, dict) and "potential" in d and c in self.compartments
        }
        reference = self._potential_reference_compartment()
        if reference is not None:
            anchors.add(reference)
        if not anchors:
            # No reference and no explicit potential. The differences still
            # define the field up to a constant, and every charge-balanced
            # reaction only sees differences, so anchor deterministically on
            # the lexicographically first compartment rather than abandoning
            # the table. Say so, because an unbalanced reaction does see the
            # absolute value.
            anchors.add(sorted(stated)[0])
            logger.warning(
                "No compartment potential is anchored (no explicit 'potential' "
                f"key and no '{self.POTENTIAL_REFERENCE_COMPARTMENT_ID}' "
                f"compartment). Anchoring on '{sorted(stated)[0]}' at its "
                "initialised value; the resulting field is fixed only up to an "
                "additive constant."
            )

        known: dict[str, float] = {
            c: float(self.compartment_potential_mv.get(c) or 0.0) for c in anchors
        }
        # how each potential was reached, for a legible contradiction message
        origin: dict[str, str] = {c: "given" for c in known}

        queue = deque(sorted(known))
        while queue:
            src = queue.popleft()
            v_src = known[src]
            for dest, diff in sorted(stated.get(src, {}).items()):
                # membranePot[src][dest] = V_src - V_dest
                v_dest = v_src - diff
                if dest not in known:
                    known[dest] = v_dest
                    origin[dest] = f"{src} ({v_src:g} mV) - {diff:g} mV"
                    queue.append(dest)
                elif abs(known[dest] - v_dest) > tol:
                    raise CompartmentPotentialError(
                        f"'membranePot' does not define one consistent potential "
                        f"field. Compartment '{dest}' is {known[dest]:g} mV via "
                        f"{origin[dest]}, but membranePot['{src}']['{dest}'] = "
                        f"{diff:g} mV puts it at {v_dest:g} mV from '{src}' "
                        f"({v_src:g} mV) -- a {abs(known[dest] - v_dest):g} mV "
                        f"disagreement. Some cycle of stated differences does "
                        f"not close, so no potential field satisfies them all. "
                        f"A frequent cause is a table whose unspecified pairs "
                        f"are written as 0: a 0 is read here as 'these two "
                        f"compartments are at the same potential', not as 'not "
                        f"stated'. Give the compartments explicit 'potential' "
                        f"values if the differences cannot be made to agree."
                    )

        for comp_id, value in known.items():
            self.compartment_potential_mv[comp_id] = value

        unreached = [c for c in self.compartments if c not in known]
        if unreached:
            logger.warning(
                f"Compartments {sorted(unreached)} are not connected to any "
                f"known potential by 'membranePot'; they keep their initialised "
                f"values. Transport across them carries no electrical term."
            )

        # A field that came out uniform makes F.sum(nu_i z_i psi_i) vanish on
        # every charge-balanced reaction. That is a real answer when the file
        # says so, and a silent catastrophe when it does not.
        spread = max(known.values()) - min(known.values()) if known else 0.0
        if spread <= tol and any(abs(v) > tol
                                 for row in stated.values() for v in row.values()):
            raise CompartmentPotentialError(
                f"'membranePot' resolved to a uniform potential "
                f"({next(iter(known.values())):g} mV everywhere) even though it "
                f"states non-zero differences. The electrical work term "
                f"F*sum(nu_i z_i psi_i) would be identically zero on every "
                f"charge-balanced reaction in the model, silently removing the "
                f"membrane contribution. Resolved: {known}."
            )
        logger.info(f"Resolved compartment potentials (mV): {known}")

    def _load_lexicon_data(self, filepath: str) -> None:
        try:
            lexicon_df = pd.read_csv(filepath, index_col=0)
            logger.info(
                f"Applying lexicon from {filepath} to metabolite annotations..."
            )

            # Prepare a list of model compartment suffixes (e.g., "_c_", "_e_", "_er_")
            # This assumes compartment IDs in the model are single letters.
            # If they are longer (e.g., "_cytosol"), this needs adjustment.
            # The unification process adds a trailing underscore if not present.
            model_comp_suffixes_for_stripping = [
                f"_{comp_id}_" for comp_id in self.compartments
            ] + [
                f"_{comp_id}" for comp_id in self.compartments
            ]  # Also try without trailing underscore
            # Remove duplicates and sort by length to strip longer ones first (e.g. _ce before _c)
            model_comp_suffixes_for_stripping = sorted(
                list(set(model_comp_suffixes_for_stripping)), key=len, reverse=True
            )

            # Create a map of normalized lexicon index keys to original lexicon index keys
            # This helps if lexicon keys themselves have variations like "glc-D" vs "glc__D"
            normalized_lexicon_keys_map: Dict[str, str] = {}
            for lex_idx_orig in lexicon_df.index:
                # Normalize the lexicon's own index keys
                # For now, a simple hyphen replacement might be enough for lexicon keys themselves
                # or rely on the lexicon being clean.
                # For robustness, one could apply _unify_id_string to lexicon keys too.
                normalized_lex_idx = str(lex_idx_orig).replace(
                    "__", "-"
                )  # Basic normalization
                normalized_lexicon_keys_map[normalized_lex_idx] = str(lex_idx_orig)
                normalized_lexicon_keys_map[str(lex_idx_orig)] = str(
                    lex_idx_orig
                )  # ensure original is also there

            for met in self.metabolites:
                met_id_in_lexicon: str | None = (
                    None  # This will be the original lexicon index key
                )

                # Get candidate keys from the model metabolite ID, including compartment-stripped versions
                # Now pass the model's compartment suffixes
                possible_lexicon_keys_from_model_id = self._normalize_id_for_lexicon(
                    met.id, model_comp_suffixes_for_stripping
                )
                logger.debug(
                    f"Metabolite '{met.id}': Lexicon lookup candidates from model ID: {possible_lexicon_keys_from_model_id}"
                )

                for key_to_try_from_model in possible_lexicon_keys_from_model_id:
                    # 1. Direct match of (normalized) model key candidate against (normalized) lexicon keys
                    if key_to_try_from_model in normalized_lexicon_keys_map:
                        met_id_in_lexicon = normalized_lexicon_keys_map[
                            key_to_try_from_model
                        ]
                        logger.debug(
                            f"Metabolite '{met.id}' (candidate '{key_to_try_from_model}') directly matched normalized lexicon key '{met_id_in_lexicon}'."
                        )
                        break
                    # 2. Direct match of (normalized) model key candidate against original lexicon index (if lexicon_df.index wasn't pre-normalized)
                    if key_to_try_from_model in lexicon_df.index:
                        met_id_in_lexicon = key_to_try_from_model
                        logger.debug(
                            f"Metabolite '{met.id}' (candidate '{key_to_try_from_model}') directly matched original lexicon index."
                        )
                        break

                # ... (rest of the _load_lexicon_data method remains the same: preserve annotations, lookup SEED ID, etc.) ...
                # This section starts with:
                if met_id_in_lexicon:
                    # Preserve original annotations before overwriting
                    if "seed.compound" in met.annotation:
                        met.annotation["original_seed.compound"] = met.annotation.pop(
                            "seed.compound"
                        )
                    if "seed_id" in met.annotation:  # Legacy or other key
                        met.annotation["original_seed_id"] = met.annotation.pop(
                            "seed_id"
                        )

                    logger.debug(
                        f"Metabolite {met.id} (matched as {met_id_in_lexicon} in lexicon): Preserved original SEED annotations if any."
                    )

                    lexicon_seed_id_str: str | None = None
                    lexicon_column_priority = [
                        "seed.compound",
                        "seed_id",
                        "kegg.compound",
                    ]

                    for col_name in lexicon_column_priority:
                        if col_name in lexicon_df.columns:
                            val_from_lexicon = lexicon_df.loc[
                                met_id_in_lexicon, col_name
                            ]
                            if (
                                pd.notna(val_from_lexicon)
                                and str(val_from_lexicon).strip()
                            ):
                                lexicon_seed_id_str = str(val_from_lexicon).strip()
                                logger.debug(
                                    f"Metabolite {met.id}: Found '{lexicon_seed_id_str}' in lexicon column '{col_name}' for lexicon key '{met_id_in_lexicon}'."
                                )
                                break

                    if lexicon_seed_id_str:
                        parsed_ids_from_lexicon: list[str] = []
                        temp_str = lexicon_seed_id_str
                        if temp_str.startswith("[") and temp_str.endswith("]"):
                            try:
                                potential_list = json.loads(temp_str)
                                if isinstance(potential_list, list):
                                    parsed_ids_from_lexicon = [
                                        str(x).strip()
                                        for x in potential_list
                                        if x and str(x).strip()
                                    ]
                                else:
                                    parsed_ids_from_lexicon = (
                                        [str(potential_list).strip()]
                                        if str(potential_list).strip()
                                        else []
                                    )
                            except json.JSONDecodeError:
                                cleaned_str = temp_str.strip("[] ")
                                parsed_ids_from_lexicon = [
                                    s.strip().strip("'\"")
                                    for s in cleaned_str.split(",")
                                    if s.strip()
                                ]
                        # A bare comma is NOT a separator here. The value
                        # arrived as a single field from a CSV reader, which
                        # means any comma inside it was quoted -- the file's own
                        # statement that the comma is data. Databases keyed by
                        # compound name rely on that: the yETFL yeast package
                        # keys 154 of its 1,145 compounds as
                        # "phosphatidate (1-16:1, 2-18:1)" and the redHUMAN
                        # lexicon carries 298 such rows. Splitting them produced
                        # two identifiers matching nothing, so the metabolite
                        # got no dGf and every reaction touching it silently
                        # lost its Gibbs constraint. Only an explicitly
                        # bracketed value is a list; it is handled above.
                        else:
                            parsed_ids_from_lexicon = (
                                [temp_str.strip("'\"")] if temp_str.strip() else []
                            )

                        parsed_ids_from_lexicon = [
                            pid for pid in parsed_ids_from_lexicon if pid
                        ]

                        if parsed_ids_from_lexicon:
                            met.annotation["seed.compound"] = parsed_ids_from_lexicon
                            logger.info(
                                f"Lexicon OVERWRITE for {met.id}: 'seed.compound' is now {met.annotation['seed.compound']} "
                                f"(from lexicon value: '{lexicon_seed_id_str}' for lexicon key '{met_id_in_lexicon}')"
                            )
                        else:
                            logger.warning(
                                f"Lexicon entry for {met.id} (via {met_id_in_lexicon}) with value '{lexicon_seed_id_str}' parsed to empty list. 'seed.compound' not set from lexicon."
                            )
                    else:
                        logger.info(
                            f"No usable SEED ID found in lexicon columns {lexicon_column_priority} for {met.id} (via {met_id_in_lexicon}). 'seed.compound' not set from lexicon."
                        )
                else:
                    logger.debug(
                        f"Metabolite {met.id} not found in lexicon index (tried keys: {possible_lexicon_keys_from_model_id}). Original annotations preserved."
                    )

            self._thermo_problem_dirty = True
        except FileNotFoundError as e:
            msg = f"Lexicon file not found: {filepath}"
            raise ModelError(msg) from e
        except Exception as e:
            msg = f"Error loading or applying lexicon from {filepath}: {e}"
            logger.error(msg, exc_info=True)
            raise ModelError(msg) from e

    def _get_effective_seed_id_for_met(self, met: StoikaMetabolite) -> str | None:
        # Some thermo DBs are keyed by the BRACKET-compartment form of the model id
        # (e.g. "10fthf[c]") while the model uses UNDERSCORE compartments ("10fthf_c").
        # The CHO eQuilibrator DBs (iCHO2291/2441/3K) are bracket-keyed; without this the
        # match falls through to the BIGM_DG "undefined" sentinel for every metabolite and
        # the model ends up with ZERO ΔG variables (silently no thermodynamics). Offer the
        # bracket form as a last-resort candidate. Does nothing when the DB is keyed by SEED ids or
        # by already-underscore model ids (e.g. Recon3D), since those match earlier sources.
        bracket_form = None
        comp = getattr(met, "compartment", None)
        if comp and met.id.endswith(f"_{comp}"):
            bracket_form = f"{met.id[: -(len(comp) + 1)]}[{comp}]"
        potential_seed_sources_with_names = [
            ("lexicon-derived ('seed.compound')", met.annotation.get("seed.compound")),
            (
                "original ('original_seed.compound')",
                met.annotation.get("original_seed.compound"),
            ),
            ("original ('seed_id')", met.annotation.get("seed_id")),
            ("original ('original_seed_id')", met.annotation.get("original_seed_id")),
            ("met.id (fallback)", met.id),
            ("met.id bracket-compartment form", bracket_form),
        ]
        all_candidate_ids_tried_overall: list[str] = []
        for source_name, source_value in potential_seed_sources_with_names:
            if source_value is None:
                continue
            candidate_ids_from_this_source: list[str] = []
            if isinstance(source_value, list):
                candidate_ids_from_this_source.extend(
                    str(sid).strip() for sid in source_value if sid and str(sid).strip()
                )
            elif isinstance(source_value, str) and source_value.strip():
                candidate_ids_from_this_source.append(source_value.strip())
            all_candidate_ids_tried_overall.extend(candidate_ids_from_this_source)
            if not candidate_ids_from_this_source:
                continue
            matches_in_db_for_current_source: list[str] = []
            for s_id_candidate in candidate_ids_from_this_source:
                if s_id_candidate in self._metabolite_thermo:
                    matches_in_db_for_current_source.append(s_id_candidate)
            if matches_in_db_for_current_source:
                chosen_id = matches_in_db_for_current_source[0]
                logger.debug(
                    f"Selected SEED ID '{chosen_id}' for {met.id} from {source_name}"
                )
                if len(matches_in_db_for_current_source) > 1:
                    logger.warning(
                        f"Metabolite {met.id}: AMBIGUOUS SEED ID from {source_name}. "
                        f"Using FIRST match: '{chosen_id}'. All matches: {matches_in_db_for_current_source}."
                    )
                return chosen_id
        unique_tried = sorted(set(all_candidate_ids_tried_overall))
        logger.warning(
            f"Metabolite {met.id}: No suitable SEED ID found in _metabolite_thermo. "
            f"Tried: {unique_tried}. Annotation: {met.annotation}"
        )
        return None

    def _apply_thermo_to_metabolites(
        self, calc_dgf_func: CalcDgfFuncType, output_units: str, input_units: str
    ) -> None:
        path_counts: dict[str, int] = {}
        for met in self.metabolites:
            met.thermo = {
                "units": output_units,
                "dG0_f_original_db": None,
                "dG0_f_original_db_units": None,
                "dG_prime_o_f": BIGM_DG,
                "dG_prime_o_f_unc": BIGM_DG,
                "is_major_species_undefined": True,
                "transform_path": PATH_UNDEFINED,
            }
            effective_seed_id = self._get_effective_seed_id_for_met(met)
            if not effective_seed_id:
                path_counts[PATH_UNDEFINED] = path_counts.get(PATH_UNDEFINED, 0) + 1
                continue
            raw_met_thermo_data = self._metabolite_thermo[effective_seed_id]
            met.thermo["dG0_f_original_db"] = raw_met_thermo_data.dg0_f
            met.thermo["dG0_f_original_db_units"] = input_units
            comp_id = met.compartment
            if not comp_id:
                logger.warning(
                    f"Metabolite {met.id} (SEED: {effective_seed_id}) has no compartment. Skipping thermo."
                )
                path_counts[PATH_UNDEFINED] = path_counts.get(PATH_UNDEFINED, 0) + 1
                continue
            met_ph: float | None = self.compartment_ph.get(comp_id)
            met_ionic_strength: float | None = self.compartment_ionic_strength.get(
                comp_id
            )
            met_potential_mv: float = self.compartment_potential_mv.get(comp_id, 0.0)
            if met_ph is None or met_ionic_strength is None:
                logger.warning(
                    f"Compartment {comp_id} for {met.id} (SEED: {effective_seed_id}) lacks pH/IonicStrength. Skipping thermo."
                )
                path_counts[PATH_UNDEFINED] = path_counts.get(PATH_UNDEFINED, 0) + 1
                continue
            try:
                calc_args: dict[str, Any] = {
                    "raw_met_data": raw_met_thermo_data,
                    "ph": met_ph,
                    "ionic_strength_m": met_ionic_strength,
                    "temperature_k": self.temperature_k,
                    "potential_mv": met_potential_mv,
                    "input_dgf_units": input_units,
                    "p_mg": self.p_mg,
                    "pka_sigma": self.cc_pka_sigma,
                }
                transformed_props = calc_dgf_func(**calc_args)
                met.thermo.update(transformed_props)
                met.thermo["is_major_species_undefined"] = False
            except thermo_calc.LadderOnMicrospeciesDataError:
                # Not a per-metabolite curation failure — a routing defect that
                # would silently emit numbers off by ~37 kJ/mol RMS. Let it out.
                raise
            except Exception:
                logger.exception(
                    f"Error transforming thermo data for {met.id} (SEED: {effective_seed_id})"
                )
            path = met.thermo.get("transform_path", PATH_UNDEFINED)
            path_counts[path] = path_counts.get(path, 0) + 1

        self.thermo_transform_paths = path_counts
        logger.info(
            "Metabolite Δ_f G'° transform paths: %s (pMg=%s)",
            ", ".join(f"{k}={v}" for k, v in sorted(path_counts.items())) or "none",
            self.p_mg,
        )

    # --- correlated ΔG′° uncertainty ----------------------------------------

    def _correlated_path_enabled(self) -> bool:
        """Whether the correlated basis is used, and prove it before saying yes.

        ``use_correlated_dg_uncertainty`` is tri-state. ``None`` decides from
        the data. ``True`` demands it: if the stored vectors cannot be shown to
        match the installed Component-Contribution parameters, that is an
        error, because interpreting ``x`` against the wrong ``L_c`` succeeds
        arithmetically and produces meaningless numbers.
        """
        from stoika.thermo import cc_basis as cc

        forced = self.use_correlated_dg_uncertainty
        if forced is False:
            return False
        if forced is None and not self.cc_basis_provenance:
            # Short-circuit before touching the Component-Contribution
            # parameters at all. Auto-detection runs on every prepare, including
            # for models with no thermo data and for toy fixtures, and
            # ``load_cc_basis`` reads (or fetches) a 68 MB parameter file.
            return False
        try:
            cc.check_basis_compatibility(self.cc_basis_provenance, strict=True)
        except Exception as exc:  # noqa: BLE001 — missing basis, or a mismatch
            if forced is True:
                msg = (
                    "use_correlated_dg_uncertainty=True but the loaded thermo "
                    f"data has no usable Component-Contribution basis: {exc}"
                )
                raise ThermodynamicDataError(msg) from exc
            logger.info(
                "Correlated ΔG′° uncertainty unavailable (%s); using the scalar "
                "quadrature path.",
                exc.__class__.__name__,
            )
            return False
        return True

    def _rmse_inf_kj(self) -> float:
        """The ``rmse_inf`` the thermo data was built with.

        Must match, or the out-of-span directions are weighted differently from
        the σ values already stored beside them.
        """
        from stoika.thermo.cc_basis import DEFAULT_RMSE_INF_KJ

        stored = (self.thermo_db_conditions or {}).get("rmse_inf_kj")
        if stored is None:
            logger.warning(
                "thermo data records no rmse_inf_kj; assuming eQuilibrator's "
                "default %.0f kJ/mol.",
                DEFAULT_RMSE_INF_KJ,
            )
            return DEFAULT_RMSE_INF_KJ
        return float(stored)

    # --- save / reload ------------------------------------------------------
    #
    # The correlated block used to live only in memory. A model saved with
    # ``io.save_json_model`` and read back with ``io.load_model_from_json``
    # therefore came back with ``cc_uncertainty_basis = None`` *and* with
    # ``_thermo_data_loaded=True / _thermo_problem_dirty=False``, so every
    # downstream guard ("re-prepare if dirty or not loaded") passed it through
    # and the rebuilt MILP silently lost Z_CC / G_CC / CC_COORD / CC_DGSTD —
    # 2749 columns and 2105 rows on the E. coli instance of another workflow. Two separate
    # things had to be restored, and restoring either alone leaves the
    # correlated path off: the basis object itself, and the provenance block
    # ``_correlated_path_enabled`` gates on, which is read from the *thermo
    # database file* and is never re-read by a resumed model.

    def cc_state_to_dict(self) -> dict[str, Any]:
        """The correlated ΔG′° state, as a JSON-native block.

        Everything here is either read from the thermo database file (and so
        unavailable to a model reloaded from a model JSON) or produced by
        ``prepare_thermo_data`` / the relaxation. ``basis_present`` is recorded
        separately from ``basis`` so a reader can tell "this model had no shared
        basis" from "this file lost it".

        Deliberately **not** included: ``microspecies_provenance``. The
        microspecies tables themselves live in ``_metabolite_thermo``, which no
        model JSON carries, so restoring only the provenance would make a
        reloaded model claim eQuilibrator's transform route while a re-prepare
        actually took the pKa ladder. That is the same class of defect this
        block exists to remove, and it is not fixed by copying a flag.
        """
        from stoika.thermo.cc_basis import CC_STATE_SCHEMA_VERSION

        basis = self.cc_uncertainty_basis
        return {
            "schema_version": CC_STATE_SCHEMA_VERSION,
            "basis_present": basis is not None,
            "basis": basis.to_json_dict() if basis is not None else None,
            "basis_provenance": copy.deepcopy(self.cc_basis_provenance),
            "basis_report": copy.deepcopy(self.cc_basis_report),
            "component_slack": {
                str(k): float(v) for k, v in (self.cc_component_slack or {}).items()
            },
            "use_correlated_dg_uncertainty": self.use_correlated_dg_uncertainty,
            "sigma_floor_kj": self.cc_sigma_floor_kj,
            "pka_sigma": float(self.cc_pka_sigma),
            "dg_unc_ci_factor": self.dg_unc_ci_factor,
            # ``_rmse_inf_kj`` reads this, and it is otherwise only ever set by
            # ``load_thermo_data_from_dict``.
            "thermo_db_conditions": copy.deepcopy(self.thermo_db_conditions or {}),
        }

    def _grade_absent_cc_basis(self, *, has_block: bool) -> None:
        """Say something when a load ends with no shared ΔG′° basis.

        Called on EVERY path that leaves ``cc_uncertainty_basis`` at ``None``,
        not only when the ``cc_state`` block is missing — and that distinction
        is the whole point.

        THE BUG THIS CLOSES (found in review, 2026-08-11). The grading used to
        live inside the ``blob is None`` branch alone. A pre-block checkpoint
        therefore warned once, on its first load; but the moment the new
        exporter re-saved it, the file gained a ``cc_state`` block recording
        ``basis_present: false`` — and every load after that took the
        block-present path, found nothing to complain about, and said nothing.
        One save/load cycle silently converted "this file predates the block"
        into "this file asserts it never had a basis", while 1390 of its
        metabolites still carried Component-Contribution vectors.

        That was reachable on the very next run of another workflow:
        every checkpoint on disk predates the block, Step 1 resumes
        ``model_setup.json`` and Step 2 re-saves the derived model, so the
        laundered file would have been what every later resume read. The whole
        fix exists to make the loss announce itself; a fix that silences it
        after one cycle is worse than the defect.

        A stored ``cc_compound_vector`` means the model came from a
        Component-Contribution thermo database, which is the only way a shared
        basis is ever built. That is not proof the correlated path was on — it
        may have been deliberately off — but it is exactly the population of
        files that lost one.
        """
        n_vectors = sum(
            1
            for met in self.metabolites
            if (met.thermo or {}).get("cc_compound_vector")
        )
        if not n_vectors:
            logger.info(
                "Model JSON for '%s' restores no shared ΔG′° basis and carries "
                "no Component-Contribution vectors: the MILP will use "
                "independent DGSTD boxes.",
                self.id,
            )
            return
        logger.warning(
            "Model JSON for '%s' restores NO shared ΔG′° basis, but %d of its "
            "metabolites carry a Component-Contribution vector%s. If the model "
            "that wrote this file had a shared basis, that basis is GONE: the "
            "rebuilt MILP will have no Z_CC / G_CC columns and no CC_DGSTD "
            "rows, so ΔG′° values that should be coupled will float "
            "independently in their own boxes. Re-run the step that wrote this "
            "checkpoint to get a file that carries the block.",
            self.id,
            n_vectors,
            (
                " and the file's own 'cc_state' block asserts basis_present="
                "false, which a file laundered through one save/load cycle also "
                "does"
                if has_block
                else ", and the file predates correlated-uncertainty "
                "serialisation entirely"
            ),
        )

    def load_cc_state_from_dict(self, blob: dict[str, Any] | None) -> None:
        """Restore what :meth:`cc_state_to_dict` wrote.

        ``None`` -- a model JSON written before this block existed -- leaves the
        model exactly as it was: those files never carried the basis, and there
        is nothing here that can invent one.

        A block that *records* a basis and cannot produce one raises
        :class:`ThermodynamicDataError`. Leaving the model dirty instead was
        considered and rejected on what the callers do with it: the two
        checkpoint-resume sites of another workflow both wrap the load in
        ``except Exception`` and recompute the step, which is the correct
        repair; whereas a dirty model would be re-prepared by
        ``ProblemBuilder.build_tfba_problem``, and a re-prepare of a *reloaded*
        model runs against an empty ``_metabolite_thermo`` -- measured to
        produce a strictly smaller problem (18149 x 14007 against 24368 x
        21083) with the basis still ``None``. So the dirty flag would not
        restore the block, it would only replace a silent loss with a silent
        shrink.
        """
        from stoika.thermo.cc_basis import (
            CC_STATE_SCHEMA_VERSION,
            CCStateDecodeError,
            ReactionUncertaintyBasis,
        )

        if blob is None:
            self._grade_absent_cc_basis(has_block=False)
            return
        if not isinstance(blob, dict):
            msg = (
                f"'cc_state' in the model JSON for '{self.id}' is a "
                f"{type(blob).__name__}, not a mapping."
            )
            raise ThermodynamicDataError(msg)

        version = blob.get("schema_version")
        records_basis = bool(blob.get("basis_present", blob.get("basis") is not None))
        if version != CC_STATE_SCHEMA_VERSION:
            msg = (
                f"model JSON for '{self.id}' carries a 'cc_state' block at "
                f"schema_version {version!r}, but this build writes and reads "
                f"{CC_STATE_SCHEMA_VERSION}."
            )
            if records_basis:
                raise ThermodynamicDataError(
                    msg
                    + " The block records a shared ΔG′° uncertainty basis that "
                    "cannot be decoded here; loading it would give a model that "
                    "reports a complete thermodynamic state while its MILP is "
                    "missing the whole correlated block."
                )
            logger.warning("%s No basis is recorded, so the load continues.", msg)
            return

        if records_basis:
            try:
                self.cc_uncertainty_basis = ReactionUncertaintyBasis.from_json_dict(
                    blob.get("basis")
                )
            except CCStateDecodeError as exc:
                msg = (
                    f"model JSON for '{self.id}' records a shared ΔG′° "
                    f"uncertainty basis that cannot be restored: {exc}. Refusing "
                    "to return a model that would report a complete and "
                    "consistent thermodynamic state while its MILP silently "
                    "loses the Z_CC / G_CC columns and the CC_DGSTD rows."
                )
                raise ThermodynamicDataError(msg) from exc
        else:
            self.cc_uncertainty_basis = None
            # The block is PRESENT and says there is no basis. That is either
            # honest (a model that never had one) or laundered (a pre-block
            # checkpoint that has been through one save/load cycle, which
            # records basis_present=false while its metabolites still carry the
            # Component-Contribution vectors). The two are indistinguishable
            # from the block alone, so grade the metabolites — see
            # _grade_absent_cc_basis for why this branch used to say nothing.
            self._grade_absent_cc_basis(has_block=True)

        self.cc_basis_provenance = blob.get("basis_provenance")
        self.cc_basis_report = blob.get("basis_report") or {}
        self.cc_component_slack = {
            int(k): float(v) for k, v in (blob.get("component_slack") or {}).items()
        }
        self.use_correlated_dg_uncertainty = blob.get("use_correlated_dg_uncertainty")
        self.cc_sigma_floor_kj = blob.get("sigma_floor_kj")
        pka_sigma = blob.get("pka_sigma")
        if pka_sigma is not None:
            self.cc_pka_sigma = float(pka_sigma)
        self.dg_unc_ci_factor = blob.get("dg_unc_ci_factor")
        conditions = blob.get("thermo_db_conditions")
        if conditions:
            self.thermo_db_conditions = dict(conditions)

        basis = self.cc_uncertainty_basis
        logger.info(
            "Restored correlated ΔG′° state for '%s': basis %s, provenance %s, "
            "%d widened components, ci factor %s.",
            self.id,
            (
                f"{basis.n_reactions} reactions x k={basis.k}"
                if basis is not None
                else "absent"
            ),
            "present" if self.cc_basis_provenance else "absent",
            len(self.cc_component_slack),
            self.dg_unc_ci_factor,
        )

    def _calculate_reaction_thermodynamics(
        self,
        calc_dgr_func: CalcDgrFuncType,
        rxn: StoikaReaction,
        *,
        correlated: bool = False,
        correlated_details: dict[str, Any] | None = None,
    ) -> tuple[float, float]:
        for met_in_rxn in rxn.metabolites:
            if not met_in_rxn.thermo.get("is_major_species_undefined", True):
                continue
            if correlated and not met_in_rxn.thermo.get("cc_compound_vector"):
                # No Component-Contribution vector: this metabolite is a
                # residual, and a residual is allowed to have no Δ_f G'° — that
                # is the whole point of the residual column. It contributes 0 to
                # the mean and rmse_inf to σ unless it cancels.
                continue
            msg = f"Metabolite {met_in_rxn.id} in reaction {rxn.id} has undefined thermo. Details: {met_in_rxn.thermo}"
            raise ThermodynamicDataError(msg)
        if not correlated:
            return calc_dgr_func(
                rxn,
                self.temperature_k,
                self.compartment_ph,
                self.compartment_potential_mv,
            )
        return calc_dgr_func(
            rxn,
            self.temperature_k,
            self.compartment_ph,
            self.compartment_potential_mv,
            correlated_details=correlated_details,
            rmse_inf_kj=self._rmse_inf_kj(),
            sigma_floor_kj=self.cc_sigma_floor_kj,
            use_correlated_sigma=True,
        )

    def _process_reaction_thermodynamics(
        self,
        calc_dgr_func: CalcDgrFuncType,
        output_units_for_reaction: str,
        *,
        correlated: bool = False,
    ) -> None:
        details_by_reaction: dict[str, dict[str, Any]] = {}
        for rxn in self.reactions:
            rxn.thermo = {"units": output_units_for_reaction.lower()}
            is_calculated_successfully = False
            if rxn.is_exchange:
                rxn.thermo.update(
                    {
                        "dG_prime_o_r": BIGM_DG,
                        "dG_prime_o_r_unc": BIGM_DG,
                        "is_thermo_calculated": False,
                    }
                )
                self._reaction_thermo[rxn.id] = ReactionThermoData(
                    id=rxn.id,
                    dg_prime_o_r=BIGM_DG,
                    dg_prime_o_r_uncertainty=BIGM_DG,
                    is_calculated=False,
                    calculation_details="Exchange reaction.",
                )
                continue
            try:
                details: dict[str, Any] = {}
                dg_prime_o_r, dg_prime_o_r_unc = (
                    self._calculate_reaction_thermodynamics(
                        calc_dgr_func,
                        rxn,
                        correlated=correlated,
                        correlated_details=details if correlated else None,
                    )
                )
                if correlated and details.get("sigma_correlated") is not None:
                    details_by_reaction[rxn.id] = details
                if (
                    abs(dg_prime_o_r - BIGM_DG) < EPSILON
                    or abs(dg_prime_o_r - (-BIGM_DG)) < EPSILON
                ):
                    logger.debug(
                        f"Reaction {rxn.id} dG'_o_r is BIGM_DG ({dg_prime_o_r}). Not 'thermo_calculated'."
                    )
                    rxn.thermo.update(
                        {
                            "dG_prime_o_r": BIGM_DG,
                            "dG_prime_o_r_unc": BIGM_DG,
                            "is_thermo_calculated": False,
                        }
                    )
                    self._reaction_thermo[rxn.id] = ReactionThermoData(
                        id=rxn.id,
                        dg_prime_o_r=BIGM_DG,
                        dg_prime_o_r_uncertainty=BIGM_DG,
                        is_calculated=False,
                        calculation_details="Resulted in BIGM_DG.",
                    )
                else:
                    # Drop thermo only when the constraint is genuinely
                    # non-restrictive — that requires BOTH:
                    #   (a) σ > MAX_THERMO_UNC (uncertainty is huge), AND
                    #   (b) the DGSTD bracket straddles zero.
                    #
                    # Rationale: if the bracket lies entirely on one side
                    # of zero, thermo IS informative even with huge σ — it
                    # pins the direction (e.g., mean = +3500, σ = 1250
                    # gives DGSTD ∈ [+1050, +5950] → reverse-only flux is
                    # forced, which is exactly the kind of constraint the
                    # engine should keep). Only when the bracket spans
                    # zero AND is wide does the constraint become
                    # non-restrictive (FU=1 ⇒ DG ≤ 0 trivially satisfiable),
                    # which is when we want to drop it to clean up matrix
                    # conditioning. See utils/numerics.py MAX_THERMO_UNC
                    # docstring for the audit context.
                    ci_factor = (
                        self.dg_unc_ci_factor
                        if self.dg_unc_ci_factor is not None
                        else DG_UNC_CI_FACTOR
                    )
                    dgstd_lb = dg_prime_o_r - ci_factor * dg_prime_o_r_unc
                    dgstd_ub = dg_prime_o_r + ci_factor * dg_prime_o_r_unc
                    bracket_straddles_zero = dgstd_lb < 0.0 < dgstd_ub
                    sigma_huge = dg_prime_o_r_unc > MAX_THERMO_UNC
                    if sigma_huge and bracket_straddles_zero:
                        logger.debug(
                            "Dropping thermo on %s: σ = %.1f > %.1f kJ/mol "
                            "AND DGSTD bracket [%.1f, %.1f] straddles zero "
                            "(non-restrictive constraint).",
                            rxn.id,
                            dg_prime_o_r_unc,
                            MAX_THERMO_UNC,
                            dgstd_lb,
                            dgstd_ub,
                        )
                        rxn.thermo.update(
                            {
                                "dG_prime_o_r": dg_prime_o_r,
                                "dG_prime_o_r_unc": dg_prime_o_r_unc,
                                "is_thermo_calculated": False,
                                "_thermo_skipped_reason": (
                                    f"σ ({dg_prime_o_r_unc:.1f} kJ/mol) > "
                                    f"MAX_THERMO_UNC ({MAX_THERMO_UNC:.1f}) "
                                    f"and DGSTD bracket [{dgstd_lb:.1f}, "
                                    f"{dgstd_ub:.1f}] straddles zero — "
                                    f"thermo constraint would be non-restrictive"
                                ),
                            }
                        )
                        self._reaction_thermo[rxn.id] = ReactionThermoData(
                            id=rxn.id,
                            dg_prime_o_r=dg_prime_o_r,
                            dg_prime_o_r_uncertainty=dg_prime_o_r_unc,
                            is_calculated=False,
                            calculation_details=(
                                f"σ exceeds MAX_THERMO_UNC and DGSTD bracket "
                                f"straddles zero; thermo skipped "
                                f"(non-restrictive constraint)"
                            ),
                        )
                    else:
                        is_calculated_successfully = True
                        rxn.thermo.update(
                            {
                                "dG_prime_o_r": dg_prime_o_r,
                                "dG_prime_o_r_unc": dg_prime_o_r_unc,
                                "is_thermo_calculated": True,
                            }
                        )
                        self._reaction_thermo[rxn.id] = ReactionThermoData(
                            id=rxn.id,
                            dg_prime_o_r=dg_prime_o_r,
                            dg_prime_o_r_uncertainty=dg_prime_o_r_unc,
                            is_calculated=True,
                        )
            except ThermodynamicDataError as e:
                logger.debug(
                    f"Cannot calc dG'°r for {rxn.id}: {e}. Not 'thermo_calculated'."
                )
                rxn.thermo.update(
                    {
                        "dG_prime_o_r": BIGM_DG,
                        "dG_prime_o_r_unc": BIGM_DG,
                        "is_thermo_calculated": False,
                    }
                )
                self._reaction_thermo[rxn.id] = ReactionThermoData(
                    id=rxn.id, is_calculated=False, calculation_details=str(e)
                )
            except RuntimeError as e:
                logger.exception(
                    f"Runtime error for dG'°r of {rxn.id}. Not 'thermo_calculated'."
                )
                rxn.thermo.update(
                    {
                        "dG_prime_o_r": BIGM_DG,
                        "dG_prime_o_r_unc": BIGM_DG,
                        "is_thermo_calculated": False,
                    }
                )
                self._reaction_thermo[rxn.id] = ReactionThermoData(
                    id=rxn.id, is_calculated=False, calculation_details=str(e)
                )
            if "is_thermo_calculated" not in rxn.thermo:
                rxn.thermo["is_thermo_calculated"] = is_calculated_successfully

        if correlated:
            self._build_cc_uncertainty_basis(details_by_reaction)

    def _build_cc_uncertainty_basis(
        self, details_by_reaction: dict[str, dict[str, Any]]
    ) -> None:
        """Assemble the shared covariance square root over the surviving reactions.

        Only reactions that actually got thermodynamic constraints enter the
        basis. Reactions dropped by the σ / bracket rule carry no ``DGSTD``
        column, so a shared row for them would couple nothing; and their σ is
        ``rmse_inf``-scale, which would wreck the conditioning of the QR.
        """
        from stoika.thermo import cc_basis as cc

        kept = {
            rid: d
            for rid, d in details_by_reaction.items()
            if rid in self.reactions
            and (self.reactions.get_by_id(rid).thermo or {}).get(
                "is_thermo_calculated", False
            )
        }
        if not kept:
            self.cc_uncertainty_basis = None
            self.cc_basis_report = {"n_reactions": 0, "reason": "no reaction qualified"}
            logger.warning(
                "Correlated ΔG′° path ran but no reaction survived to carry a "
                "shared basis; the MILP layer falls back to independent boxes."
            )
            return

        try:
            basis = cc.build_reaction_uncertainty_basis(
                {rid: d["x_r"] for rid, d in kept.items()},
                rmse_inf_kj=self._rmse_inf_kj(),
                sigma_floor_kj=self.cc_sigma_floor_kj,
                residual_by_reaction={rid: d.get("residual", {}) for rid, d in kept.items()},
                transform_by_reaction={
                    rid: d.get("transform", {}) for rid, d in kept.items()
                },
            )
        except Exception:
            logger.exception(
                "Could not build the shared ΔG′° uncertainty basis; the MILP "
                "layer falls back to independent boxes."
            )
            self.cc_uncertainty_basis = None
            self.cc_basis_report = {"error": "basis construction failed"}
            return

        # The σ the basis reconstructs must be the σ already written onto each
        # reaction, or the DGSTD box and the coupling rows describe different
        # distributions. Rebuilding it here (rather than trusting that both
        # sides ran the same arithmetic) is the check that catches a column
        # ordering or scaling slip.
        worst = 0.0
        worst_rxn = None
        for row, rid in enumerate(basis.reaction_ids):
            written = float(kept[rid]["sigma_correlated"])
            rebuilt = float(basis.sigma[row])
            err = abs(rebuilt - written)
            if err > worst:
                worst, worst_rxn = err, rid
        if worst > 1e-6:
            logger.error(
                "Shared basis σ disagrees with the per-reaction σ by up to "
                "%.3g kJ/mol (worst: %s). The DGSTD boxes and the coupling "
                "rows are not describing the same distribution.",
                worst,
                worst_rxn,
            )

        self.cc_uncertainty_basis = basis
        self.cc_component_slack = {}
        transform_status: dict[str, int] = {}
        for met in self.metabolites:
            status = (met.thermo or {}).get("transform_unc_status", TRANSFORM_UNC_NO_TABLE)
            transform_status[status] = transform_status.get(status, 0) + 1
        self.cc_basis_report = {
            **basis.summary(),
            "pka_sigma": self.cc_pka_sigma,
            "transform_unc_status": transform_status,
            "max_sigma_rebuild_error_kj": worst,
            "max_sigma_rebuild_error_reaction": worst_rxn,
        }
        logger.info(
            "Shared ΔG′° uncertainty basis: %d reactions, k=%d shared variables "
            "(naive %d) | residual columns %d | transform columns %d | "
            "σ median %.3f, max %.3f kJ/mol, %d at exactly 0",
            basis.n_reactions,
            basis.k,
            basis.n_naive,
            basis.n_residual_columns,
            basis.n_transform_columns,
            self.cc_basis_report["sigma_median_kj"],
            self.cc_basis_report["sigma_max_kj"],
            self.cc_basis_report["n_sigma_zero"],
        )

    @staticmethod
    def _charge_annotation_error(msg: str) -> ModelError:
        """A ``ModelError`` tagged as a charge-annotation failure.

        Told apart from a file or coverage failure by
        ``err.charge_annotation_failure``, so a caller that means to tolerate
        an uncurated charge column can catch exactly that and nothing else.
        """
        err = ModelError(msg)
        err.charge_annotation_failure = True  # type: ignore[attr-defined]
        return err

    def _resolve_uninformative_charge_declaration(
        self, per_call: bool | None
    ) -> tuple[bool, str | None]:
        """Has the dead-charge-vector arm been declared, and by whom?

        Precedence, narrowest first: the per-call argument
        (``prepare_thermo_data(strict_charge_annotation=False)``), then the
        model attribute, then :data:`UNINFORMATIVE_CHARGE_ENV`. The environment
        is last because it is the least specific and the hardest to see in a
        result; it exists only so a spawned worker can be told, since a
        ``ProcessPoolExecutor`` worker rebuilds the model and inherits the
        environment but not the object.

        An unrecognised environment value does NOT declare. Weakening a gate on
        a typo is the failure mode this whole file exists to prevent.
        """
        if per_call is True:
            # The opposite of a declaration, and it overrides one: record no
            # source, so a refusal under ``strict=True`` cannot claim somebody
            # declared the arm.
            return False, None
        if per_call is False:
            return True, "prepare_thermo_data(strict_charge_annotation=False)"
        if self.allow_uninformative_charge_vector:
            return True, "model.allow_uninformative_charge_vector"
        raw = os.environ.get(UNINFORMATIVE_CHARGE_ENV, "").strip().lower()
        if not raw:
            return False, None
        if raw in _UNINFORMATIVE_CHARGE_ENV_TRUE:
            return True, f"{UNINFORMATIVE_CHARGE_ENV}={raw!r}"
        logger.warning(
            "%s=%r is not a recognised declaration (%s); the charge-vector "
            "liveness gate stays ARMED.",
            UNINFORMATIVE_CHARGE_ENV,
            raw,
            ", ".join(sorted(_UNINFORMATIVE_CHARGE_ENV_TRUE)),
        )
        return False, None

    @staticmethod
    def _charge_gate_repair_advice() -> str:
        """What to actually do about a dead charge column, and how to opt out."""
        return (
            "Repair it in the model file: every metabolite needs its real "
            "charge, and z(H+) must be +1. No amount of thermodynamic curation "
            "reaches this -- measured, a model with a real eQuilibrator database "
            "and psi_c = -150 mV correctly resolved still gave TFBA = FBA to 13 "
            "digits. If a run with no electrochemical transport is a deliberate "
            "arm, declare it: `allow_uninformative_charge_vector: true` on the "
            "ThermoSetupConfig, `model.allow_uninformative_charge_vector = True` "
            f"in code, or {UNINFORMATIVE_CHARGE_ENV}=1 for a spawned worker. "
            "Declaring it is recorded in model.charge_annotation_gate, so a "
            "result produced this way can be told apart afterwards from one "
            "that had electrochemistry."
        )

    def _check_charge_annotation(self, *, strict: bool | None) -> None:
        """Audit the charge column, repair the proton, record both on the model.

        The check belongs here, at thermo setup, for two reasons.

        *Model scope is the only scope that can decide it.* ``z = 0`` is
        ambiguous per metabolite and per reaction — water is uncharged, an
        unannotated metabolite reads the same — so the question "does this
        column carry information" can only be answered over the whole model.
        ``_membrane_potential_work_kj`` cannot answer it and neither can a
        curation script that has no model in hand.

        *This is where charge stops being an annotation and becomes physics.*
        Before ``prepare_thermo_data`` the charges are inert data; after it
        they are inside every Δ_r G'°. Setup is the last point at which the
        repair is still cheap and the first at which the defect is real.

        The two findings get different responses, and the difference is
        measured rather than stylistic.

        ``proton_charge_uninformative`` is REPAIRED, at WARNING.
        ``z(H⁺) = +1`` is what makes a species the proton, so a model asserting
        otherwise has lost data rather than described unusual chemistry, and
        the fix is not a modelling choice anyone needs to approve. On Recon3D —
        3510/5835 charges informative, 9/9 protons at 0 — the repair costs
        nothing and buys back the entire electron transport chain: 0 of 3777
        potential-spanning reactions lose charge balance, 12 gain it, and
        ``ATPS4mi`` goes from 0.0 to −59.82 kJ/mol of electrical work while
        ``CYOOm2i``, ``CYOR_u10mi`` and ``NADH2_u10mi`` go from 0.0 to +59.82,
        which is 4 H⁺ × F × 155 mV to the sign the direction of each pump
        demands. Refusing to load such a model would have bought nothing that
        the repair does not buy, and would have made a genome-scale task unusable.

        ``charge_vector_uninformative`` is NOT repaired, and since 2026-08-10 it
        **RAISES**. When no metabolite carries a non-zero charge, repairing the
        proton alone is actively harmful: measured on iSO783 it makes 49 of the
        132 potential-spanning reactions charge-unbalanced against a vector
        where the other 711 species are still unknown, diverting them to the
        identity-matched fallback with one species' charge right and the rest
        guessed. So there is no repair to make, and what is left is a model that
        cannot express electrochemical transport at all while producing a number
        for every transport reaction that is indistinguishable from a correct
        one.

        Why the previous response — report it, log at ERROR, continue — was not
        enough. It was chosen so that iSO783 would still load, and it does still
        load: the declaration below is one line. What it could not do was make
        the resulting *result* distinguishable. An ERROR in a log is not carried
        into a manifest, is not present in a checkpoint, and is gone by the time
        anyone reads the number; measured on the nine organisms queued for
        curation, **0 of 9953 reactions** were refused across 2422
        cross-compartment reactions with a real ψ supplied, and nothing in the
        artefacts said so. A gate that must be declared is the only form of this
        finding that survives into the result.

        **What the gate binds on**, and why each is exact rather than a
        threshold — measured 2026-08-10 over every model in the repository:

        * ``n_charge_informative == 0``. The non-zero-charge fraction of the
          informative models runs 0.4166 (yeast9) to 0.7778 (e_coli_core); the
          dead ones are exactly 0.0000 (iSO783 713/713 at zero; both uranium
          toys with charge unset on all 541 / 786). **Nothing between 0 and
          0.4166 has ever been observed**, so a fractional threshold would be
          placed in an interval no model occupies. Zero is not a threshold, it
          is the defect.
        * a recognised proton at ``z != +1`` that SURVIVES the repair above.
          ``z(H+) = +1`` is a definition, so this is decisive with no threshold
          either. On today's models it survives only when the repair was
          suppressed because the column was already dead, so it never costs a
          model its load on its own: Recon3D ships 9/9 protons at 0, is repaired,
          and audits clean.

        Both are gated on ``_spans_a_potential_difference``, so a
        single-compartment model and a model whose compartments all sit at one ψ
        never reach the gate — they have no membrane term to lose. That is why
        the seven honeybee GEMs, whose ``C_c``/``C_p``/``C_e`` compartments match
        no curation file and therefore all sit at 0 mV, do not raise here; they
        are refused one gate earlier, by ``assert_thermodynamic_instance``, for
        carrying no thermodynamic database at all. The moment a compartment file
        resolves for them, this gate binds.

        A third finding, ``membrane_term_identically_zero``, is reported at
        WARNING and never raises. See
        ``thermo.calculations._membrane_term_liveness`` for why: it covers the
        partially-annotated model, a shape no model in this repository exhibits,
        so there is no measurement to calibrate a refusal against.

        ``strict`` is tri-state. ``None`` (the default) runs the gate: raise on a
        fatal finding unless the arm was declared. ``True`` raises on **any**
        finding including the warning, and ignores the declaration. ``False``
        declares the arm for this call. See
        :meth:`_resolve_uninformative_charge_declaration` for the precedence.
        """
        report = thermo_calc.audit_charge_annotation(
            self.metabolites,
            self.reactions,
            self.compartment_potential_mv,
        )
        self.charge_annotation_report = report
        declared, declared_via = self._resolve_uninformative_charge_declaration(strict)
        # ``charge_annotation_repair`` is deliberately NOT cleared here. The
        # repair mutates the metabolites, so a second ``prepare_thermo_data`` —
        # and ``ProblemBuilder.build_tfba_problem`` triggers one whenever
        # ``_thermo_problem_dirty`` is set — finds the protons already at +1 and
        # audits clean. Clearing on entry would make the re-prepare erase the
        # only record that the model's charges were changed.
        if report["ok"]:
            self._record_charge_gate(report, declared=False, declared_via=None)
            logger.debug(
                "Charge annotation usable: %d/%d metabolites carry a non-zero "
                "charge, %d proton metabolites all at +1, %d compartment pairs "
                "crossed at a potential difference, %s reactions carry a "
                "non-zero membrane term.",
                report["n_charge_informative"],
                report["n_metabolites"],
                report["n_protons"],
                report["n_potential_spanning_pairs"],
                report["n_reactions_with_membrane_term"],
            )
            return

        codes = {f["code"] for f in report["findings"]}
        vector_dead = thermo_calc.CHARGE_FINDING_VECTOR in codes

        if thermo_calc.CHARGE_FINDING_PROTON in codes and not vector_dead:
            impact = thermo_calc.proton_repair_impact(
                self.metabolites,
                self.reactions,
                self.compartment_potential_mv,
            )
            repaired = thermo_calc.repair_proton_charges(self.metabolites)
            self.charge_annotation_repair = {
                "repaired_metabolites": repaired,
                "impact": impact,
            }
            logger.warning(
                "Model '%s': repaired z(H+) 0 -> +1 on %d of %d proton "
                "metabolites (%s). z(H+) = +1 is a definition, so the shipped "
                "value was missing data, not neutral chemistry, and with it "
                "every membrane-potential term on a proton-translocating "
                "reaction was identically zero. Over the %d reactions that "
                "cross a compartment-potential difference the repair leaves %d "
                "charge-unbalanced that were balanced and restores balance to "
                "%d. This mutates the model's metabolites; "
                "model.charge_annotation_repair records exactly what changed.",
                self.id,
                len(repaired),
                report["n_protons"],
                ", ".join(str(r["id"]) for r in repaired[:8])
                + (" ..." if len(repaired) > 8 else ""),
                impact["n_potential_spanning"],
                impact["n_loses_balance"],
                impact["n_gains_balance"],
            )
            if impact["n_loses_balance"]:
                logger.error(
                    "Model '%s': the proton repair COST charge balance on %d "
                    "reaction(s) (%s). Those reactions now take the legacy "
                    "identity-matched membrane-potential estimate instead of "
                    "the exact route. That means this model's charges "
                    "disagree with z(H+) = +1 somewhere else too; curate it.",
                    self.id,
                    impact["n_loses_balance"],
                    ", ".join(impact["losses_examples"]),
                )
            post = thermo_calc.audit_charge_annotation(
                self.metabolites,
                self.reactions,
                self.compartment_potential_mv,
            )
            self.charge_annotation_report = post
            report = post
            if post["ok"]:
                self._record_charge_gate(post, declared=False, declared_via=None)
                return

        warning_findings = [
            f
            for f in report["findings"]
            if f["severity"] == thermo_calc.CHARGE_SEVERITY_WARNING
        ]
        for finding in warning_findings:
            logger.warning(
                "Model '%s': [%s] %s", self.id, finding["code"], finding["detail"]
            )

        fatal_findings = [
            f
            for f in report["findings"]
            if f["severity"] == thermo_calc.CHARGE_SEVERITY_FATAL
        ]
        # ``strict=True`` promotes the warning to a refusal as well; that is the
        # only thing it does that the default gate does not.
        raising = fatal_findings if strict is not True else report["findings"]
        if not raising:
            self._record_charge_gate(report, declared=False, declared_via=None)
            return

        code_list = ", ".join(sorted({f["code"] for f in raising}))
        detail = " ".join(f"[{f['code']}] {f['detail']}" for f in raising)
        msg = (
            f"Model '{self.id}' has an uninformative charge annotation "
            f"({code_list}). {detail} What it costs: every membrane-potential "
            f"term in this model, F*Sum_i(nu_i z_i psi_c(i)), is identically "
            f"0.0 -- by omission, not by physics -- and 0.0 is also the correct "
            f"answer for a genuinely uncharged translocation, so no per-reaction "
            f"check and no number in any output can tell the two apart. "
            f"{report['n_potential_spanning_pairs']} compartment pair(s) are "
            f"crossed at a potential difference and not one of them reaches "
            f"Delta_r G'o. {self._charge_gate_repair_advice()} "
            f"model.charge_annotation_report holds the full report."
        )

        if declared and strict is not True:
            self._record_charge_gate(
                report, declared=True, declared_via=declared_via, raised=False
            )
            logger.error(
                "Model '%s': DECLARED uninformative charge vector (via %s). %s",
                self.id,
                declared_via,
                msg,
            )
            return

        self._record_charge_gate(
            report, declared=False, declared_via=declared_via, raised=True
        )
        logger.error(msg)
        raise self._charge_annotation_error(msg)

    def _record_charge_gate(
        self,
        report: dict[str, Any],
        *,
        declared: bool,
        declared_via: str | None,
        raised: bool = False,
    ) -> None:
        """Write the gate's verdict onto the model, for the run manifest.

        Recorded on every outcome, including the clean one, because "the gate
        ran and passed" and "the gate was never reached" are different claims
        and a manifest that cannot distinguish them is the state this gate
        exists to leave behind.
        """
        self.charge_annotation_gate = {
            "gate": "charge_vector_liveness",
            "model_id": self.id,
            "ok": bool(report["ok"]),
            "fatal": bool(report["fatal"]),
            "fatal_codes": list(report["fatal_codes"]),
            "warning_codes": [
                f["code"]
                for f in report["findings"]
                if f["severity"] == thermo_calc.CHARGE_SEVERITY_WARNING
            ],
            "declared_uninformative_charge_vector": bool(declared),
            "declared_via": declared_via,
            "raised": bool(raised),
            "n_charge_informative": report["n_charge_informative"],
            "n_metabolites": report["n_metabolites"],
            "n_protons_uninformative": report["n_protons_uninformative"],
            "n_potential_spanning_pairs": report["n_potential_spanning_pairs"],
            "n_reactions_with_membrane_term": report["n_reactions_with_membrane_term"],
        }

    def _check_pseudoisomer_consistency(self) -> None:
        """Audit the model's protonation annotation against the curated group.

        The sibling of :meth:`_check_charge_annotation`, one level further in:
        that one asks whether ``met.charge`` carries information at all, this
        one asks whether ``met.charge`` and ``met.formula`` describe the same
        pseudoisomer group as the curated ``Δ_f G'°``. ``z − h`` is a group
        invariant, so the two are comparable exactly, with no threshold.

        A mismatch matters because the proton-bath transport term uses the
        model's own hydrogen count: across a pH gradient the model's protonation
        annotation becomes energetically consequential (this is ion trapping,
        and it is correct physics), so an annotation error stops being cosmetic
        and starts being tens of kJ/mol.

        Two kinds, reported separately because they have different consequences.
        A **hydrogen** mismatch (``h_formula != nH_transformed``) is marked on
        the metabolite and every reaction carrying it across a pH step is
        refused. A **charge-only** mismatch (``h_formula == nH_transformed``,
        only ``charge`` disagrees) leaves the hydrogen count corroborated, so
        the proton-bath term is untouched and the finding belongs to
        :meth:`_check_charge_annotation`'s subject instead.

        Reported at WARNING, never fatal: a mismatch is a statement about a
        handful of compounds, and the rest of the model is unaffected.
        """
        report = thermo_calc.audit_pseudoisomer_consistency(self.metabolites)
        self.pseudoisomer_consistency_report = report
        if report["ok"]:
            logger.debug(
                "Pseudoisomer annotation consistent: %d metabolites carried both "
                "a parseable formula and a curated (nH, charge), and all agree.",
                report["n_checked"],
            )
            return

        def _shown(kind: str) -> str:
            rows = [r for r in report["mismatched"] if r["kind"] == kind]
            body = ", ".join(
                f"{r['id']} (formula {r['formula']} -> h={r['formula_h']:g}, "
                f"curated nH={r['nH_transformed']}, z={r['charge_transformed']} "
                f"vs model z={r['charge_model']})"
                for r in rows[:6]
            )
            return body + (" ..." if len(rows) > 6 else "")

        if report["n_hydrogen"]:
            logger.warning(
                "Model '%s': %d of %d metabolites disagree with their curated "
                "thermo about how many hydrogens they carry (%s). z - h is a "
                "pseudoisomer-group invariant, so this is not a rounding "
                "difference: the stored Δ_f G'° is not a transformed formation "
                "energy for the species the model wrote. Any reaction carrying "
                "one of these across a pH step is refused rather than given a "
                "proton-bath correction built on a hydrogen count the engine "
                "cannot stand behind. model.pseudoisomer_consistency_report "
                "holds the list.",
                self.id,
                report["n_hydrogen"],
                report["n_checked"],
                _shown(thermo_calc.MISMATCH_HYDROGEN),
            )
        if report["n_charge_only"]:
            logger.warning(
                "Model '%s': %d of %d metabolites carry a curated hydrogen "
                "count their formula agrees with, but a CHARGE that disagrees "
                "with the curated species (%s). Nothing is refused for this — "
                "the proton-bath term reads h, not z — but the electrical work "
                "F*Sum(nu*z*psi) is wrong on every reaction that moves one of "
                "them across a membrane potential, and their charge balance is "
                "wrong wherever they appear. This is the same class of finding "
                "as model.charge_annotation_report and wants the same fix: "
                "curate the charges.",
                self.id,
                report["n_charge_only"],
                report["n_checked"],
                _shown(thermo_calc.MISMATCH_CHARGE_ONLY),
            )

    def prepare_thermo_data(
        self,
        assume_input_dgf_units: str | None = None,
        *,
        strict_charge_annotation: bool | None = None,
    ) -> None:
        """Transform every metabolite and assemble every reaction's Δ_r G'°.

        ``strict_charge_annotation`` is tri-state, and the default changed on
        2026-08-10:

        ``None`` (default)
            Run the charge-vector liveness gate. A model whose charge column
            cannot support a membrane term **raises** ``ModelError`` unless the
            arm is declared on the model or in the environment. See
            :meth:`_check_charge_annotation`.
        ``True``
            Raise on any charge finding at all, including the warning-severity
            one, and ignore any declaration. The strictest setting; unchanged in
            meaning from before, so every existing caller that passes ``True``
            keeps exactly the behaviour it asked for.
        ``False``
            Declare the uninformative-charge-vector arm for this call.
        """
        if not self._thermo_data_loaded:
            logger.warning(
                "Raw thermo data not loaded. Call load_thermo_data_from_dict() first."
            )
        self._check_charge_annotation(strict=strict_charge_annotation)
        # Finding F2. Said once, at the moment the compartment conditions are
        # about to be used, so it reaches every caller that transforms -- the
        # setup helper, the breadth battery, and a direct ThermoModel user
        # alike -- rather than only the ones that go through model_setup.
        if not self._uncurated_compartment_report_emitted:
            self._uncurated_compartment_report_emitted = True
            self.report_uncurated_compartment_conditions()
        logger.info("Preparing thermodynamic data.")
        calc_dgf_func: CalcDgfFuncType = cast(
            "CalcDgfFuncType", thermo_calc.calculate_transformed_dgf_metabolite
        )
        calc_dgr_func: CalcDgrFuncType = thermo_calc.calculate_dg_prime_o_reaction
        output_units = "kj/mol"
        input_units_for_calc = (
            assume_input_dgf_units
            if assume_input_dgf_units
            else getattr(self, "thermo_db_units", "kj/mol")
        )
        logger.info(
            f"Metabolite ΔG'°f output units: {output_units}; assuming input "
            f"ΔG°f are in {input_units_for_calc}."
        )
        self._apply_thermo_to_metabolites(
            calc_dgf_func, output_units, input_units_for_calc
        )
        self._check_pseudoisomer_consistency()
        correlated = self._correlated_path_enabled()
        self.cc_uncertainty_basis = None
        self.cc_basis_report = {}
        self.cc_component_slack = {}
        self._process_reaction_thermodynamics(
            calc_dgr_func, output_units, correlated=correlated
        )
        self._thermo_problem_dirty = False
        self._solver_problem_dirty = True
        logger.info("Thermodynamic data preparation complete.")

    def copy(self) -> "ThermoModel":
        new_thermo_model = self.__class__(
            id_or_model=None,
            name=None,
            temperature_k=self.temperature_k,
            min_log_concentration=self.min_log_concentration,
            max_log_concentration=self.max_log_concentration,
            compartment_ph=copy.deepcopy(self.compartment_ph),
            compartment_ionic_strength=copy.deepcopy(self.compartment_ionic_strength),
            compartment_potential_mv=copy.deepcopy(self.compartment_potential_mv),
            p_mg=self.p_mg,
        )
        new_thermo_model.id = self.id + "_copy"
        new_thermo_model.name = (
            (self.name + "_copy") if self.name else new_thermo_model.id
        )
        super()._copy_basic_attributes(new_thermo_model)
        metabolite_map = super()._copy_metabolites_to_model(new_thermo_model)
        super()._copy_genes_to_model(new_thermo_model)
        reaction_map = super()._copy_reactions_structure_to_model(new_thermo_model)
        super()._copy_reaction_metabolites(reaction_map, metabolite_map)
        for rxn_orig_id, rxn_orig in self.reactions._dict.items():
            rxn_copy = reaction_map.get(rxn_orig_id)
            if rxn_copy:
                rxn_copy.gene_reaction_rule = rxn_orig.gene_reaction_rule
                if rxn_copy.gene_reaction_rule:
                    new_thermo_model._parse_gpr_for_reaction(rxn_copy)
        super()._finalize_copied_model_properties(new_thermo_model)
        new_thermo_model._metabolite_thermo = copy.deepcopy(self._metabolite_thermo)
        new_thermo_model._reaction_thermo = copy.deepcopy(self._reaction_thermo)
        new_thermo_model.compartment_log_concentration_bounds = copy.deepcopy(
            self.compartment_log_concentration_bounds
        )  # Added
        new_thermo_model._thermo_data_loaded = self._thermo_data_loaded
        new_thermo_model._thermo_problem_dirty = self._thermo_problem_dirty
        # Worker 36 (2026-05-20): also clone the build-time-preservation
        # flag. Without this, ``model.copy()`` silently drops it and the
        # next ``build_tfba_problem(work)`` call on the copy calls
        # ``prepare_thermo_data()`` (because ``add_reactions`` flipped
        # ``_thermo_problem_dirty=True``) — which recomputes every
        # reaction's ΔG'°r from scratch and wipes any relaxation that
        # was applied upstream. The relaxation path
        # (analysis.relaxation._apply_thermodynamic_relaxation) sets
        # this flag on the original model after relaxing ΔG bounds on
        # the minimum-slack subset; the copy must carry it forward so
        # downstream MOSAIC / MT-lumper code that mutates a copy (e.g.,
        # add_mt_task_demand_reaction in scan_mt_task_superset) doesn't
        # silently revert to the unrelaxed model.
        new_thermo_model._preserve_thermo_during_build = getattr(
            self, "_preserve_thermo_during_build", False,
        )
        if hasattr(self, "thermo_db_units"):
            new_thermo_model.thermo_db_units = self.thermo_db_units
        # Provenance and the transform tally travel with the data they describe.
        # A copy that keeps ``_metabolite_thermo`` but drops these would carry
        # stored vectors and microspecies tables with nothing to check them
        # against, which is the mismatch the blocks exist to catch.
        new_thermo_model.cc_basis_provenance = copy.deepcopy(self.cc_basis_provenance)
        # The charge audit describes the metabolites that were just copied, so
        # it travels with them. A copy that dropped it would report "never
        # audited" for a model whose charges are known to be uninformative.
        new_thermo_model.charge_annotation_report = copy.deepcopy(
            self.charge_annotation_report
        )
        # Same argument for the pseudoisomer audit: it describes the metabolites
        # that were just copied, and their ``met.thermo`` carries its marks.
        new_thermo_model.pseudoisomer_consistency_report = copy.deepcopy(
            self.pseudoisomer_consistency_report
        )
        # And so does the repair record: the copied metabolites carry the
        # repaired charges, so a copy that dropped this would look like a model
        # whose protons shipped at +1.
        new_thermo_model.charge_annotation_repair = copy.deepcopy(
            self.charge_annotation_repair
        )
        # The declaration and the gate's verdict travel too. A copy that dropped
        # the declaration would raise on the first re-prepare inside
        # ``build_tfba_problem`` for a model whose owner had already declared the
        # arm; a copy that dropped the verdict would write a manifest claiming
        # the gate was never reached.
        new_thermo_model.allow_uninformative_charge_vector = (
            self.allow_uninformative_charge_vector
        )
        new_thermo_model.charge_annotation_gate = copy.deepcopy(
            self.charge_annotation_gate
        )
        # The shared uncertainty basis travels by reference: it is frozen, it is
        # keyed by reaction id, and copying its (n_rxn x k) array per model copy
        # is the difference between a cheap copy and a 5 MB one. The settings
        # that produced it, and the relaxation applied on top, are copied.
        new_thermo_model.use_correlated_dg_uncertainty = (
            self.use_correlated_dg_uncertainty
        )
        new_thermo_model.cc_sigma_floor_kj = self.cc_sigma_floor_kj
        new_thermo_model.cc_pka_sigma = self.cc_pka_sigma
        new_thermo_model.cc_uncertainty_basis = self.cc_uncertainty_basis
        new_thermo_model.cc_component_slack = dict(self.cc_component_slack)
        new_thermo_model.cc_basis_report = copy.deepcopy(self.cc_basis_report)
        new_thermo_model.microspecies_provenance = copy.deepcopy(
            self.microspecies_provenance
        )
        new_thermo_model.thermo_db_conditions = copy.deepcopy(self.thermo_db_conditions)
        new_thermo_model.thermo_transform_paths = dict(self.thermo_transform_paths)
        return new_thermo_model

    def add_reactions(
        self, reaction_list: StoikaReaction | Iterable[StoikaReaction]
    ) -> None:
        super().add_reactions(reaction_list)
        self._thermo_problem_dirty = True
        self._solver_problem_dirty = True

    def remove_reactions(
        self,
        reaction_list: StoikaReaction | Iterable[StoikaReaction | str],
        preserve_thermo: bool = False,
    ) -> None:
        rxns_to_remove_objs = self._get_reactions_to_remove(reaction_list)
        ids_to_remove = [rxn.id for rxn in rxns_to_remove_objs]
        super().remove_reactions(reaction_list)
        for rxn_id in ids_to_remove:
            if rxn_id in self._reaction_thermo:
                del self._reaction_thermo[rxn_id]
        if not preserve_thermo:
            self._thermo_problem_dirty = True
        self._solver_problem_dirty = True

    def add_metabolites(
        self, metabolite_list: StoikaMetabolite | Iterable[StoikaMetabolite]
    ) -> None:
        super().add_metabolites(metabolite_list)
        self._initialize_compartment_thermo_conditions()  # Ensure new met compartments get defaults
        self._thermo_problem_dirty = True
        self._solver_problem_dirty = True

    def _ensure_iterable(self, item_list: Any) -> Iterable[Any]:  # Keep as is
        if isinstance(item_list, str) or not isinstance(item_list, Iterable):
            return cast("Iterable[Any]", [item_list])
        return cast("Iterable[Any]", item_list)

    def remove_metabolites(
        self,
        metabolite_list: StoikaMetabolite | Iterable[StoikaMetabolite | str],
        *,
        remove_orphans: bool = False,
    ) -> None:
        mets_to_remove_objs = self._get_metabolites_to_remove(metabolite_list)
        super().remove_metabolites(metabolite_list, remove_orphans=remove_orphans)
        for met_obj in mets_to_remove_objs:
            ids_to_try_removing_from_thermo_db = []
            lex_seeds = met_obj.annotation.get("seed.compound")
            if isinstance(lex_seeds, list):
                ids_to_try_removing_from_thermo_db.extend(lex_seeds)
            elif isinstance(lex_seeds, str):
                ids_to_try_removing_from_thermo_db.append(lex_seeds)
            orig_seed = met_obj.annotation.get("seed_id")
            if isinstance(orig_seed, list):
                ids_to_try_removing_from_thermo_db.extend(orig_seed)
            elif isinstance(orig_seed, str):
                ids_to_try_removing_from_thermo_db.append(orig_seed)
            ids_to_try_removing_from_thermo_db.append(met_obj.id)
            for sid_to_remove in set(ids_to_try_removing_from_thermo_db):
                if sid_to_remove in self._metabolite_thermo:
                    del self._metabolite_thermo[sid_to_remove]
                    logger.debug(
                        f"Removed SEED ID '{sid_to_remove}' from _metabolite_thermo for removed met {met_obj.id}"
                    )
        self._thermo_problem_dirty = True
        self._solver_problem_dirty = True
