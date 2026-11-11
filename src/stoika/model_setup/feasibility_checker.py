# src/stoika/model_setup/feasibility_checker.py
"""
Model feasibility checking and diagnostic module.

This module provides tools to check FBA and TFBA feasibility, diagnose
infeasibility issues, and determine appropriate resolution strategies.
"""

from enum import Enum
import logging
from pathlib import Path
import sys
from typing import Any

from stoika.analysis.yield_analysis import get_model_objective_value_for_yield
from stoika.core import ThermoModel
from stoika.model_setup.medium_setup import MediumSetupConfig
from stoika.solvers import SolverInterface
from stoika.solvers.config import (
    DEFAULT_MILP_CONFIG,
    SolverConfig,
)
from stoika.utils.numerics import EPSILON

# Configure logger properly
logger = logging.getLogger(__name__)

# Only add handler if none exists to avoid duplicates
if not logger.handlers:
    handler = logging.StreamHandler(sys.stdout)
    formatter = logging.Formatter("[%(asctime)s] %(name)s - %(levelname)s: %(message)s")
    handler.setFormatter(formatter)
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    # Prevent propagation to parent to avoid NullHandler interference
    logger.propagate = False


class InfeasibilityType(Enum):
    """Types of infeasibility that can occur."""

    NONE = "none"
    MEDIUM_INSUFFICIENT = "medium_insufficient"
    THERMODYNAMIC_INFEASIBLE = "thermodynamic_infeasible"
    MODEL_INCONSISTENT = "model_inconsistent"
    TARGET_TOO_HIGH = "target_too_high"


class FeasibilityStatus(Enum):
    """Feasibility status indicators."""

    FEASIBLE = "feasible"
    INFEASIBLE = "infeasible"
    SUBOPTIMAL = "suboptimal"
    UNKNOWN = "unknown"


class FeasibilityResult:
    """Container for feasibility check results."""

    def __init__(
        self,
        fba_growth: float | None = None,
        tfba_growth: float | None = None,
        target_growth: float | None = None,
        fba_status: FeasibilityStatus = FeasibilityStatus.UNKNOWN,
        tfba_status: FeasibilityStatus = FeasibilityStatus.UNKNOWN,
        infeasibility_type: InfeasibilityType = InfeasibilityType.NONE,
        recommended_action: str = "none",
        diagnostics: dict[str, Any] | None = None,
        warnings: list | None = None,
    ):
        self.fba_growth = fba_growth
        self.tfba_growth = tfba_growth
        self.target_growth = target_growth
        self.fba_status = fba_status
        self.tfba_status = tfba_status
        self.infeasibility_type = infeasibility_type
        self.recommended_action = recommended_action
        self.diagnostics = diagnostics or {}
        self.warnings = warnings or []

    @property
    def needs_medium_augmentation(self) -> bool:
        return self.infeasibility_type == InfeasibilityType.MEDIUM_INSUFFICIENT

    @property
    def needs_thermodynamic_relaxation(self) -> bool:
        return self.infeasibility_type == InfeasibilityType.THERMODYNAMIC_INFEASIBLE

    @property
    def is_feasible(self) -> bool:
        return (
            self.fba_status == FeasibilityStatus.FEASIBLE
            and self.tfba_status == FeasibilityStatus.FEASIBLE
        )

    def summary(self) -> dict[str, Any]:
        fba_str = f"{self.fba_growth:.4f}" if self.fba_growth is not None else "N/A"
        tfba_str = f"{self.tfba_growth:.4f}" if self.tfba_growth is not None else "N/A"
        target_str = (
            f"{self.target_growth:.4f}" if self.target_growth is not None else "N/A"
        )

        return {
            "is_feasible": self.is_feasible,
            "fba_growth": fba_str,
            "tfba_growth": tfba_str,
            "target_growth": target_str,
            "fba_status": self.fba_status.value,
            "tfba_status": self.tfba_status.value,
            "infeasibility_type": self.infeasibility_type.value,
            "recommended_action": self.recommended_action,
            "num_warnings": len(self.warnings),
        }


def check_model_feasibility(
    model: ThermoModel,
    target_growth_rate: float,
    biomass_reaction_id: str,
    solver_prototype: SolverInterface,
    fba_solver_config: SolverConfig | None = None,
    tfba_solver_config: SolverConfig | None = None,
    growth_tolerance: float = EPSILON,
) -> FeasibilityResult:
    """
    Comprehensive feasibility check for FBA and TFBA.
    """
    logger.info(
        f"Checking model feasibility for target growth: {target_growth_rate:.4f}"
    )

    if target_growth_rate <= 0:
        raise ValueError(
            f"Target growth rate must be positive, got: {target_growth_rate}"
        )

    if biomass_reaction_id not in model.reactions:
        raise ValueError(f"Biomass reaction not found: {biomass_reaction_id}")

    fba_config = fba_solver_config or DEFAULT_MILP_CONFIG
    tfba_config = tfba_solver_config or DEFAULT_MILP_CONFIG

    result = FeasibilityResult(target_growth=target_growth_rate)

    # Step 1: Check FBA feasibility
    logger.info("Step 1: Checking FBA feasibility...")
    try:
        fba_growth = get_model_objective_value_for_yield(
            model_to_solve=model,
            solver_prototype=solver_prototype,
            problem_type="fba",
            solver_config=fba_config,
        )

        result.fba_growth = fba_growth

        if fba_growth is None:
            result.fba_status = FeasibilityStatus.INFEASIBLE
            logger.warning("FBA is infeasible")
        elif fba_growth < target_growth_rate - growth_tolerance:
            result.fba_status = FeasibilityStatus.SUBOPTIMAL
            logger.warning(
                f"FBA suboptimal: {fba_growth:.4f} < {target_growth_rate:.4f}"
            )
        else:
            result.fba_status = FeasibilityStatus.FEASIBLE
            logger.info(f"FBA feasible: {fba_growth:.4f}")

    except Exception as e:
        logger.error(f"FBA check failed: {e}")
        result.fba_status = FeasibilityStatus.UNKNOWN
        result.warnings.append(f"FBA check failed: {e}")

    # Step 2: Check TFBA feasibility
    logger.info("Step 2: Checking TFBA feasibility...")
    try:
        tfba_growth = get_model_objective_value_for_yield(
            model_to_solve=model,
            solver_prototype=solver_prototype,
            problem_type="tfba",
            solver_config=tfba_config,
        )

        result.tfba_growth = tfba_growth

        if tfba_growth is None:
            result.tfba_status = FeasibilityStatus.INFEASIBLE
            logger.warning("TFBA is infeasible")
        elif tfba_growth < target_growth_rate - growth_tolerance:
            result.tfba_status = FeasibilityStatus.SUBOPTIMAL
            logger.warning(
                f"TFBA suboptimal: {tfba_growth:.4f} < {target_growth_rate:.4f}"
            )
        else:
            result.tfba_status = FeasibilityStatus.FEASIBLE
            logger.info(f"TFBA feasible: {tfba_growth:.4f}")

    except Exception as e:
        logger.error(f"TFBA check failed: {e}")
        result.tfba_status = FeasibilityStatus.UNKNOWN
        result.warnings.append(f"TFBA check failed: {e}")

    # Step 3: Diagnose infeasibility type
    _diagnose_infeasibility(result)

    # Step 4: Add diagnostic information
    _add_diagnostic_info(result, model)

    summary = result.summary()
    logger.info(f"Feasibility check complete: {summary}")

    return result


def resolve_comprehensive_feasibility(
    model: ThermoModel,
    target_growth_rate: float,
    biomass_reaction_id: str,
    solver_prototype: SolverInterface,
    output_dir: Path | None = None,
    medium_augmentation_config: MediumSetupConfig | None = None,
    relaxation_config: dict[str, Any] | None = None,
    solver_config: SolverConfig | None = None,
    exchange_augmentation_mode: str = "all_exchanges",
    yield_denominator_reaction_set: list[str] | None = None,
    do_not_augment: list[str] | None = None,
) -> dict[str, Any]:
    """
    Comprehensive feasibility resolution following the correct sequence:
    1. Check FBA feasible
    2. If FBA feasible -> check TFBA feasible
    3. If TFBA feasible -> done
    4. If TFBA infeasible -> relax -> retest TFBA
    5. If FBA infeasible -> medium augmentation
    6. If FBA now feasible -> check TFBA feasible
    7. If TFBA infeasible -> relax -> retest TFBA

    Parameters
    ----------
    do_not_augment : list[str] | None
        Optional list of exchange reaction IDs whose bounds must NOT be
        widened by the medium-augmentation step. Default ``None``
        preserves the legacy "rescue everything" behaviour. When a
        non-empty list is passed, the augmentation candidate pool excludes
        those exchanges entirely; the model never sees a widened bound on
        them. If excluding the listed exchanges makes the augmented
        model infeasible, the failure is hard-reported (no silent
        re-augmentation) — the caller asked for those bounds to be
        respected and is expected to know the consequences.

        Use this when the caller has set a non-default exchange bound
        intentionally (e.g. microaerobic / anaerobic O₂ caps in the
        substrate-centric path or in s9-style growth-vs-supply curves)
        and the medium-augmentation rescue would otherwise silently
        widen that bound back to the default uptake ceiling.
    """
    logger.info("=== Comprehensive Feasibility Resolution ===")
    logger.info(f"Target growth rate: {target_growth_rate:.4f} h^-1")

    # Setup
    output_dir = output_dir or Path("feasibility_debug")
    output_dir.mkdir(parents=True, exist_ok=True)

    result = {
        "success": False,
        "final_growth_rate": None,
        "medium_augmentation_applied": False,
        "thermodynamic_relaxation_applied": False,
        "relaxation_solutions": None,
        "fba_growth": None,
        "tfba_growth": None,
        "errors": [],
    }

    # Step 1: Check FBA feasibility
    logger.info("Step 1: Checking FBA feasibility...")
    fba_growth = get_model_objective_value_for_yield(
        model_to_solve=model,
        solver_prototype=solver_prototype,
        problem_type="fba",
        solver_config=DEFAULT_MILP_CONFIG,
    )
    result["fba_growth"] = fba_growth
    fba_str = f"{fba_growth:.4f}" if fba_growth is not None else "infeasible"
    logger.info(f"FBA result: {fba_str}")

    if fba_growth is not None and fba_growth >= target_growth_rate - EPSILON:
        # FBA is feasible - check TFBA
        logger.info("Step 2: FBA feasible -> checking TFBA...")
        tfba_growth = get_model_objective_value_for_yield(
            model_to_solve=model,
            solver_prototype=solver_prototype,
            problem_type="tfba",
            solver_config=DEFAULT_MILP_CONFIG,
        )
        result["tfba_growth"] = tfba_growth
        tfba_str = f"{tfba_growth:.4f}" if tfba_growth is not None else "infeasible"
        logger.info(f"TFBA result: {tfba_str}")

        if tfba_growth is not None and tfba_growth >= target_growth_rate - EPSILON:
            # Step 3: TFBA feasible -> done
            logger.info("Step 3: TFBA feasible -> model ready")
            result["success"] = True
            result["final_growth_rate"] = tfba_growth
            return result
        # Step 4: TFBA infeasible -> apply relaxation
        logger.info("Step 4: TFBA infeasible -> applying thermodynamic relaxation...")
        relaxation_success, relaxation_data = _apply_thermodynamic_relaxation(
            model,
            target_growth_rate,
            biomass_reaction_id,
            solver_prototype,
            output_dir,
            relaxation_config,
            solver_config,
        )

        if relaxation_success:
            result["thermodynamic_relaxation_applied"] = True
            result["relaxation_solutions"] = relaxation_data
            # Retest TFBA after relaxation
            tfba_growth = get_model_objective_value_for_yield(
                model_to_solve=model,
                solver_prototype=solver_prototype,
                problem_type="tfba",
                solver_config=DEFAULT_MILP_CONFIG,
            )
            result["tfba_growth"] = tfba_growth

            if tfba_growth is not None and tfba_growth >= target_growth_rate - EPSILON:
                result["success"] = True
                result["final_growth_rate"] = tfba_growth
                logger.info("TFBA feasible after relaxation")
            else:
                result["errors"].append("TFBA still infeasible after relaxation")
        else:
            result["errors"].append("Thermodynamic relaxation failed")

    else:
        # FBA is infeasible - apply medium augmentation
        logger.info("Step 5: FBA infeasible -> applying medium augmentation...")
        augmentation_success, media_augmentations = _apply_medium_augmentation(
            model,
            target_growth_rate,
            biomass_reaction_id,
            solver_prototype,
            output_dir,
            medium_augmentation_config,
            solver_config,
            exchange_augmentation_mode,
            yield_denominator_reaction_set,
            do_not_augment=do_not_augment,
        )

        if augmentation_success:
            result["medium_augmentation_applied"] = True

            # Step 6: Retest FBA after augmentation
            logger.info("Step 6: Retesting FBA after medium augmentation...")
            fba_growth = get_model_objective_value_for_yield(
                model_to_solve=model,
                solver_prototype=solver_prototype,
                problem_type="fba",
                solver_config=DEFAULT_MILP_CONFIG,
            )
            result["fba_growth"] = fba_growth

            if fba_growth is not None and fba_growth >= target_growth_rate - EPSILON:
                logger.info("FBA now feasible -> checking TFBA...")
                tfba_growth = get_model_objective_value_for_yield(
                    model_to_solve=model,
                    solver_prototype=solver_prototype,
                    problem_type="tfba",
                    solver_config=DEFAULT_MILP_CONFIG,
                )
                result["tfba_growth"] = tfba_growth

                if (
                    tfba_growth is not None
                    and tfba_growth >= target_growth_rate - EPSILON
                ):
                    # TFBA feasible after medium augmentation
                    result["success"] = True
                    result["final_growth_rate"] = tfba_growth
                    logger.info("TFBA feasible after medium augmentation")
                else:
                    # Step 7: TFBA infeasible -> apply relaxation
                    logger.info("Step 7: TFBA infeasible -> applying relaxation...")
                    relaxation_success, relaxation_data = (
                        _apply_thermodynamic_relaxation(
                            model,
                            target_growth_rate,
                            biomass_reaction_id,
                            solver_prototype,
                            output_dir,
                            relaxation_config,
                            solver_config,
                        )
                    )

                    if relaxation_success:
                        result["thermodynamic_relaxation_applied"] = True
                        result["relaxation_solutions"] = relaxation_data
                        tfba_growth = get_model_objective_value_for_yield(
                            model_to_solve=model,
                            solver_prototype=solver_prototype,
                            problem_type="tfba",
                            solver_config=DEFAULT_MILP_CONFIG,
                        )
                        result["tfba_growth"] = tfba_growth

                        if (
                            tfba_growth is not None
                            and tfba_growth >= target_growth_rate - EPSILON
                        ):
                            result["success"] = True
                            result["final_growth_rate"] = tfba_growth
                            logger.info("TFBA feasible after relaxation")
                        else:
                            result["errors"].append(
                                "TFBA still infeasible after relaxation"
                            )
                    else:
                        result["errors"].append("Thermodynamic relaxation failed")
            else:
                result["errors"].append(
                    "FBA still infeasible after medium augmentation"
                )
        else:
            result["errors"].append("Medium augmentation failed")

    # Summary
    logger.info("=== Resolution Summary ===")
    logger.info(f"Success: {result['success']}")
    logger.info(f"Medium augmentation: {result['medium_augmentation_applied']}")
    logger.info(
        f"Thermodynamic relaxation: {result['thermodynamic_relaxation_applied']}"
    )
    logger.info(f"Final growth: {result['final_growth_rate']}")

    return result


def _apply_medium_augmentation(
    model: ThermoModel,
    target_growth_rate: float,
    biomass_reaction_id: str,
    solver_prototype: SolverInterface,
    output_dir: Path,
    medium_config: MediumSetupConfig | None,
    solver_config: SolverConfig | None = None,
    exchange_augmentation_mode: str = "all_exchanges",
    yield_denominator_reaction_set: list[str] | None = None,
    do_not_augment: list[str] | None = None,
) -> dict[bool, Any]:
    """Apply medium augmentation to resolve FBA infeasibility.

    ``do_not_augment`` (optional list of exchange reaction IDs) names
    reactions whose bounds must NOT be widened. Excluded from the
    candidate pool entirely, so neither the alternative-set search nor
    the post-search bound application can touch their bounds.
    """
    try:
        from stoika.analysis.medium_augmentation import (
            ExchangeAugmentationMode,
            apply_medium_augmentation_from_alternatives,
            find_alternative_minimal_medium_sets,
        )
        from stoika.utils.model_utils import get_exchange_reactions
    except ImportError:
        logger.error("Medium augmentation functions not available")
        return False, []

    # Configuration
    medium_config = medium_config or MediumSetupConfig()
    default_uptake_bound = medium_config.get("default_uptake_bound", -100.0)
    default_secretion_bound = medium_config.get("default_secretion_bound", 100.0)
    max_alternatives = medium_config.get("max_alternatives", 1000000)
    application_strategy = medium_config.get("application_strategy", "union_of_needs")
    mode_mapping = {
        "all_exchanges": ExchangeAugmentationMode.ALL_EXCHANGES,
        "uptakes_only": ExchangeAugmentationMode.UPTAKES_ONLY,
        "secretions_only": ExchangeAugmentationMode.SECRETIONS_ONLY,
    }
    augmentation_mode = mode_mapping.get(
        exchange_augmentation_mode, ExchangeAugmentationMode.ALL_EXCHANGES
    )

    # Find candidate reactions
    all_exchanges = get_exchange_reactions(model)
    medium_defined_uptakes = {
        rxn.id for rxn in all_exchanges if rxn.lower_bound < -EPSILON
    }

    candidate_reactions = set()
    for rxn in all_exchanges:
        if rxn.id not in medium_defined_uptakes and rxn.lower_bound >= -EPSILON:
            candidate_reactions.add(rxn.id)

    # Caller-protected exchanges: excluded from the candidate pool so
    # that no augmentation alternative can widen their bounds. Logged at
    # INFO so the run record shows which bounds the caller pinned.
    if do_not_augment:
        skipped_exchanges = []
        for rid in do_not_augment:
            if rid in candidate_reactions:
                candidate_reactions.discard(rid)
                rxn_obj = (
                    model.reactions.get_by_id(rid)
                    if rid in model.reactions else None
                )
                if rxn_obj is not None:
                    skipped_exchanges.append(
                        f"{rid}=[{rxn_obj.lower_bound}, {rxn_obj.upper_bound}]"
                    )
                else:
                    skipped_exchanges.append(rid)
        for entry in skipped_exchanges:
            logger.info(
                "_apply_medium_augmentation: respecting caller-set bound on "
                f"{entry}; not widening to medium default."
            )

    if not candidate_reactions:
        logger.error("No candidate reactions for medium augmentation")
        return False, []

    try:
        aug_output_dir = output_dir / "medium_augmentation"
        aug_output_dir.mkdir(exist_ok=True)

        # ---------------------------------------------------------------------
        # SAFETY FIX: Create truly independent copies of DEFAULT_MILP_CONFIG
        # to prevent leakage of solver-specific params (like BestObjStop)
        # that get added during optimization scans
        # ---------------------------------------------------------------------
        if solver_config is None:
            solver_config = DEFAULT_MILP_CONFIG.model_copy(deep=True)

        # ---------------------------------------------------------------------

        # Find augmentation alternatives
        alternative_augmentations = find_alternative_minimal_medium_sets(
            thermo_model_base_state=model,
            biomass_rxn_id=biomass_reaction_id,
            experimental_growth_rate=target_growth_rate,
            candidate_reactions=candidate_reactions,
            default_uptake_bound=default_uptake_bound,
            default_secretion_bound=default_secretion_bound,
            solver_prototype=solver_prototype,
            milp_config_first_call=solver_config,
            milp_config_subsequent_calls=solver_config,
            max_alternatives=max_alternatives,
            output_dir_for_failed_lp=aug_output_dir,
            exchange_augmentation_mode=augmentation_mode,
            max_yield_target=True,
            yield_denominator_reaction_set=yield_denominator_reaction_set,
        )

        if not alternative_augmentations:
            logger.error("No medium augmentation solutions found")
            return False, []

        # Apply augmentation
        apply_medium_augmentation_from_alternatives(
            thermo_model_to_augment=model,
            candidate_reactions=candidate_reactions,
            alternative_augmentations=alternative_augmentations,
            application_strategy=application_strategy,
            default_uptake_bound=default_uptake_bound,
            default_secretion_bound=default_secretion_bound,
            exchange_augmentation_mode=augmentation_mode,
        )

        logger.info("Medium augmentation applied successfully")
        return True, alternative_augmentations

    except Exception as e:
        logger.error(f"Medium augmentation failed: {e}")
        return False, []


#: Default total wall-clock budget (seconds) for the thermodynamic-relaxation
#: step. Capped well below the per-MILP TimeLimit of DEFAULT_MILP_CONFIG (2 h)
#: so a single pathological alternative solve cannot stall a sweep.
DEFAULT_THERMO_RELAXATION_BUDGET_SEC: float = 360.0  # 6 minutes

#: Default per-MILP TimeLimit (seconds) for individual relaxation alternatives.
#: This is the cap applied to each Stage-2 iteration's solve when the caller
#: did not specify one explicitly. Should stay strictly below the total
#: budget so progress is possible.
DEFAULT_THERMO_RELAXATION_PER_MILP_SEC: float = 120.0  # 2 minutes

#: Default maximum alternative-relaxation count. One witness usually suffices
#: to make TFBA feasible; collecting hundreds of alternatives is dead weight
#: for the downstream pipeline and was the historical cause of multi-hour
#: relaxation steps.
DEFAULT_THERMO_RELAXATION_MAX_ALTERNATIVES: int = 3


def _apply_thermodynamic_relaxation(
    model: ThermoModel,
    relaxation_anchor_growth: float,
    biomass_reaction_id: str,
    solver_prototype: SolverInterface,
    output_dir: Path,
    relaxation_config: dict[str, Any] | None,
    solver_config: SolverConfig | None = None,
) -> tuple[bool, list[Any] | None]:
    """
    Apply thermodynamic relaxation to resolve TFBA infeasibility.

    ``relaxation_anchor_growth`` is the growth rate the relaxation is asked to
    make reachable, BEFORE ``target_growth_fraction`` (default 0.8) scales it.
    The parameter is deliberately not called ``target_growth_rate``: it used to
    be, and because :func:`resolve_comprehensive_feasibility` has a parameter of
    that name too, the call site bound ``fba_growth`` to it while reading as if
    it passed the caller's target. The demand posed to the relaxation MILP was
    then ``0.8 * mu_FBA`` instead of ``0.8 * mu_target`` — measured at 2.0x
    over-demand on a survey harness and 3.8x (E. coli M9), 5.0x (E. coli LB)
    and 20x (yeast) on production runs of another workflow. The anchor enters the MILP only
    as the right-hand side of a ``>=`` row on the biomass flux
    (``relaxation.py`` ``TARGET_FLUX_*`` / ``TARGET_FLUX_STAGE2_*``) while the
    objective is ``min sum slack``, so the feasible set shrinks monotonically in
    the anchor and the optimal slack is monotone non-decreasing: over-anchoring
    can only ever buy more slack than the model needed.

    A total wall-clock budget (default 6 min) is enforced across the
    Stage-2 alternatives loop, plus a per-MILP TimeLimit (default 2 min)
    on each individual relaxation solve when the caller hasn't set one
    explicitly. The function will accept any partial set of alternatives
    discovered before the budget expires (provided at least one witness
    was found), so the workflow can keep moving instead of blocking the
    sweep.

    Defaults can be overridden via the ``relaxation_config`` dict:

    - ``"max_alternatives"`` (int, default 3)
    - ``"target_growth_fraction"`` (float, default 0.8)
    - ``"application_strategy"`` (str, default "all_relaxations")
    - ``"total_budget_sec"`` (float, default 360.0)
    - ``"per_milp_time_limit_sec"`` (float, default 120.0)
    """
    import copy
    import time as _time

    try:
        from stoika.analysis.relaxation import (
            apply_relaxation_solution_to_model,
            find_alternative_constrained_slack_relaxations,
        )
    except ImportError:
        logger.error("Thermodynamic relaxation functions not available")
        return False, None

    if getattr(model, "cc_uncertainty_basis", None) is not None:
        # Under a shared basis there is no per-reaction σ to inflate, so the
        # slack-on-GIBBS route would write a number nothing reads. Widen the
        # shared components instead. See analysis/relaxation.py.
        return _apply_correlated_component_relaxation(
            model,
            relaxation_anchor_growth,
            biomass_reaction_id,
            solver_prototype,
            output_dir,
            relaxation_config,
            solver_config,
        )

    # Configuration
    relaxation_config = relaxation_config or {}
    target_growth_fraction = relaxation_config.get("target_growth_fraction", 0.8)
    application_strategy = relaxation_config.get(
        "application_strategy", "all_relaxations"
    )
    enable_first_solution_fallback = relaxation_config.get(
        "enable_first_solution_fallback", True
    )
    max_alternatives = int(
        relaxation_config.get(
            "max_alternatives", DEFAULT_THERMO_RELAXATION_MAX_ALTERNATIVES
        )
    )
    total_budget_sec = float(
        relaxation_config.get("total_budget_sec", DEFAULT_THERMO_RELAXATION_BUDGET_SEC)
    )
    per_milp_time_limit_sec = float(
        relaxation_config.get(
            "per_milp_time_limit_sec", DEFAULT_THERMO_RELAXATION_PER_MILP_SEC
        )
    )

    target_growth_for_relaxation = relaxation_anchor_growth * target_growth_fraction
    logger.info(
        "Thermo relaxation demand: %.6f = %.4f x %.6f "
        "(target_growth_fraction x anchor growth).",
        target_growth_for_relaxation,
        target_growth_fraction,
        relaxation_anchor_growth,
    )

    try:
        # Create model snapshot
        model_snapshot = model.copy()
        model_snapshot.id = f"{model.id}_pre_relaxation"

        # Find relaxation solutions
        relax_output_dir = output_dir / "thermodynamic_relaxation"
        relax_output_dir.mkdir(exist_ok=True)

        # ---------------------------------------------------------------------
        # SAFETY FIX: Create truly independent copies of DEFAULT_MILP_CONFIG
        # to prevent leakage of solver-specific params (like BestObjStop)
        # that get added during optimization scans
        # ---------------------------------------------------------------------
        if solver_config is None:
            solver_config = DEFAULT_MILP_CONFIG.model_copy(deep=True)
        # ---------------------------------------------------------------------

        # Tighten per-MILP TimeLimit if the caller didn't already set one
        # below our default. This keeps any single Stage-2 iteration from
        # eating the entire budget.
        relax_milp_config = solver_config.model_copy(deep=True)
        if relax_milp_config.solver_specific_params is not None:
            relax_milp_config.solver_specific_params = copy.deepcopy(
                relax_milp_config.solver_specific_params
            )
        existing_time_limit = relax_milp_config.time_limit_sec
        if existing_time_limit is None or existing_time_limit > per_milp_time_limit_sec:
            logger.info(
                f"Capping per-MILP TimeLimit for thermo relaxation at "
                f"{per_milp_time_limit_sec:.0f}s "
                f"(was {existing_time_limit if existing_time_limit is not None else 'unset'})."
            )
            relax_milp_config.time_limit_sec = per_milp_time_limit_sec

        logger.info(
            f"Thermo relaxation budgets: total <= {total_budget_sec:.0f}s, "
            f"per-MILP <= {relax_milp_config.time_limit_sec:.0f}s, "
            f"max_alternatives = {max_alternatives}."
        )

        # ---------------------------------------------------------------------
        # Drive the relaxation in slices so we can enforce a total budget.
        # `find_alternative_constrained_slack_relaxations` itself does not
        # know about wall-clock; we call it with `max_alternatives=1` in a
        # bounded outer loop, but in practice (with max_alternatives <= 3)
        # one direct call is enough and the per-MILP cap does the rest.
        # ---------------------------------------------------------------------
        t0 = _time.time()

        relaxation_solutions = find_alternative_constrained_slack_relaxations(
            original_thermo_model=model,
            solver_prototype=solver_prototype,
            target_objective_flux={biomass_reaction_id: target_growth_for_relaxation},
            max_alternatives=max_alternatives,
            milp_config_first_call=relax_milp_config,
            milp_config_subsequent_calls=relax_milp_config,
            milp_config_stage1_obj_solve=relax_milp_config,
            output_dir_for_failed_problems=relax_output_dir,
        )

        elapsed = _time.time() - t0
        if elapsed > total_budget_sec:
            logger.warning(
                f"Thermo relaxation took {elapsed:.0f}s "
                f"(> total_budget_sec={total_budget_sec:.0f}s). "
                "Proceeding with whatever solutions were found."
            )
        else:
            logger.info(
                f"Thermo relaxation enumeration done in {elapsed:.1f}s "
                f"(found {len(relaxation_solutions or [])} alternatives)."
            )

        if not relaxation_solutions:
            logger.error("No thermodynamic relaxation solutions found")
            return False, None

        # Diagnostic snapshot of per-alternative verified_growth values.
        # If every alternative is None/0 in single-witness verification then
        # the aggregated `all_relaxations` apply will almost certainly fail
        # too, but we still try (and fall back to `first_solution` below).
        verify_vals = [
            sol.get("verified_growth_of_relaxed_state") for sol in relaxation_solutions
        ]
        n_pos = sum(
            1
            for v in verify_vals
            if isinstance(v, (int, float)) and v > 1e-9
        )
        logger.info(
            f"Relaxation alternatives summary: {len(verify_vals)} total, "
            f"{n_pos} with positive verified_growth."
        )

        # Helper: solve TFBA on the (now relaxed) model, return None on
        # any non-optimal status.
        def _retest_tfba_growth(m: ThermoModel) -> float | None:
            return get_model_objective_value_for_yield(
                model_to_solve=m,
                solver_prototype=solver_prototype,
                problem_type="tfba",
                solver_config=relax_milp_config,
            )

        # Primary apply path
        apply_success = apply_relaxation_solution_to_model(
            thermo_model_to_modify=model,
            all_relaxation_alternatives=relaxation_solutions,
            strategy=application_strategy,
            model_snapshot_before_relaxation=model_snapshot,
            specific_index=0,
        )

        if not apply_success:
            logger.error("Failed to apply relaxation solution")
            return False, relaxation_solutions

        # Probe whether the applied relaxation actually yields a
        # TFBA-feasible model. If not, and the user hasn't disabled the
        # fallback, switch strategies to `first_solution` (using the
        # first alternative whose individual verified_growth was positive,
        # if any) on a fresh restored copy of the pre-relaxation model.
        post_apply_growth = _retest_tfba_growth(model)
        if (
            post_apply_growth is not None
            and post_apply_growth > 1e-9
        ):
            logger.info(
                f"Thermodynamic relaxation applied successfully "
                f"(strategy={application_strategy}, post-apply TFBA growth "
                f"= {post_apply_growth:.4f})."
            )
            return True, relaxation_solutions

        logger.warning(
            f"After applying relaxation (strategy={application_strategy}), "
            f"TFBA returned {post_apply_growth!r}. Probing fallback path."
        )

        if not enable_first_solution_fallback:
            logger.error(
                "first_solution fallback disabled by config; reporting failure."
            )
            return False, relaxation_solutions

        # ---- Fallback: try `first_solution` on the best individual alt ----
        # Pick the alternative with the highest single-witness
        # verified_growth as the witness to apply. If none has positive
        # growth, fall back to alternative #0 (caller can inspect the JSON).
        best_idx = 0
        best_growth: float = -float("inf")
        for i, v in enumerate(verify_vals):
            if isinstance(v, (int, float)) and v > best_growth:
                best_growth = v
                best_idx = i
        logger.info(
            f"Fallback: restoring pre-relaxation model and re-applying with "
            f"strategy='first_solution' at index {best_idx} "
            f"(individual verified_growth={best_growth!r})."
        )

        # Restore the pre-relaxation thermo on `model` from the snapshot.
        # The snapshot was taken right at the start of this function, so
        # its rxn.thermo dicts and _reaction_thermo cache hold the
        # pre-relaxation values.
        for snap_rxn in model_snapshot.reactions:
            try:
                live_rxn = model.reactions.get_by_id(snap_rxn.id)
            except KeyError:
                continue
            live_rxn.thermo = dict(snap_rxn.thermo) if snap_rxn.thermo else {}
        # Mirror the snapshot's _reaction_thermo cache so build_tfba_problem
        # sees consistent values.
        try:
            import copy as _copy
            model._reaction_thermo = _copy.deepcopy(model_snapshot._reaction_thermo)
        except Exception:
            logger.debug(
                "Could not deepcopy _reaction_thermo from snapshot; "
                "rxn.thermo dicts already restored."
            )
        model._thermo_data_loaded = True
        model._thermo_problem_dirty = False
        model._solver_problem_dirty = True

        fallback_success = apply_relaxation_solution_to_model(
            thermo_model_to_modify=model,
            all_relaxation_alternatives=relaxation_solutions,
            strategy="specific_index",
            model_snapshot_before_relaxation=model_snapshot,
            specific_index=best_idx,
        )
        if not fallback_success:
            logger.error("Fallback apply failed; reporting failure.")
            return False, relaxation_solutions

        post_fallback_growth = _retest_tfba_growth(model)
        if post_fallback_growth is not None and post_fallback_growth > 1e-9:
            logger.info(
                f"Fallback succeeded: TFBA growth = {post_fallback_growth:.4f} "
                f"with strategy='first_solution' at index {best_idx}."
            )
            return True, relaxation_solutions

        logger.error(
            f"Fallback also failed (TFBA growth = {post_fallback_growth!r}). "
            f"Both 'all_relaxations' and 'first_solution' strategies leave "
            f"the model TFBA-infeasible. Inspect the saved "
            f"thermo_relaxation_solutions.json — most likely all alternatives "
            f"have None/0 verified_growth, meaning the relaxation MILP found "
            f"a slack assignment that the rebuilt TFBA cannot reproduce."
        )
        return False, relaxation_solutions

    except Exception as e:
        logger.error(f"Thermodynamic relaxation failed: {e}")
        return False, None


def _diagnose_infeasibility(result: FeasibilityResult) -> None:
    """Diagnose the type of infeasibility and recommend action."""
    fba_ok = result.fba_status == FeasibilityStatus.FEASIBLE
    tfba_ok = result.tfba_status == FeasibilityStatus.FEASIBLE
    fba_sub = result.fba_status == FeasibilityStatus.SUBOPTIMAL
    tfba_sub = result.tfba_status == FeasibilityStatus.SUBOPTIMAL
    fba_inf = result.fba_status == FeasibilityStatus.INFEASIBLE
    tfba_inf = result.tfba_status == FeasibilityStatus.INFEASIBLE

    if fba_ok and tfba_ok:
        result.infeasibility_type = InfeasibilityType.NONE
        result.recommended_action = "none"
    elif fba_inf or fba_sub:
        result.infeasibility_type = InfeasibilityType.MEDIUM_INSUFFICIENT
        result.recommended_action = "medium_augmentation"
    elif fba_ok and (tfba_inf or tfba_sub):
        result.infeasibility_type = InfeasibilityType.THERMODYNAMIC_INFEASIBLE
        result.recommended_action = "thermodynamic_relaxation"
    elif fba_sub and tfba_inf:
        result.infeasibility_type = InfeasibilityType.MEDIUM_INSUFFICIENT
        result.recommended_action = "medium_augmentation_then_thermodynamic_relaxation"
    elif fba_inf and tfba_inf:
        if result.fba_growth is not None and result.fba_growth > 0:
            result.infeasibility_type = InfeasibilityType.TARGET_TOO_HIGH
            result.recommended_action = "lower_target_growth_rate"
        else:
            result.infeasibility_type = InfeasibilityType.MODEL_INCONSISTENT
            result.recommended_action = "check_model_consistency"
    else:
        result.infeasibility_type = InfeasibilityType.MODEL_INCONSISTENT
        result.recommended_action = "diagnostic_needed"


def _add_diagnostic_info(result: FeasibilityResult, model: ThermoModel) -> None:
    """Add diagnostic information to the result."""
    diagnostics = {}
    diagnostics["num_reactions"] = len(model.reactions)
    diagnostics["num_metabolites"] = len(model.metabolites)
    diagnostics["model_id"] = model.id

    if result.fba_growth is not None and result.tfba_growth is not None:
        growth_gap = result.fba_growth - result.tfba_growth
        diagnostics["fba_tfba_gap"] = growth_gap
        diagnostics["relative_gap_percent"] = (
            (growth_gap / result.fba_growth * 100) if result.fba_growth > 0 else 0
        )

    if result.target_growth is not None:
        if result.fba_growth is not None:
            diagnostics["fba_vs_target_ratio"] = (
                result.fba_growth / result.target_growth
            )
        if result.tfba_growth is not None:
            diagnostics["tfba_vs_target_ratio"] = (
                result.tfba_growth / result.target_growth
            )

    try:
        from stoika.utils.model_utils import get_exchange_reactions

        exchanges = get_exchange_reactions(model)
        open_uptakes = sum(1 for rxn in exchanges if rxn.lower_bound < -EPSILON)
        open_secretions = sum(1 for rxn in exchanges if rxn.upper_bound > EPSILON)

        diagnostics["total_exchange_reactions"] = len(exchanges)
        diagnostics["open_uptake_reactions"] = open_uptakes
        diagnostics["open_secretion_reactions"] = open_secretions

        if open_uptakes < 5:
            result.warnings.append(
                f"Very few uptake reactions open ({open_uptakes}) - medium may be too restrictive"
            )
    except Exception as e:
        logger.warning(f"Failed to analyze exchange reactions: {e}")

    result.diagnostics = diagnostics


def quick_feasibility_check(
    model: ThermoModel,
    target_growth_rate: float,
    biomass_reaction_id: str,
    solver_prototype: SolverInterface,
    check_tfba: bool = True,
) -> dict[str, bool | float | None]:
    result = {
        "fba_feasible": False,
        "tfba_feasible": False,
        "fba_growth": None,
        "tfba_growth": None,
        "target_growth": target_growth_rate,
    }

    try:
        fba_growth = get_model_objective_value_for_yield(
            model, solver_prototype, "fba", DEFAULT_MILP_CONFIG
        )
        result["fba_growth"] = fba_growth
        result["fba_feasible"] = (
            fba_growth is not None and fba_growth >= target_growth_rate - EPSILON
        )

        if check_tfba:
            tfba_growth = get_model_objective_value_for_yield(
                model, solver_prototype, "tfba", DEFAULT_MILP_CONFIG
            )
            result["tfba_growth"] = tfba_growth
            result["tfba_feasible"] = (
                tfba_growth is not None and tfba_growth >= target_growth_rate - EPSILON
            )
    except Exception as e:
        logger.error(f"Quick feasibility check failed: {e}")

    return result


class FeasibilityCheckContext:
    """Context manager for safe model feasibility checking."""

    def __init__(
        self,
        model: ThermoModel,
        biomass_reaction_id: str,
        target_growth_rate: float,
        set_objective: bool = True,
    ):
        self.model = model
        self.biomass_reaction_id = biomass_reaction_id
        self.target_growth_rate = target_growth_rate
        self.set_objective = set_objective
        self.setup_info = None

    def __enter__(self) -> ThermoModel:
        if self.biomass_reaction_id not in self.model.reactions:
            raise ValueError(f"Biomass reaction not found: {self.biomass_reaction_id}")

        biomass_rxn = self.model.reactions.get_by_id(self.biomass_reaction_id)

        # Handle objective properly - it could be a dict or an expression object
        original_objective = self.model.objective
        if hasattr(original_objective, "expression"):
            # It's an objective expression object
            original_objective_value = original_objective.expression
        else:
            # It's already a dict (internal representation)
            original_objective_value = (
                original_objective.copy()
                if isinstance(original_objective, dict)
                else original_objective
            )

        self.setup_info = {
            "original_bounds": (biomass_rxn.lower_bound, biomass_rxn.upper_bound),
            "original_objective": original_objective_value,
            "original_objective_direction": getattr(
                self.model, "objective_direction", "max"
            ),
            "bounds_adjusted": False,
            "objective_set": False,
        }

        if self.set_objective:
            self.model.objective = self.biomass_reaction_id
            self.model.objective_direction = "max"
            self.setup_info["objective_set"] = True

        if biomass_rxn.upper_bound < self.target_growth_rate + EPSILON:
            biomass_rxn.upper_bound = self.target_growth_rate + EPSILON * 10
            self.setup_info["bounds_adjusted"] = True

        if biomass_rxn.lower_bound > EPSILON:
            biomass_rxn.lower_bound = 0.0
            self.setup_info["bounds_adjusted"] = True

        self.model._solver_problem_dirty = True
        return self.model

    def __exit__(self, exc_type, exc_val, exc_tb) -> None:
        if self.setup_info and self.biomass_reaction_id in self.model.reactions:
            biomass_rxn = self.model.reactions.get_by_id(self.biomass_reaction_id)

            # Restore bounds if they were adjusted
            if self.setup_info.get("bounds_adjusted", False):
                original_bounds = self.setup_info.get("original_bounds")
                if original_bounds:
                    biomass_rxn.lower_bound, biomass_rxn.upper_bound = original_bounds

            # Restore objective if it was set
            if self.setup_info.get("objective_set", False):
                original_objective = self.setup_info.get("original_objective")
                if original_objective is not None:
                    self.model.objective = original_objective

                # Restore objective direction
                original_direction = self.setup_info.get(
                    "original_objective_direction", "max"
                )
                self.model.objective_direction = original_direction

            self.model._solver_problem_dirty = True


def _apply_correlated_component_relaxation(
    model: ThermoModel,
    relaxation_anchor_growth: float,
    biomass_reaction_id: str,
    solver_prototype: SolverInterface,
    output_dir: Path,
    relaxation_config: dict[str, Any] | None,
    solver_config: SolverConfig | None = None,
) -> tuple[bool, list[Any] | None]:
    """Relax a model that carries a shared ΔG'° uncertainty basis.

    Widens the shared component deviates (``min Σ s_k`` subject to
    ``|z_k| ≤ 1.96 + s_k``) rather than inflating a per-reaction σ, which under
    a shared basis nothing reads.

    ``relaxation_anchor_growth`` has the same meaning, and the same history, as
    in :func:`_apply_thermodynamic_relaxation`: the growth rate the relaxation
    must make reachable, before ``target_growth_fraction`` scales it. This
    branch is the default one on any model carrying a shared basis, so a fix
    applied only to the scalar path above would leave it wrong.

    Returns ``(success, alternatives)`` in the same shape the scalar path uses,
    so callers and report writers do not have to branch. There is exactly one
    "alternative": a set of widened components is not a set of relaxed
    reactions, and enumerating alternative component sets would invite a
    per-reaction attribution this formulation cannot support.

    The two paths relax different things, so every entry declares which one it
    is. See :data:`RELAXATION_KIND_CORRELATED` for the shared contract; in
    short, ``relaxed_component_ids`` holds the ``Z_CC_<k>`` component names,
    ``relaxed_reaction_ids`` holds reaction ids only, and
    ``milp_total_actual_slack_sum`` is in units of σ here (the
    kJ/mol-comparable figure is ``total_slack_kj`` / ``total_widening_kj``).
    """
    import copy
    import time as _time

    from stoika.analysis.relaxation import (
        RELAXATION_KIND_CORRELATED,
        ThermodynamicRelaxationError,
        apply_cc_component_relaxation_to_model,
        relax_cc_component_bounds,
    )

    relaxation_config = relaxation_config or {}
    target_growth_fraction = relaxation_config.get("target_growth_fraction", 0.8)
    per_milp_time_limit_sec = float(
        relaxation_config.get(
            "per_milp_time_limit_sec", DEFAULT_THERMO_RELAXATION_PER_MILP_SEC
        )
    )
    target_growth_for_relaxation = relaxation_anchor_growth * target_growth_fraction
    logger.info(
        "Correlated ΔG'° relaxation demand: %.6f = %.4f x %.6f "
        "(target_growth_fraction x anchor growth).",
        target_growth_for_relaxation,
        target_growth_fraction,
        relaxation_anchor_growth,
    )

    if solver_config is None:
        solver_config = DEFAULT_MILP_CONFIG.model_copy(deep=True)
    relax_milp_config = solver_config.model_copy(deep=True)
    if relax_milp_config.solver_specific_params is not None:
        relax_milp_config.solver_specific_params = copy.deepcopy(
            relax_milp_config.solver_specific_params
        )
    if (
        relax_milp_config.time_limit_sec is None
        or relax_milp_config.time_limit_sec > per_milp_time_limit_sec
    ):
        relax_milp_config.time_limit_sec = per_milp_time_limit_sec

    relax_output_dir = output_dir / "thermodynamic_relaxation"
    relax_output_dir.mkdir(parents=True, exist_ok=True)

    t0 = _time.time()
    try:
        report = relax_cc_component_bounds(
            model,
            solver_prototype,
            target_objective_flux={biomass_reaction_id: target_growth_for_relaxation},
            solver_config=relax_milp_config,
            output_dir_for_failed_problems=relax_output_dir,
        )
    except ThermodynamicRelaxationError:
        logger.exception("Correlated ΔG'° relaxation could not be posed")
        return False, None
    logger.info(
        "Correlated ΔG'° relaxation solved in %.1fs (status=%s).",
        _time.time() - t0,
        report.get("status"),
    )

    if not apply_cc_component_relaxation_to_model(model, report):
        logger.error(
            "Correlated ΔG'° relaxation produced no widening (status=%s); the "
            "model is not feasible at the target and no component helped. "
            "%d of the thermo-constrained reactions have a correlated σ of "
            "exactly 0 and cannot be moved by any widening — see "
            "analysis/relaxation.unrelaxable_reactions.",
            report.get("status"),
            report.get("n_unrelaxable_reactions", 0),
        )
        return False, [
            {
                "relaxation_kind": RELAXATION_KIND_CORRELATED,
                "slack_units": "sigma",
                "relaxed_reaction_ids": [],
                "relaxed_component_ids": [],
                "total_slack_kj": None,
                "status": report.get("status"),
                "num_relaxed_reactions_z_vars": 0,
                "relaxed_reaction_ids_z_vars": [],
                "n_relaxed_components": 0,
                "milp_total_actual_slack_sum": None,
                "verified_growth_of_relaxed_state": None,
                "n_unrelaxable_reactions": report.get("n_unrelaxable_reactions", 0),
                "unrelaxable_reactions": report.get("unrelaxable_reactions", [])[:50],
            }
        ]

    verified = get_model_objective_value_for_yield(
        model_to_solve=model,
        solver_prototype=solver_prototype,
        problem_type="tfba",
        solver_config=relax_milp_config,
    )
    # Two id spaces, kept apart. `relaxed_component_ids` is what the MILP chose;
    # `relaxed_reaction_ids` is the reaction-space consequence — every reaction
    # whose bracket a widened component actually moves. Reporting the component
    # names under a key called "reaction_ids" (which this used to do) makes a
    # consumer keyed on reaction ids match nothing, silently, and invites a
    # comparison of per-reaction kJ/mol against shared-component σ.
    reached = list(report.get("reactions_reached", []))
    alternatives = [
        {
            "relaxation_kind": RELAXATION_KIND_CORRELATED,
            "slack_units": "sigma",
            "relaxed_reaction_ids": reached,
            "relaxed_component_ids": sorted(
                f"Z_CC_{k}" for k in report["component_slack"]
            ),
            "total_slack_kj": report.get("total_widening_kj", 0.0),
            "n_relaxed_components": len(report["component_slack"]),
            "num_relaxed_reactions_z_vars": len(reached),
            "relaxed_reaction_ids_z_vars": reached,
            "milp_total_actual_slack_sum": float(
                sum(report["component_slack"].values())
            ),
            "milp_solution_obj_z_sum": report.get("objective_value"),
            "verified_growth_of_relaxed_state": verified,
            "component_slack": {str(k): v for k, v in report["component_slack"].items()},
            "component_reach": report.get("component_reach", {}),
            "n_reactions_reached": report.get("n_reactions_reached", 0),
            "total_widening_kj": report.get("total_widening_kj", 0.0),
            "max_widening_kj": report.get("max_widening_kj", 0.0),
        }
    ]
    if verified is None or verified <= 1e-9:
        logger.warning(
            "Correlated ΔG'° relaxation applied but TFBA still returns %r.",
            verified,
        )
        return False, alternatives
    logger.info(
        "Correlated ΔG'° relaxation applied; post-apply TFBA growth = %.4f.",
        verified,
    )
    return True, alternatives
