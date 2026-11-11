# src/stoika/utils/model_preparation.py
import json
import logging
from pathlib import Path
from typing import TYPE_CHECKING, Optional, Any, Dict

from stoika.analysis.relaxation import (
    find_alternative_constrained_slack_relaxations,
    apply_relaxation_solution_to_model,
    ThermoRelaxationApplicationStrategy,
)
from stoika.analysis.yield_analysis import get_model_objective_value_for_yield
from stoika.preprocessing.bound_tightening import adjust_reaction_bounds
from stoika.solvers.config import (
    DEFAULT_MILP_CONFIG,
    SolverConfig,
)
from stoika.utils.numerics import EPSILON

if TYPE_CHECKING:
    from stoika.core.base_metabolic_model import BaseMetabolicModel
    from stoika.core.thermo_model import ThermoModel
    from stoika.solvers import SolverInterface

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


def load_prepare_and_ensure_thermo_feasible(
    model_filepath: Path,
    thermo_data_filepath: Path,
    solver_prototype: "SolverInterface",
    biomass_reaction_id: str,
    # Removed glucose_exchange_id and glucose_uptake_rate as they are not
    # strictly necessary for this general utility function.
    # The FBA check will now be done with broadly open exchanges.
    fba_target_growth_fraction: float,
    default_flux_bound_magnitude: float,
    standard_bigm_for_bound_adjust: float,
    solver_config_lp: Optional[SolverConfig] = None,
    solver_config_milp: Optional[SolverConfig] = None,
    lexicon_filepath: Optional[Path] = None,
    compartment_data_filepath: Optional[Path] = None,
    model_id_suffix: str = "_prepared",
    thermo_relaxation_application_strategy: ThermoRelaxationApplicationStrategy = "all_relaxations",
    max_thermo_relaxation_alternatives: int = 10,
    thermo_relaxation_specific_index: int = 0,
    output_directory: Optional[Path] = None, # For saving debug LPs from relaxation
) -> Optional["ThermoModel"]:
    # --- Local Imports to prevent circular dependencies ---
    from stoika.core import BaseMetabolicModel, ThermoModel
    from stoika.io.json_importer import load_model_from_json
    from stoika.io.sbml_importer import load_cobra_model_from_sbml # For SBML
    # from_cobra_model is also in sbml_importer, but load_cobra_model_from_sbml already returns BaseMetabolicModel

    logger.info(f"--- Utility: Loading, Preparing, and Ensuring Thermo Feasibility for: {model_filepath.name} ---")

    if not model_filepath.exists():
        logger.error(f"Model file not found: {model_filepath}")
        return None

    base_model_loaded: Optional[BaseMetabolicModel] = None
    try:
        if model_filepath.suffix.lower() == ".json":
            base_model_loaded = load_model_from_json(str(model_filepath))
            logger.info(f"Loaded BaseMetabolicModel from JSON: {model_filepath.name}")
        elif model_filepath.suffix.lower() in [".xml", ".sbml"]:
            # load_cobra_model_from_sbml from stoika.io.sbml_importer
            # already returns a stoika.BaseMetabolicModel
            base_model_loaded = load_cobra_model_from_sbml(str(model_filepath))
            logger.info(f"Loaded and converted SBML model to BaseMetabolicModel: {model_filepath.name}")
        else:
            logger.error(f"Unsupported model file format: {model_filepath.suffix}")
            return None
    except Exception as e:
        logger.error(f"Error loading base model from {model_filepath}: {e}", exc_info=True)
        return None

    if not base_model_loaded:
        logger.error("Failed to load base model.")
        return None

    # Adjust bounds on the loaded BaseMetabolicModel
    adjust_reaction_bounds(
        base_model_loaded, default_flux_bound_magnitude, standard_bigm_for_bound_adjust
    )

    # --- Perform FBA on the base_model_loaded to get reference growth ---
    # Create a copy for FBA to avoid altering the main loaded model's exchange bounds yet
    model_for_fba_ref = base_model_loaded.copy()
    model_for_fba_ref.id = f"{base_model_loaded.id}_fba_ref_check"

    if biomass_reaction_id not in model_for_fba_ref.reactions:
        logger.error(f"Biomass reaction '{biomass_reaction_id}' not found in model '{model_for_fba_ref.id}'. Cannot perform FBA.")
        return None
    model_for_fba_ref.objective = biomass_reaction_id
    model_for_fba_ref.objective_direction = "max"

    # Open all exchanges broadly for this general FBA max growth potential check
    for ex_rxn in model_for_fba_ref.reactions.query(lambda r: r.is_exchange):
        # To allow uptake if the reaction was originally defined as reversible or uptake-enabling
        original_lb_for_fba, _ = base_model_loaded.reactions.get_by_id(ex_rxn.id).bounds # Check original directionality
        ex_rxn.lower_bound = -default_flux_bound_magnitude if original_lb_for_fba < -EPSILON else 0.0
        ex_rxn.upper_bound = default_flux_bound_magnitude
    model_for_fba_ref._solver_problem_dirty = True

    active_lp_config = (
        solver_config_lp
        if solver_config_lp is not None
        else DEFAULT_MILP_CONFIG.model_copy(deep=True)
    )
    z_fba_opt = get_model_objective_value_for_yield(
        model_for_fba_ref,
        solver_prototype,
        problem_type="fba",
        solver_config=active_lp_config,
    )

    if z_fba_opt is None or z_fba_opt < EPSILON:
        logger.warning(f"FBA optimal growth (broad medium) on '{base_model_loaded.id}' is zero or undetermined (Z_fba={z_fba_opt}). Target for thermo feasibility might be unreliable.")
        # Proceeding, but target_thermo_growth_abs will be very small or zero.
        target_thermo_growth_abs = 1e-6 # A tiny positive value to aim for if FBA is zero
    else:
        target_thermo_growth_abs = fba_target_growth_fraction * z_fba_opt
    
    logger.info(f"Reference FBA optimal growth (broad medium) for '{base_model_loaded.id}': {z_fba_opt if z_fba_opt is not None else 'N/A':.6f}")
    logger.info(f"Target absolute TFBA growth for thermo feasibility: {target_thermo_growth_abs:.6f}")

    # --- Initialize ThermoModel ---
    thermo_model_id = f"{base_model_loaded.id}{model_id_suffix}"
    thermo_model: ThermoModel = ThermoModel(
        base_model_loaded, # Use the loaded and bounds-adjusted base model
        name=thermo_model_id,
        # Pass other thermo params like temperature, min/max_log_concentration from a config if this function were to take a full config object
        # For now, they will use ThermoModel defaults unless set after this call by the user.
    )
    
    # --- Load Thermo-specific Data and Prepare ---
    if lexicon_filepath or compartment_data_filepath:
        thermo_model.load_lexicon_and_compartment_data(
            str(lexicon_filepath) if lexicon_filepath else None,
            str(compartment_data_filepath) if compartment_data_filepath else None,
        )
    if not thermo_data_filepath.exists():
        logger.error(f"Thermo data file not found: {thermo_data_filepath}")
        return None
    try:
        with open(thermo_data_filepath, encoding="utf-8") as f:
            thermo_data_dict = json.load(f)
        thermo_model.load_thermo_data_from_dict(thermo_data_dict)
        thermo_model.prepare_thermo_data(
            assume_input_dgf_units=thermo_model.thermo_db_units
        )
    except Exception as e:
        logger.error(f"Error loading/preparing thermo data for {thermo_model.id}: {e}", exc_info=True)
        return None

    # --- Check TFBA Feasibility & Relax if Necessary ---
    thermo_model.objective = biomass_reaction_id
    thermo_model.objective_direction = "max"
    active_milp_config = (
        solver_config_milp
        if solver_config_milp is not None
        else DEFAULT_MILP_CONFIG.model_copy(deep=True)
    )

    # Create a copy for the initial TFBA check with broad exchanges
    thermo_model_for_check = thermo_model.copy()
    thermo_model_for_check.id = f"{thermo_model.id}_tfba_relax_check"
    for ex_rxn in thermo_model_for_check.reactions.query(lambda r: r.is_exchange):
        original_lb_check, _ = thermo_model.reactions.get_by_id(ex_rxn.id).bounds # Check bounds from the main thermo_model
        ex_rxn.lower_bound = -default_flux_bound_magnitude if original_lb_check < -EPSILON else 0.0
        ex_rxn.upper_bound = default_flux_bound_magnitude
    thermo_model_for_check._solver_problem_dirty = True


    z_tfba_initial = get_model_objective_value_for_yield(
        thermo_model_for_check, # Use the copy with broad exchanges
        solver_prototype,
        problem_type="tfba",
        solver_config=active_milp_config,
    )
    z_tfba_initial_val = z_tfba_initial if z_tfba_initial is not None else -float("inf")

    # The model to be returned and potentially modified by relaxation
    final_thermo_model: ThermoModel = thermo_model 

    if z_tfba_initial_val < target_thermo_growth_abs - EPSILON:
        logger.info(
            f"Initial TFBA growth ({z_tfba_initial_val:.6f}) on '{thermo_model.id}' (broad medium) < target ({target_thermo_growth_abs:.6f}). Attempting relaxation..."
        )
        # Snapshot *before* find_alternative_constrained_slack_relaxations,
        # as it takes the original_thermo_model which might be modified by its Stage 1 solve
        # if not copied internally by that function. The apply_relaxation then modifies final_thermo_model.
        model_snapshot_before_relax = thermo_model.copy() 
        model_snapshot_before_relax.id = f"{thermo_model.id}_snap_pre_relax"

        output_dir_relax_lps = output_directory or Path("./temp_model_prep_relax_lps")
        output_dir_relax_lps = output_dir_relax_lps / "thermo_relaxation_util"
        output_dir_relax_lps.mkdir(parents=True, exist_ok=True)

        relaxation_alternatives = find_alternative_constrained_slack_relaxations(
            original_thermo_model=thermo_model, # Pass the model to be potentially relaxed
            solver_prototype=solver_prototype,
            target_objective_flux={biomass_reaction_id: target_thermo_growth_abs},
            max_alternatives=max_thermo_relaxation_alternatives,
            milp_config_first_call=active_milp_config,
            milp_config_subsequent_calls=active_milp_config,
            milp_config_stage1_obj_solve=active_milp_config, 
            output_dir_for_failed_problems=output_dir_relax_lps,
            # direct_mode_uncertainty_handling="add_slacks_val"
        )

        if relaxation_alternatives:
            logger.info(f"Found {len(relaxation_alternatives)} relaxation alternatives for '{thermo_model.id}'.")
            applied = apply_relaxation_solution_to_model(
                thermo_model_to_modify=final_thermo_model, # This will modify final_thermo_model (which is thermo_model)
                all_relaxation_alternatives=relaxation_alternatives,
                strategy=thermo_relaxation_application_strategy,
                model_snapshot_before_relaxation=model_snapshot_before_relax, 
                specific_index=thermo_relaxation_specific_index,
            )
            if applied:
                logger.info(f"Thermo relaxation (strategy: {thermo_relaxation_application_strategy}) applied to '{final_thermo_model.id}'.")
                # Verify growth on the modified model
                z_relaxed_tfba = get_model_objective_value_for_yield(
                    final_thermo_model, solver_prototype, problem_type="tfba", solver_config=active_milp_config
                )
                if z_relaxed_tfba is not None and z_relaxed_tfba >= target_thermo_growth_abs - EPSILON:
                    logger.info(f"Relaxed model '{final_thermo_model.id}' achieves target growth: {z_relaxed_tfba:.6f}")
                else:
                    logger.error(
                        f"Relaxation applied to '{final_thermo_model.id}', but target growth NOT achieved. Relaxed TFBA: {z_relaxed_tfba}. "
                        "Model state reflects the applied relaxation."
                    )
            else:
                logger.error(f"Failed to apply any relaxation solution to '{final_thermo_model.id}'. Model remains unrelaxed from this step.")
        else:
            logger.error(f"No relaxation alternatives found for '{final_thermo_model.id}'. Model remains unrelaxed.")
    else:
        logger.info(f"Initial TFBA growth {z_tfba_initial_val:.4f} on '{thermo_model.id}' (broad medium) meets target. No relaxation needed at this stage.")

    final_thermo_model._solver_problem_dirty = True
    logger.info(f"Model preparation utility complete for: {final_thermo_model.id}")
    return final_thermo_model