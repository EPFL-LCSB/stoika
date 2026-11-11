# src/stoika/io/json_importer.py
"""
Importer functions to create stoika models from JSON files.
"""

import json
import logging
from typing import TYPE_CHECKING, Any, Union  # Added Union

from stoika.io.json_exporter import CC_STATE_KEY
from stoika.utils.exceptions import ModelError

if TYPE_CHECKING:
    from stoika.core.base_metabolic_model import BaseMetabolicModel
    from stoika.core.gene import StoikaGene
    from stoika.core.metabolite import StoikaMetabolite
    from stoika.core.thermo_model import ThermoModel


logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


def _is_likely_thermo_model_data(data: dict[str, Any]) -> bool:
    """
    Checks if the JSON data contains keys characteristic of a ThermoModel.
    """
    thermo_keys = [
        "temperature_k",
        "min_log_concentration",  # Note: previous JSON exporter used this
        "max_log_concentration",  # Note: previous JSON exporter used this
        "compartment_ph",
        "compartment_ionic_strength",
        "compartment_potential_mv",
        # "thermo_db_units" # Not strictly ThermoModel-only, but good indicator
    ]
    _ = thermo_keys  # retained for documentation; detection uses the subset below
    # More robust: check if *any* of the defining thermo keys are present.
    # ``cc_state`` is in the list so that a file carrying a correlated ΔG′°
    # block can never be shelled as a plain BaseMetabolicModel -- that route
    # skips _populate_thermo_model_attributes entirely, which would drop the
    # block without a word, i.e. the exact failure this key exists to remove.
    return any(
        key in data
        for key in [
            "temperature_k",
            "compartment_ph",
            "min_log_concentration",
            CC_STATE_KEY,
        ]
    )


def _populate_thermo_model_attributes(
    thermo_model: "ThermoModel",  # Expects a ThermoModel instance
    data: dict[str, Any],
) -> None:
    """Populates ThermoModel-specific attributes from JSON data."""
    # These should match the attributes saved by json_exporter.py for ThermoModel
    thermo_model.temperature_k = data.get(
        "temperature_k", thermo_model.temperature_k
    )  # Use existing default if not in JSON
    thermo_model.min_log_concentration = data.get(
        "min_log_concentration", thermo_model.min_log_concentration
    )
    thermo_model.max_log_concentration = data.get(
        "max_log_concentration", thermo_model.max_log_concentration
    )

    # Backward compatibility: older JSON snapshots carry a calculation_mode key.
    # The replication path was removed on 2026-05-12 (see
    # docs/legacy_comparison/thermo_audit_v1.md); log a note if a non-corrected
    # value is encountered, but otherwise ignore it.
    legacy_mode = data.get("calculation_mode")
    if legacy_mode and legacy_mode != "corrected":
        logger.info(
            "JSON snapshot carries legacy calculation_mode=%r; stoika now "
            "has a single canonical thermo path. Ignoring.",
            legacy_mode,
        )

    if "compartment_ph" in data and isinstance(data["compartment_ph"], dict):
        thermo_model.compartment_ph = data["compartment_ph"].copy()
    if "compartment_ionic_strength" in data and isinstance(
        data["compartment_ionic_strength"], dict
    ):
        thermo_model.compartment_ionic_strength = data[
            "compartment_ionic_strength"
        ].copy()
    if "compartment_potential_mv" in data and isinstance(
        data["compartment_potential_mv"], dict
    ):
        thermo_model.compartment_potential_mv = data["compartment_potential_mv"].copy()

    # ⭐ CRITICAL FIX: Restore compartment_log_concentration_bounds
    # This is essential for TFBA problem reconstruction - without it, bounds get recalculated
    # to incorrect default values, causing TFBA infeasibility even if the model was feasible before saving
    if "compartment_log_concentration_bounds" in data:
        thermo_model.compartment_log_concentration_bounds = {
            comp: tuple(bounds)  # Convert list back to tuple
            for comp, bounds in data["compartment_log_concentration_bounds"].items()
        }
        logger.info(
            f"Restored compartment_log_concentration_bounds for '{thermo_model.id}': "
            f"{thermo_model.compartment_log_concentration_bounds}"
        )
    else:
        # If not in JSON (old format or missing), warn about potential TFBA issues
        logger.warning(
            f"compartment_log_concentration_bounds not found in JSON for '{thermo_model.id}'. "
            "Using default/recalculated values from _initialize_compartment_thermo_conditions(). "
            "This may cause TFBA feasibility issues if model was relaxed or had custom bounds."
        )

    if "thermo_db_units" in data:  # From exporter
        thermo_model.thermo_db_units = data["thermo_db_units"]

    # The correlated ΔG′° uncertainty block, BEFORE the flags below. A file
    # that records a shared basis it cannot hand back raises here, which is the
    # whole point: the two lines after this used to mark such a model complete
    # and consistent, and every downstream re-prepare guard reads exactly those
    # two flags. See ThermoModel.load_cc_state_from_dict for why this raises
    # rather than leaving the model dirty.
    thermo_model.load_cc_state_from_dict(data.get(CC_STATE_KEY))

    # The .thermo dicts on metabolites and reactions should have been populated
    # by _convert_metabolites_from_json and _convert_reactions_from_json if they
    # were present in the JSON.
    #
    # ``_thermo_data_loaded`` used to be set True unconditionally, "assuming the
    # JSON was complete" -- so a saved FBA-as-TFBA model reported itself as
    # carrying thermodynamic data on the way back in. That is one reason the F1
    # gate is graded on the reactions rather than on this flag; it is also
    # simply wrong, so set it from what the file actually contained. The flag
    # still means "a database was loaded", NOT "any reaction has a usable dG":
    # a reaction can carry a thermo record with is_thermo_calculated=False.
    n_rxn_with_thermo = sum(1 for rxn in thermo_model.reactions if rxn.thermo)
    n_met_with_thermo = sum(1 for met in thermo_model.metabolites if met.thermo)
    thermo_model._thermo_data_loaded = bool(n_rxn_with_thermo or n_met_with_thermo)
    thermo_model._thermo_problem_dirty = False  # Assume consistent if loaded
    logger.info(
        f"Populated ThermoModel-specific attributes for '{thermo_model.id}'. "
        f"thermo_data_loaded={thermo_model._thermo_data_loaded} "
        f"({n_met_with_thermo} metabolites and {n_rxn_with_thermo} reactions "
        f"carry a thermo record in the file), thermo_problem_dirty=False."
    )


def _create_model_shell_from_json(  # Renamed from _create_base_model_from_json
    data: dict[str, Any], model_id_override: str | None
) -> Union["BaseMetabolicModel", "ThermoModel"]:
    """Creates an empty BaseMetabolicModel or ThermoModel shell based on JSON data."""
    from stoika.core.base_metabolic_model import BaseMetabolicModel
    from stoika.core.thermo_model import ThermoModel

    new_model_id = model_id_override or data.get("id", "json_imported_model")
    model_name = data.get("name", new_model_id)

    if _is_likely_thermo_model_data(data):
        logger.info(
            f"JSON data suggests a ThermoModel. Instantiating ThermoModel shell for '{new_model_id}'."
        )
        # Instantiate ThermoModel with its specific global defaults or from JSON if available later
        # The ThermoModel constructor will call BaseMetabolicModel constructor
        model_shell = ThermoModel(
            id_or_model=new_model_id,
            name=model_name,
            # Thermo-specific global parameters will be set by _populate_thermo_model_attributes
        )
    else:
        logger.info(
            f"JSON data suggests a BaseMetabolicModel. Instantiating BaseMetabolicModel shell for '{new_model_id}'."
        )
        model_shell = BaseMetabolicModel(id_or_model=new_model_id, name=model_name)

    compartments = data.get("compartments")
    if isinstance(compartments, dict):
        model_shell.compartments = compartments.copy()
        logger.info(
            "Imported %d compartments from JSON into model shell.",
            len(model_shell.compartments),
        )
    elif compartments is not None:
        logger.warning(
            "Compartments data in JSON is not a dictionary. Skipping compartments for model shell."
        )

    return model_shell


def _convert_metabolites_from_json(
    data: dict[str, Any],
    model: Union["BaseMetabolicModel", "ThermoModel"],  # Accepts either type
) -> dict[str, "StoikaMetabolite"]:
    from stoika.core.metabolite import StoikaMetabolite

    metabolite_map: dict[str, StoikaMetabolite] = {}
    metabolites_data = data.get("metabolites", [])
    if not isinstance(metabolites_data, list):
        logger.warning("Metabolites data in JSON is not a list. Skipping metabolites.")
        return metabolite_map

    for met_data in metabolites_data:
        if not isinstance(met_data, dict) or "id" not in met_data:
            logger.warning(f"Invalid metabolite data entry in JSON: {met_data}")
            continue

        # Pop known fields to pass the rest as kwargs
        known_met_fields = [
            "id",
            "name",
            "formula",
            "charge",
            "compartment",
            "annotation",
            "notes",
            "thermo",
        ]
        extra_met_kwargs = {
            k: v for k, v in met_data.items() if k not in known_met_fields
        }

        pytfa_met = StoikaMetabolite(
            id_=met_data["id"],
            name=met_data.get("name"),
            formula=met_data.get("formula"),
            charge=met_data.get("charge"),
            compartment=met_data.get("compartment"),
            annotation=met_data.get("annotation", {}).copy(),
            notes=met_data.get("notes", {}).copy(),
            **extra_met_kwargs,
        )
        # Populate .thermo if present in JSON for this metabolite
        if "thermo" in met_data and isinstance(met_data["thermo"], dict):
            pytfa_met.thermo = met_data["thermo"].copy()

        model.add_metabolites([pytfa_met])
        metabolite_map[pytfa_met.id] = pytfa_met
    logger.info("Imported %d metabolites from JSON.", len(model.metabolites))
    return metabolite_map


def _convert_genes_from_json(
    data: dict[str, Any],
    model: Union["BaseMetabolicModel", "ThermoModel"],
) -> dict[str, "StoikaGene"]:
    from stoika.core.gene import StoikaGene

    # ... (rest of gene conversion logic remains the same, using 'model' which is now Union type)
    gene_map: dict[str, StoikaGene] = {}
    genes_data = data.get("genes", [])
    if not isinstance(genes_data, list):
        logger.warning("Genes data in JSON is not a list. Skipping genes.")
        return gene_map

    for gene_data in genes_data:
        if not isinstance(gene_data, dict) or "id" not in gene_data:
            logger.warning(f"Invalid gene data entry in JSON: {gene_data}")
            continue

        known_gene_fields = ["id", "name", "annotation", "notes"]
        extra_gene_kwargs = {
            k: v for k, v in gene_data.items() if k not in known_gene_fields
        }

        pytfa_gene = StoikaGene(
            id_=gene_data["id"],
            name=gene_data.get("name"),
            annotation=gene_data.get("annotation", {}).copy(),
            notes=gene_data.get("notes", {}).copy(),
            **extra_gene_kwargs,
        )
        model.add_genes([pytfa_gene])
        gene_map[pytfa_gene.id] = pytfa_gene
    logger.info("Imported %d genes from JSON.", len(model.genes))
    return gene_map


def _convert_reactions_from_json(
    data: dict[str, Any],
    model: Union["BaseMetabolicModel", "ThermoModel"],
    metabolite_map: dict[str, "StoikaMetabolite"],
) -> None:
    from stoika.core.metabolite import (
        StoikaMetabolite,  # For type hint in stoichiometry_to_add
    )
    from stoika.core.reaction import StoikaReaction

    reactions_data = data.get("reactions", [])
    if not isinstance(reactions_data, list):
        logger.warning("Reactions data in JSON is not a list. Skipping reactions.")
        return

    for rxn_data in reactions_data:
        if not isinstance(rxn_data, dict) or "id" not in rxn_data:
            logger.warning(f"Invalid reaction data entry in JSON: {rxn_data}")
            continue

        known_rxn_fields = [
            "id",
            "name",
            "subsystem",
            "lower_bound",
            "upper_bound",
            "gene_reaction_rule",
            "annotation",
            "notes",
            "metabolites",
            "objective_coefficient",
            "thermo",  # Add thermo here
        ]
        extra_rxn_kwargs = {
            k: v for k, v in rxn_data.items() if k not in known_rxn_fields
        }

        pytfa_rxn = StoikaReaction(
            id_=rxn_data["id"],
            name=rxn_data.get("name"),
            subsystem=rxn_data.get("subsystem"),
            lower_bound=rxn_data.get("lower_bound", -1000.0),
            upper_bound=rxn_data.get("upper_bound", 1000.0),
            gene_reaction_rule=rxn_data.get("gene_reaction_rule"),
            annotation=rxn_data.get("annotation", {}).copy(),
            notes=rxn_data.get("notes", {}).copy(),
            **extra_rxn_kwargs,
        )

        # Populate .thermo if present in JSON for this reaction
        if "thermo" in rxn_data and isinstance(rxn_data["thermo"], dict):
            pytfa_rxn.thermo = rxn_data["thermo"].copy()

        stoichiometry_to_add: dict[StoikaMetabolite, float] = {}
        # ... (rest of stoichiometry parsing as before) ...
        rxn_metabolites_data = rxn_data.get("metabolites", {})
        if not isinstance(rxn_metabolites_data, dict):
            logger.warning(
                f"Metabolites for reaction '{pytfa_rxn.id}' in JSON is not a dict. Skipping stoich."
            )
        else:
            for met_id, coeff in rxn_metabolites_data.items():
                met_obj = metabolite_map.get(met_id)
                if met_obj is not None:
                    if isinstance(coeff, (int, float)):
                        stoichiometry_to_add[met_obj] = float(coeff)
                    else:
                        logger.warning(
                            f"Invalid coefficient for met '{met_id}' in rxn '{pytfa_rxn.id}'. Skipping."
                        )
                else:
                    logger.error(
                        f"Metabolite '{met_id}' from JSON rxn '{pytfa_rxn.id}' not in map. Stoich incomplete."
                    )
        if stoichiometry_to_add:
            pytfa_rxn.add_metabolites(stoichiometry_to_add)

        model.add_reactions([pytfa_rxn])

    logger.info(
        "Imported %d reactions from JSON and parsed GPRs.", len(model.reactions)
    )


def _parse_objective_from_json(
    data: dict[str, Any],
    model: Union["BaseMetabolicModel", "ThermoModel"],
) -> None:
    # This function should work fine as model.objective setter handles it.
    # ... (function content as before, using 'model') ...
    _parse_objective_terms(data, model)
    _parse_objective_direction(data, model)
    logger.info(
        "Objective set for new model from JSON: %s %s",
        model.objective_direction,
        model._objective_expression_terms,
    )


def _parse_objective_terms(
    data: dict[str, Any],
    model: Union["BaseMetabolicModel", "ThermoModel"],
) -> None:
    objective_terms_json = data.get("objective")
    parsed_objective_terms: dict[str, float] = {}

    if isinstance(objective_terms_json, dict) and objective_terms_json:
        parsed_objective_terms = _extract_objective_terms_from_dict(
            objective_terms_json, model, "top-level objective"
        )
    elif objective_terms_json is not None and not isinstance(
        objective_terms_json, dict
    ):
        logger.warning(
            "Top-level objective data in JSON is not a dictionary. Skipping."
        )

    if not parsed_objective_terms:
        logger.info(
            "No top-level objective, checking 'objective_coefficient' in reactions."
        )
        parsed_objective_terms = _extract_objective_terms_from_reactions(data, model)

    model.objective = parsed_objective_terms


def _extract_objective_terms_from_dict(
    objective_dict: dict[str, Any],
    model: Union["BaseMetabolicModel", "ThermoModel"],
    context: str,
) -> dict[str, float]:
    parsed_terms: dict[str, float] = {}
    for rxn_id, coeff in objective_dict.items():
        if rxn_id in model.reactions:  # reactions is ObjectList, direct check works
            if isinstance(coeff, (int, float)):
                parsed_terms[rxn_id] = float(coeff)
            else:
                logger.warning(
                    f"Invalid objective coeff for rxn '{rxn_id}' in {context}. Skipping."
                )
        else:
            logger.warning(
                f"Reaction '{rxn_id}' in {context} not found in model. Skipping."
            )
    return parsed_terms


def _extract_objective_terms_from_reactions(
    data: dict[str, Any],
    model: Union["BaseMetabolicModel", "ThermoModel"],
) -> dict[str, float]:
    parsed_terms: dict[str, float] = {}
    reactions_data = data.get("reactions", [])
    if not isinstance(reactions_data, list):
        return parsed_terms
    for rxn_data in reactions_data:
        if not isinstance(rxn_data, dict) or "id" not in rxn_data:
            continue
        rxn_id = rxn_data["id"]
        coeff = rxn_data.get("objective_coefficient")
        if coeff is None:
            continue
        if rxn_id in model.reactions:
            if isinstance(coeff, (int, float)):
                parsed_terms[rxn_id] = float(coeff)
            else:
                logger.warning(
                    f"Invalid objective_coefficient for rxn '{rxn_id}'. Skipping."
                )
        else:
            logger.warning(
                f"Reaction '{rxn_id}' with objective_coefficient not in model. Skipping."
            )
    return parsed_terms


def _parse_objective_direction(
    data: dict[str, Any],
    model: Union["BaseMetabolicModel", "ThermoModel"],
) -> None:
    objective_direction_json = data.get("objective_direction", "max")
    if isinstance(objective_direction_json, str):
        try:
            model.objective_direction = objective_direction_json
        except ValueError as e:
            logger.warning(
                f"Invalid objective_direction in JSON: {e}. Using default 'max'."
            )
    elif objective_direction_json is not None:
        logger.warning(
            "Objective direction in JSON is not a string. Using default 'max'."
        )


def load_model_from_json(
    filepath: str, model_id_override: str | None = None
) -> Union["BaseMetabolicModel", "ThermoModel"]:  # Return type updated
    """
    Loads a model from a JSON file and converts it to a stoika.BaseMetabolicModel
    or stoika.ThermoModel, depending on the JSON content.
    """
    from stoika.core.thermo_model import ThermoModel  # For isinstance check

    logger.info("Loading JSON model from: %s", filepath)
    try:
        with open(filepath, encoding="utf-8") as f:
            data = json.load(f)
    except FileNotFoundError as e:
        logger.exception("JSON file '%s' not found.", filepath)
        raise ModelError(
            f"Could not load JSON model: File not found at {filepath}"
        ) from e
    except json.JSONDecodeError as e:
        logger.exception("Failed to decode JSON from file '%s'.", filepath)
        raise ModelError(f"Invalid JSON format in {filepath}: {e}") from e
    except Exception as e:
        logger.exception(
            "An unexpected error occurred while reading JSON file '%s'.", filepath
        )
        raise ModelError(f"Could not load JSON model from {filepath}: {e}") from e

    if not isinstance(data, dict):
        raise ModelError("Root of JSON model file must be a dictionary.")

    # Create the appropriate model shell (BaseMetabolicModel or ThermoModel)
    new_model = _create_model_shell_from_json(data, model_id_override)

    # Populate common attributes
    metabolite_map = _convert_metabolites_from_json(data, new_model)
    _convert_genes_from_json(data, new_model)
    _convert_reactions_from_json(data, new_model, metabolite_map)
    _parse_objective_from_json(data, new_model)

    model_notes = data.get("notes")
    if isinstance(model_notes, dict):
        new_model.notes = model_notes.copy()
    model_annotation = data.get("annotation")
    if isinstance(model_annotation, dict):
        new_model.annotation = model_annotation.copy()

    # If it's a ThermoModel, populate its specific attributes
    if isinstance(new_model, ThermoModel):
        _populate_thermo_model_attributes(new_model, data)

    # Restore Custom Optimization Constraints
    if "_extra_optim_constraints" in data:
        # We assign it directly. Python allows adding attributes dynamically.
        new_model._extra_optim_constraints = data["_extra_optim_constraints"]

        count = (
            len(new_model._extra_optim_constraints)
            if isinstance(new_model._extra_optim_constraints, list)
            else "unknown"
        )
        logger.info(f"Restored {count} entries for '_extra_optim_constraints'.")

    # Restore Custom Optimization Variables (catabolite-repression binaries)
    if "_extra_optim_variables" in data:
        new_model._extra_optim_variables = data["_extra_optim_variables"]
        count = (
            len(new_model._extra_optim_variables)
            if isinstance(new_model._extra_optim_variables, list)
            else "unknown"
        )
        logger.info(f"Restored {count} entries for '_extra_optim_variables'.")

    new_model._solver_problem_dirty = True
    logger.info(
        "Successfully converted JSON data to %s '%s'.",
        type(new_model).__name__,
        new_model.id,
    )
    return new_model
