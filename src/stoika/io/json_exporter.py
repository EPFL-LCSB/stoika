# src/stoika/io/json_exporter.py
"""
Exporter functions to save stoika models to JSON files.
"""

import json
import logging
from pathlib import Path
from typing import TYPE_CHECKING, Any, Union

# Import the numpy type converter from the CLI module or define it locally
# For simplicity and to keep IO independent of CLI, let's define a similar helper here
import numpy as np

if TYPE_CHECKING:
    from stoika.core.base_metabolic_model import BaseMetabolicModel
    from stoika.core.thermo_model import ThermoModel

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


#: Top-level model-JSON key holding the correlated ΔG′° uncertainty state.
#: Its contents are versioned by ``thermo.cc_basis.CC_STATE_SCHEMA_VERSION``;
#: the key itself lives here so ``json_importer`` can look for it without
#: importing ``stoika.thermo`` (whose package __init__ pulls eQuilibrator).
CC_STATE_KEY = "cc_state"


def _convert_numpy_types_for_json(data: Any) -> Any:
    """
    Recursively converts NumPy types in a data structure to native Python types
    to make it JSON serializable.
    """
    if isinstance(data, np.integer):
        return int(data)
    if isinstance(data, np.floating):
        return float(data)
    if isinstance(data, np.ndarray):
        return [_convert_numpy_types_for_json(item) for item in data.tolist()]
    if isinstance(data, np.bool_):
        return bool(data)
    if isinstance(data, np.str_):
        return str(data)
    if isinstance(data, dict):
        return {
            key: _convert_numpy_types_for_json(value) for key, value in data.items()
        }
    if isinstance(data, (list, tuple)):
        return [_convert_numpy_types_for_json(item) for item in data]
    return data


def save_json_model(
    model: Union["BaseMetabolicModel", "ThermoModel"],
    filepath: str | Path,
    convert_numpy: bool = True,
    **json_dump_kwargs: Any,
) -> None:
    """
    Saves a stoika model (BaseMetabolicModel or ThermoModel) to a JSON file.

    Args:
        model: The stoika model instance to save.
        filepath: The path to the output JSON file.
        convert_numpy: If True, attempts to convert NumPy types to native Python
                       types for JSON compatibility.
        **json_dump_kwargs: Additional keyword arguments to pass to `json.dump()`,
                            e.g., `indent=2`.

    Size note. A ``ThermoModel`` that carries a correlated ΔG′° basis writes it
    under ``cc_state``; it is the only part of the file whose size scales with
    the *rank* of the shared block rather than with the model. Measured on
    ``iML1515`` (1735 constrained reactions, 370 coordinates, k = 2379):

    ===============  ==============  ==============
    ``indent``       without block   with block
    ===============  ==============  ==============
    ``2`` (default)  7.550 MB        12.994 MB
    ``None``         4.396 MB        6.600 MB
    ===============  ==============  ==============

    So the block itself is 2.20 MB of data and up to 2.83 MB of indentation:
    almost all of it is the ~68 000 nonzeros of ``coord_sqrt``, one per line at
    ``indent=2``. Pass ``indent=None`` for a caller that writes many
    checkpoints. Save cost is +0.17 s, load +0.11 s.
    """
    from stoika.core.base_metabolic_model import BaseMetabolicModel
    from stoika.core.thermo_model import ThermoModel  # For isinstance check

    if not isinstance(model, BaseMetabolicModel):
        raise TypeError(
            "Model must be an instance of BaseMetabolicModel or ThermoModel."
        )

    data_to_save: dict[str, Any] = {}

    # 1. Top-level model attributes
    data_to_save["id"] = model.id
    data_to_save["name"] = model.name
    data_to_save["compartments"] = (
        model.compartments.copy() if model.compartments else {}
    )
    data_to_save["notes"] = model.notes.copy() if model.notes else {}
    data_to_save["annotation"] = model.annotation.copy() if model.annotation else {}

    # Save objective directly from model's internal representation
    data_to_save["objective"] = (
        model._objective_expression_terms.copy()
    )  # Dict[str_rxn_id, float]
    data_to_save["objective_direction"] = model.objective_direction

    # ThermoModel specific global attributes
    if isinstance(model, ThermoModel):
        data_to_save["temperature_k"] = model.temperature_k
        data_to_save["min_log_concentration"] = model.min_log_concentration
        data_to_save["max_log_concentration"] = model.max_log_concentration
        data_to_save["compartment_ph"] = model.compartment_ph.copy()
        data_to_save["compartment_ionic_strength"] = (
            model.compartment_ionic_strength.copy()
        )
        data_to_save["compartment_potential_mv"] = model.compartment_potential_mv.copy()

        # ⭐ CRITICAL FIX: Save compartment_log_concentration_bounds
        # This is essential for TFBA problem reconstruction after model loading
        data_to_save["compartment_log_concentration_bounds"] = {
            comp: list(bounds)  # Convert tuple to list for JSON serialization
            for comp, bounds in model.compartment_log_concentration_bounds.items()
        }

        if hasattr(model, "thermo_db_units"):
            data_to_save["thermo_db_units"] = model.thermo_db_units
        # _metabolite_thermo and _reaction_thermo are not directly saved;
        # relevant info is on individual metabolites/reactions' .thermo dict.

        # The correlated ΔG′° uncertainty block. Until 2026-08-11 this file
        # wrote exactly one model-level thermo key (``thermo_db_units``), so a
        # saved-and-reloaded model came back with no shared basis and no
        # ``cc_basis`` provenance -- and, because the importer marks a loaded
        # model clean, nothing downstream ever re-derived either. The rebuilt
        # MILP silently lost 2749 columns and 2105 rows. Always written, even
        # when there is no basis: a reader has to be able to tell "this model
        # had none" from "this file lost it".
        if hasattr(model, "cc_state_to_dict"):
            data_to_save[CC_STATE_KEY] = model.cc_state_to_dict()

    # 2. Metabolites
    metabolites_list: list[dict[str, Any]] = []
    for met in model.metabolites:
        met_dict: dict[str, Any] = {
            "id": met.id,
            "name": met.name,
            "formula": met.formula,
            "charge": met.charge,
            "compartment": met.compartment,
            "annotation": met.annotation.copy() if met.annotation else {},
            "notes": met.notes.copy() if met.notes else {},
        }
        if met.thermo:  # Save if not empty
            met_dict["thermo"] = met.thermo.copy()
        if hasattr(met, "_unprocessed_attributes") and met._unprocessed_attributes:
            met_dict.update(met._unprocessed_attributes.copy())  # Add other attributes
        metabolites_list.append(met_dict)
    data_to_save["metabolites"] = metabolites_list

    # 3. Genes
    genes_list: list[dict[str, Any]] = []
    for gene in model.genes:
        gene_dict: dict[str, Any] = {
            "id": gene.id,
            "name": gene.name,
            "annotation": gene.annotation.copy() if gene.annotation else {},
            "notes": gene.notes.copy() if gene.notes else {},
        }
        if hasattr(gene, "_unprocessed_attributes") and gene._unprocessed_attributes:
            gene_dict.update(gene._unprocessed_attributes.copy())
        genes_list.append(gene_dict)
    data_to_save["genes"] = genes_list

    # 4. Reactions
    reactions_list: list[dict[str, Any]] = []
    for rxn in model.reactions:
        rxn_dict: dict[str, Any] = {
            "id": rxn.id,
            "name": rxn.name,
            "subsystem": rxn.subsystem,
            "lower_bound": rxn.lower_bound,
            "upper_bound": rxn.upper_bound,
            "gene_reaction_rule": rxn.gene_reaction_rule,
            "metabolites": {
                met_obj.id: coeff for met_obj, coeff in rxn.metabolites.items()
            },
            "annotation": rxn.annotation.copy() if rxn.annotation else {},
            "notes": rxn.notes.copy() if rxn.notes else {},
        }
        # No need to save objective_coefficient per reaction if top-level objective is saved.
        # The importer will prioritize top-level objective.

        if rxn.thermo:  # Save if not empty
            rxn_dict["thermo"] = rxn.thermo.copy()
        if hasattr(rxn, "_unprocessed_attributes") and rxn._unprocessed_attributes:
            rxn_dict.update(rxn._unprocessed_attributes.copy())
        reactions_list.append(rxn_dict)
    data_to_save["reactions"] = reactions_list

    # 5.0 Save Custom Optimization Constraints
    # We check for the specific private attribute used in the POPU workflow
    if hasattr(model, "_extra_optim_constraints"):
        # We assume the content of this list is serializable (dicts, lists, floats, strings)
        # The _convert_numpy_types_for_json helper will handle numpy types inside it.
        data_to_save["_extra_optim_constraints"] = model._extra_optim_constraints

    # 5.1 Save Custom Optimization Variables (e.g. catabolite-repression
    # binary indicators). Same serialization assumptions as the constraints.
    if hasattr(model, "_extra_optim_variables"):
        data_to_save["_extra_optim_variables"] = model._extra_optim_variables

    # 5. Convert NumPy types if requested
    final_data_to_save = (
        _convert_numpy_types_for_json(data_to_save) if convert_numpy else data_to_save
    )

    # 6. Write to file
    path_obj = Path(filepath)
    path_obj.parent.mkdir(parents=True, exist_ok=True)  # Ensure directory exists

    # Default json.dump kwargs
    dump_options = {"indent": 2, "ensure_ascii": False}
    dump_options.update(json_dump_kwargs)  # Allow user to override

    try:
        with open(path_obj, "w", encoding="utf-8") as f:
            json.dump(final_data_to_save, f, **dump_options)
        logger.info(f"Model '{model.id}' successfully saved to JSON: {path_obj}")
    except TypeError as e:
        logger.error(
            f"TypeError during JSON serialization for model '{model.id}': {e}. "
            "Consider enabling `convert_numpy=True` or checking for non-serializable types."
        )
        raise
    except Exception as e:
        logger.error(
            f"Error saving model '{model.id}' to JSON file '{path_obj}': {e}",
            exc_info=True,
        )
        raise
