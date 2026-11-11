# src/stoika/utils/model_utils.py
import logging
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from stoika.core.base_metabolic_model import BaseMetabolicModel
    from stoika.core.reaction import StoikaReaction

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


def get_exchange_reactions(model: "BaseMetabolicModel") -> list["StoikaReaction"]:
    """Returns a list of exchange reactions in the model."""
    return [rxn for rxn in model.reactions if rxn.is_exchange]


def map_compounds_to_exchange_ids(
    model: "BaseMetabolicModel",
    compound_ids_from_medium_db: set[str],
    external_compartment_model_ids: (
        list[str] | None
    ) = None,  # Common model compartment IDs for external
    reaction_prefix: str = "EX_",
) -> dict[str, str]:
    """
    Maps a set of compound IDs (typically from a media database, without model compartment suffix)
    to their most likely exchange reaction IDs in the model.

    Args:
        model: The metabolic model instance.
        compound_ids_from_medium_db: A set of compound IDs (e.g., "glc__D", "o2", "ala__L").
                                     These are expected to be base IDs, possibly with BiGG-like internal
                                     compartment hints (like __D) but NOT the model's external compartment suffix.
        external_compartment_model_ids: A list of common compartment IDs used in models
                                        to denote the external environment. Case-sensitive as per model.
        reaction_prefix: The typical prefix for exchange reactions (e.g., "EX_").

    Returns:
        A dictionary mapping input compound_id (from media_db) to found exchange_reaction_id in the model.

    """
    if external_compartment_model_ids is None:
        external_compartment_model_ids = [
            "e",
            "ext",
            "EX",
            "s",
            "extracellular",
            "Extra organismo",
        ]
    mapping: dict[str, str] = {}
    model_exchange_reactions = get_exchange_reactions(model)
    model_exchange_ids_set = {rxn.id for rxn in model_exchange_reactions}

    for comp_id_base_media_db in compound_ids_from_medium_db:
        found_match = False
        # Strategy 1: Construct potential exchange IDs and check for exact match
        # e.g., media_db "glc__D", external_compartment "e" -> "EX_glc__D_e"
        for ext_comp_model_id in external_compartment_model_ids:
            potential_rxn_id = (
                f"{reaction_prefix}{comp_id_base_media_db}_{ext_comp_model_id}"
            )
            if potential_rxn_id in model_exchange_ids_set:
                if (
                    comp_id_base_media_db in mapping
                    and mapping[comp_id_base_media_db] != potential_rxn_id
                ):
                    logger.warning(
                        f"Compound '{comp_id_base_media_db}' already mapped to '{mapping[comp_id_base_media_db]}'. "
                        f"Found another potential match '{potential_rxn_id}'. Keeping first match."
                    )
                elif comp_id_base_media_db not in mapping:
                    mapping[comp_id_base_media_db] = potential_rxn_id
                    logger.debug(
                        f"Mapped media compound '{comp_id_base_media_db}' to exchange '{potential_rxn_id}' by convention."
                    )
                    found_match = True
                    break  # Found a match for this compound_id using this strategy
        if found_match:
            continue

        # Strategy 2: If exchange reactions are named differently (e.g., just "glc__D_e_exchange" or "DM_glc__D_e")
        # Iterate through actual exchange reactions and check their single metabolite.
        for rxn in model_exchange_reactions:
            if len(rxn.metabolites) == 1:
                met = next(iter(rxn.metabolites.keys()))
                # Try to match media_db compound ID with the metabolite ID (stripping compartment)
                # Example: met.id = "glc__D_c" or "glc__D_e". We want to match "glc__D".
                # This requires careful parsing of met.id to get its base.

                # Simple approach: if media_db compound id is a substring of the metabolite ID
                # This is a bit loose but can catch cases.
                # A more robust way would be to strip known compartment suffixes from met.id
                # For example, if met.id is "glc__D_e", strip "_e" to get "glc__D"

                met_id_parts = met.id.split("_")
                met_base_id_candidate = met.id  # Default to full ID
                if (
                    len(met_id_parts) > 1
                    and met_id_parts[-1] in external_compartment_model_ids
                ):
                    met_base_id_candidate = "_".join(met_id_parts[:-1])
                elif (
                    len(met_id_parts) > 1
                    and met_id_parts[-1] not in external_compartment_model_ids
                    and len(met_id_parts[-1]) == 1
                ):  # common for internal e.g. _c, _m
                    met_base_id_candidate = "_".join(met_id_parts[:-1])

                if comp_id_base_media_db == met_base_id_candidate:
                    if (
                        comp_id_base_media_db in mapping
                        and mapping[comp_id_base_media_db] != rxn.id
                    ):
                        logger.warning(
                            f"Compound '{comp_id_base_media_db}' already mapped to '{mapping[comp_id_base_media_db]}'. "
                            f"Found another potential match '{rxn.id}' via metabolite '{met.id}'. Keeping first match."
                        )
                    elif comp_id_base_media_db not in mapping:
                        mapping[comp_id_base_media_db] = rxn.id
                        logger.debug(
                            f"Mapped media compound '{comp_id_base_media_db}' to exchange '{rxn.id}' by single metabolite '{met.id}'."
                        )
                        found_match = True
                        break  # Found a match for this compound_id

        if not found_match:
            logger.warning(
                f"Could not map media compound '{comp_id_base_media_db}' to any exchange reaction in the model."
            )

    return mapping
