# src/stoika/preprocessing/bound_tightening.py
"""
Functions for adjusting/tightening reaction bounds in a metabolic model.
"""

import logging
from typing import TYPE_CHECKING  # For TYPE_CHECKING

# stoika imports
from stoika.utils.numerics import EPSILON

if TYPE_CHECKING:
    # For static type analysis only
    from stoika.core.base_metabolic_model import BaseMetabolicModel

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


def adjust_reaction_bounds(
    model: "BaseMetabolicModel",  # Use string literal for type hint
    default_magnitude: float,
    standard_bigm_value: float = 1000.0,
) -> None:
    """
    Adjusts reaction bounds in the model.
    ... (rest of docstring)
    """
    # Import BaseMetabolicModel locally if needed for isinstance checks (not needed here)
    # from stoika.core.base_metabolic_model import BaseMetabolicModel

    # The 'model' argument is already an instance, so we operate on its attributes.
    # No new BaseMetabolicModel is instantiated within this function.

    logger.info(
        f"Adjusting reaction bounds for model '{model.id}'. Capping wide bounds to [{-default_magnitude}, {default_magnitude}]."
    )
    changed_count = 0
    for (
        rxn
    ) in model.reactions:  # model.reactions iterates over StoikaReaction objects
        original_lb, original_ub = rxn.lower_bound, rxn.upper_bound
        new_lb, new_ub = original_lb, original_ub

        if original_lb <= -standard_bigm_value + EPSILON or (
            original_lb < -default_magnitude
            and abs(original_lb) > default_magnitude + EPSILON
        ):
            new_lb = -default_magnitude

        if original_ub >= standard_bigm_value - EPSILON or (
            original_ub > default_magnitude
            and abs(original_ub) > default_magnitude + EPSILON
        ):
            new_ub = default_magnitude

        if new_lb > new_ub + EPSILON:
            logger.warning(
                f"For reaction {rxn.id}, after initial adjustment new_lb ({new_lb:.4f}) > new_ub ({new_ub:.4f})."
                f" Original: [{original_lb:.4f}, {original_ub:.4f}]."
                f" Clamping to make lb <= ub."
            )
            if new_lb > 0 and new_ub < new_lb:
                new_ub = new_lb
            elif new_ub < 0 and new_lb > new_ub:
                new_lb = new_ub
            elif new_lb > new_ub:
                logger.warning(
                    f"  Reaction {rxn.id} bounds conflict after adjustment: lb={new_lb:.4f}, ub={new_ub:.4f}. Setting to [0,0]."
                )
                new_lb, new_ub = 0.0, 0.0

        if abs(new_lb - original_lb) > EPSILON or abs(new_ub - original_ub) > EPSILON:
            rxn.lower_bound = new_lb
            rxn.upper_bound = new_ub
            changed_count += 1
            logger.debug(
                f"  Reaction {rxn.id}: bounds changed from [{original_lb:.4f}, {original_ub:.4f}] to [{rxn.lower_bound:.4f}, {rxn.upper_bound:.4f}]"
            )

    if changed_count > 0:
        logger.info(
            f"Adjusted bounds for {changed_count} reactions in model '{model.id}'."
        )
        model._solver_problem_dirty = True
    else:
        logger.info(
            f"No reaction bounds needed adjustment in model '{model.id}' according to the specified criteria."
        )
