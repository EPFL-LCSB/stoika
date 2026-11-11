"""Reaction-bound utilities shared by several workflows.

This module hosts model-mutation helpers that operate at the bounds layer
(constraint-matrix coefficient scale), kept separate from the workflow-
specific orchestration code so multiple workflows can share them without
circular-import hassles.

See ``src/stoika/utils/numerics.py`` for the BIGM = 100 lab convention
that ``clamp_loaded_bounds`` enforces by default.
"""

from __future__ import annotations

import logging
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from stoika.core import BaseMetabolicModel

logger = logging.getLogger(__name__)


def clamp_loaded_bounds(
    model: "BaseMetabolicModel",
    *,
    lower_clamp: float = -100.0,
    upper_clamp: float = 100.0,
) -> dict[str, Any]:
    """Clamp every reaction's declared bounds to ``[lower_clamp, upper_clamp]``.

    Operates in place on ``model``. Bounds that are already inside the
    window are left untouched, so reactions naturally constrained to a
    narrower physiological range (e.g. an irreversible step with
    ``lb = 0, ub = 5``) are not widened. ``-inf`` / ``+inf`` declared
    bounds become ``lower_clamp`` / ``upper_clamp`` respectively.

    Why this is needed
    ------------------
    GEM files commonly declare ±1000 (or ±inf) for internal reactions
    inherited from convention rather than physiology. Those wide bounds
    propagate into the LP/MILP as the variable's UB, which becomes the
    *effective* M for native indicator constraints during the solver's
    root-node Big-M reformulation. Clamping at load time keeps the
    effective M honest from the start.

    Promoted from a separate workflow
    on 2026-05-18 (Worker 17) so the MOSAIC workflow can reuse the same
    primitive without crossing workflow boundaries.

    Parameters
    ----------
    model : BaseMetabolicModel
        Model whose reaction bounds will be clamped in place.
    lower_clamp : float
        Floor for reaction lower bounds. ``rxn.lower_bound = max(rxn.lower_bound, lower_clamp)``.
    upper_clamp : float
        Ceiling for reaction upper bounds. ``rxn.upper_bound = min(rxn.upper_bound, upper_clamp)``.

    Returns
    -------
    dict
        Counts and the clamps used:
        ``{reactions_processed, lower_bounds_clamped, upper_bounds_clamped,
        lower_clamp, upper_clamp}``.
    """
    n_lb = 0
    n_ub = 0
    n_total = 0
    for rxn in model.reactions:
        n_total += 1
        if rxn.lower_bound < lower_clamp:
            rxn.lower_bound = lower_clamp
            n_lb += 1
        if rxn.upper_bound > upper_clamp:
            rxn.upper_bound = upper_clamp
            n_ub += 1
    return {
        "reactions_processed": n_total,
        "lower_bounds_clamped": n_lb,
        "upper_bounds_clamped": n_ub,
        "lower_clamp": lower_clamp,
        "upper_clamp": upper_clamp,
    }


__all__ = ["clamp_loaded_bounds"]
