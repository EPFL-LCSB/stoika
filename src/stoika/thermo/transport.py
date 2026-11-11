"""
Transported-metabolite detection for `stoika` reaction Δ_r G'° corrections.

Ports the legacy ``pytfa.thermo.utils.find_transported_mets`` semantics
(see ``to_compare/pytfa/pytfa/thermo/utils.py``) into the stoika API
surface, with a layered identity fallback so the routine works on BiGG /
.mat-imported models whose metabolites do not carry a SEED ``seed_id``
annotation.

Identity matching is three-tiered:

  1. ``met.annotation["seed_id"]`` — matches legacy exactly, when present.
  2. BiGG-style ID-suffix strip: ``"glc__D_c" → "glc__D"``.
  3. ``formula + charge`` — last-resort chemical signature.

A metabolite identity is considered "transported" when it appears with
non-zero stoichiometry on both sides of the reaction across *distinct*
compartments. The transported coefficient is ``max(|reactant_stoich|,
|product_stoich|)``, mirroring legacy behaviour for asymmetric stoichs
like ``2 GLC_p ⇌ 1 GLC_c``.
"""
from __future__ import annotations

import logging
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from stoika.core.metabolite import StoikaMetabolite
    from stoika.core.reaction import StoikaReaction

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())

# Seed identifiers carried over from the original pyTFA conventions.
CPD_PROTON_SEED_ID = "cpd00067"
CPD_WATER_SEED_ID = "cpd00001"


def identity_key(met: "StoikaMetabolite") -> tuple[str, str]:
    """
    Return a ``(source, key)`` tuple identifying the chemical species of ``met``.

    The ``source`` field is one of ``"seed_id"``, ``"id_strip"``, or
    ``"formula_charge"`` and exists mainly for traceability in logs.

    The fallback chain is documented in the module docstring.
    """
    annotation = getattr(met, "annotation", None)
    if isinstance(annotation, dict):
        sid = annotation.get("seed_id")
        if not sid:
            # Some loaders use the COBRA ``seed.compound`` annotation key.
            sid = annotation.get("seed.compound")
        if isinstance(sid, str) and sid:
            return ("seed_id", sid)
        if isinstance(sid, (list, tuple)) and sid:
            return ("seed_id", str(sid[0]))
    met_id = getattr(met, "id", None) or ""
    if "_" in met_id:
        base = met_id.rsplit("_", 1)[0]
        if base:
            return ("id_strip", base)
    formula = getattr(met, "formula", None) or ""
    charge = getattr(met, "charge", None)
    if charge is None:
        charge = 0
    return ("formula_charge", f"{formula}|{charge}")


def find_transported_mets(reaction: "StoikaReaction") -> dict[str, dict[str, Any]]:
    """
    Identify metabolites transported across compartments by ``reaction``.

    Returns a dict keyed by the identity-string (e.g. ``"cpd00067"`` or
    ``"glc__D"`` depending on which fallback fired), with each value a dict:

    .. code-block:: python

        {
            "coeff": float,          # max(|reactant_stoich|, |product_stoich|)
            "reactant": metabolite,  # the reactant-side instance
            "product":  metabolite,  # the product-side instance
            "source":   str,         # identity-key source (for debugging)
            "charge":   float | None # charge of the transported species
        }

    Notes
    -----
    * Metabolites appearing only on one side, or in the same compartment on
      both sides, are NOT considered transported.
    * Water (SEED ``cpd00001``) is included if it crosses compartments —
      callers decide how to treat it (the canonical reaction-Δ_r G'°
      function excludes water from the ``z·F·Δψ`` membrane-potential term
      because it is uncharged).
    """
    # Bin metabolites by signed stoichiometry, then by identity.
    reactants: dict[str, dict[str, Any]] = {}
    products: dict[str, dict[str, Any]] = {}
    for met, stoich in reaction.metabolites.items():
        if stoich == 0:
            continue
        source, key = identity_key(met)
        bucket = reactants if stoich < 0 else products
        # If the same identity appears multiple times on the same side (rare),
        # accumulate stoichiometry magnitudes.
        if key in bucket:
            bucket[key]["coeff"] = max(bucket[key]["coeff"], abs(stoich))
        else:
            bucket[key] = {"met": met, "coeff": abs(stoich), "source": source}

    transported: dict[str, dict[str, Any]] = {}
    for key, r_info in reactants.items():
        if key not in products:
            continue
        r_met = r_info["met"]
        p_met = products[key]["met"]
        if r_met.compartment == p_met.compartment:
            # Same compartment on both sides → not transport, just internal balancing.
            continue
        coeff = max(r_info["coeff"], products[key]["coeff"])
        # The metabolite's own curated charge, which is what matTFA's
        # ``calcDGtpt_RHS.m`` and pyTFA both put in ``z·F·Δψ``.
        #
        # This used to prefer ``thermo["charge_transformed"]`` "if curation has
        # been run". That field is not a physical charge: on the pKa-ladder
        # path it is ``charge_A``, the charge of a *reference* species chosen
        # by counting pKa values below pH 9, and on the microspecies path it is
        # the major species' charge — both bookkeeping indices for the
        # formation-energy transform, neither the charge of the ensemble that
        # actually crosses the membrane.
        #
        # Measured on iML1515: under the ladder the two disagree on 757 of
        # 1390 metabolites with 57 outright sign flips, changing z·F·Δψ on 162
        # transport reactions by up to 115.8 kJ/mol (``FEOXAMabcpp``).
        # ``NH4tpp`` was given +14.47 kJ/mol where the physics gives −14.47 (a
        # cation entering the 150 mV-negative cytosol is favourable), because
        # ammonium is ~95 % NH4⁺ at pH 7.6 but ``charge_A`` indexes the neutral
        # NH3 step of the ladder (its only pKa, 8.86, is inside the < 9 window).
        # Under the microspecies path the same disagreement is smaller but not
        # gone — 124 metabolites, 5 sign flips, 15 reactions, max 43.4 kJ/mol —
        # because the major species usually but not always carries the curated
        # charge. Neither path may source the membrane term from that field.
        #
        # ``thermo["charge_ensemble_mean"]`` does hold the Boltzmann-weighted
        # physical charge where a microspecies table exists. It is deliberately
        # not used here: it would make the membrane term depend on data that
        # only one of the two thermodynamic sources provides, so the same model
        # would get different transport energetics from SEED and from
        # eQuilibrator inputs. It is reported for diagnosis instead.
        charge = getattr(r_met, "charge", None)
        transported[key] = {
            "coeff": coeff,
            "reactant": r_met,
            "product": p_met,
            "source": r_info["source"],
            "charge": charge,
        }

    return transported
