# src/stoika/io/sbml_importer.py
"""
Importer functions to create stoika models, typically from cobra.Model objects
which might have been loaded from SBML or other sources.
"""

from __future__ import annotations

import logging
from typing import TYPE_CHECKING  # Added Any

# `import cobra` is deliberately NOT at module level. Importing cobra pulls in
# optlang and sympy and costs ~1.0 s, against ~0.02 s for gurobipy alone, and
# `stoika.io.__init__` imports this module eagerly. Every stoika
# process therefore paid a second of import time for a dependency the JSON and
# MAT paths never touch -- measured as the whole of this package's 0.33 s
# startup deficit against COBRApy. Only two functions here need cobra at
# runtime and they import it themselves; the rest is annotations, which
# `from __future__ import annotations` leaves unevaluated.

# Remove top-level imports of core model classes
# from stoika.core.base_metabolic_model import BaseMetabolicModel
# from stoika.core.gene import StoikaGene
# from stoika.core.metabolite import StoikaMetabolite
# from stoika.core.reaction import StoikaReaction
from stoika.utils.exceptions import ModelError

if TYPE_CHECKING:  # For static analysis only
    import cobra

    from stoika.core.base_metabolic_model import BaseMetabolicModel
    from stoika.core.gene import StoikaGene
    from stoika.core.metabolite import StoikaMetabolite


logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


# --------------------------------------------------------------------------- #
# Internal helper functions to keep `from_cobra_model` small and maintainable #
# --------------------------------------------------------------------------- #
def _create_base_model(
    cobra_model: cobra.Model, model_id: str | None
) -> "BaseMetabolicModel":  # Use string literal for forward reference
    """Create an empty BaseMetabolicModel and copy compartments."""
    from stoika.core.base_metabolic_model import BaseMetabolicModel  # Import here

    import cobra  # local: see the note on the module-level import above

    if not isinstance(cobra_model, cobra.Model):
        message = "Input must be a cobra.Model object."
        raise TypeError(message)
    new_model_id = (
        model_id if model_id is not None else cobra_model.id or "imported_model"
    )
    if not cobra_model.id:
        logger.warning(
            "Cobra model has no ID, using '%s' as ID for BaseMetabolicModel.",
            new_model_id,
        )
    base_model = BaseMetabolicModel(id_or_model=new_model_id, name=cobra_model.name)
    if cobra_model.compartments:
        base_model.compartments = cobra_model.compartments.copy()
    logger.info("Imported %d compartments.", len(base_model.compartments))
    return base_model


def _convert_metabolites(
    cobra_model: cobra.Model,
    base_model: "BaseMetabolicModel",  # Use string literal
) -> dict[str, "StoikaMetabolite"]:  # Use string literal
    """Convert cobrapy metabolites and add them to *base_model*."""
    from stoika.core.metabolite import StoikaMetabolite  # Import here

    metabolite_map: dict[str, StoikaMetabolite] = {}
    for cobra_met in cobra_model.metabolites:
        pytfa_met = StoikaMetabolite(
            id_=cobra_met.id,
            name=cobra_met.name,
            formula=cobra_met.formula,
            charge=cobra_met.charge,
            compartment=cobra_met.compartment,
            annotation=cobra_met.annotation.copy() if cobra_met.annotation else {},
            notes=cobra_met.notes.copy() if cobra_met.notes else {},
        )
        base_model.add_metabolites([pytfa_met])
        metabolite_map[cobra_met.id] = pytfa_met
    logger.info("Imported %d metabolites.", len(base_model.metabolites))
    return metabolite_map


def _convert_genes(
    cobra_model: cobra.Model,
    base_model: "BaseMetabolicModel",  # Use string literal
) -> dict[str, "StoikaGene"]:  # Use string literal
    """Convert cobrapy genes and add them to *base_model*."""
    from stoika.core.gene import StoikaGene  # Import here

    gene_map: dict[str, StoikaGene] = {}
    for cobra_gene in cobra_model.genes:
        pytfa_gene = StoikaGene(
            id_=cobra_gene.id,
            name=cobra_gene.name,
            annotation=cobra_gene.annotation.copy() if cobra_gene.annotation else {},
            notes=cobra_gene.notes.copy() if cobra_gene.notes else {},
        )
        base_model.add_genes([pytfa_gene])
        gene_map[cobra_gene.id] = pytfa_gene
    logger.info("Imported %d genes.", len(base_model.genes))
    return gene_map


def _convert_reactions(
    cobra_model: cobra.Model,
    base_model: "BaseMetabolicModel",  # Use string literal
    metabolite_map: dict[str, "StoikaMetabolite"],  # Use string literal
) -> None:
    """Convert cobrapy reactions (with stoichiometry) and add them to *base_model*."""
    from stoika.core.reaction import StoikaReaction  # Import here

    for cobra_rxn in cobra_model.reactions:
        pytfa_rxn = StoikaReaction(
            id_=cobra_rxn.id,
            name=cobra_rxn.name,
            subsystem=cobra_rxn.subsystem,
            lower_bound=cobra_rxn.lower_bound,
            upper_bound=cobra_rxn.upper_bound,
            gene_reaction_rule=cobra_rxn.gene_reaction_rule,
            annotation=cobra_rxn.annotation.copy() if cobra_rxn.annotation else {},
            notes=cobra_rxn.notes.copy() if cobra_rxn.notes else {},
        )

        stoichiometry_to_add: dict[StoikaMetabolite, float] = (
            {}
        )  # Use string literal
        for cobra_met, coeff in cobra_rxn.metabolites.items():
            # metabolite_map contains actual StoikaMetabolite instances
            met_copy = metabolite_map.get(cobra_met.id)
            if met_copy is not None:
                stoichiometry_to_add[met_copy] = coeff
            else:
                logger.error(
                    "Metabolite '%s' from cobra reaction '%s' not found in "
                    "metabolite_map. Stoichiometry may be incomplete.",
                    cobra_met.id,
                    cobra_rxn.id,
                )
        pytfa_rxn.add_metabolites(stoichiometry_to_add)
        base_model.add_reactions([pytfa_rxn])

    logger.info("Imported %d reactions and parsed GPRs.", len(base_model.reactions))


def _parse_objective(
    cobra_model: cobra.Model,
    base_model: "BaseMetabolicModel",  # Use string literal
) -> dict[str, float]:
    """Translate cobrapy objective to stoika objective dict."""
    objective_terms: dict[str, float] = {}
    if not cobra_model.objective:
        return objective_terms

    import cobra  # local: see the note on the module-level import above

    if isinstance(cobra_model.objective, cobra.Reaction):
        return {cobra_model.objective.id: 1.0}

    if hasattr(cobra_model.objective, "expression") and hasattr(
        cobra_model.objective.expression, "as_coefficients_dict"
    ):
        try:
            coeffs_dict = cobra_model.objective.expression.as_coefficients_dict()
            for optlang_var, coeff in coeffs_dict.items():
                var_name = optlang_var.name
                # base_model.reactions is ObjectList, its _dict maps id to StoikaReaction
                if var_name in base_model.reactions._dict:
                    objective_terms[var_name] = objective_terms.get(var_name, 0) + coeff
                elif var_name.endswith("_reverse"):
                    potential_fwd_id = next(
                        (
                            r_obj.id
                            for r_obj in cobra_model.reactions
                            if getattr(r_obj, "reverse_variable", None)
                            and r_obj.reverse_variable.name == var_name
                        ),
                        None,
                    )
                    if potential_fwd_id in base_model.reactions._dict:
                        objective_terms[potential_fwd_id] = (
                            objective_terms.get(potential_fwd_id, 0) - coeff
                        )
                    else:
                        logger.warning(
                            "Cannot map objective term variable '%s' to a "
                            "stoika reaction.",
                            var_name,
                        )
                else:
                    logger.warning(
                        "Objective term variable '%s' could not be mapped "
                        "to a known reaction or its reverse.",
                        var_name,
                    )
        except Exception:
            logger.exception(
                "Could not parse complex objective expression from cobra.Model"
            )
    else:
        logger.warning(
            "Unsupported objective type in cobra.Model: %s",
            type(cobra_model.objective),
        )
    return objective_terms


def from_cobra_model(
    cobra_model: cobra.Model, model_id: str | None = None
) -> "BaseMetabolicModel":  # Use string literal
    # Import BaseMetabolicModel here, as it's the return type

    # Step 1: create the empty stoika model
    new_base_model = _create_base_model(cobra_model, model_id)

    # Step 2: convert components
    metabolite_map = _convert_metabolites(cobra_model, new_base_model)
    _convert_genes(
        cobra_model, new_base_model
    )  # Genes use their own type from core.gene
    _convert_reactions(cobra_model, new_base_model, metabolite_map)

    # Step 3: objective & model level metadata
    new_base_model.objective = _parse_objective(cobra_model, new_base_model)
    if cobra_model.objective and hasattr(cobra_model.objective, "direction"):
        new_base_model.objective_direction = cobra_model.objective.direction
    logger.info(
        "Objective set for new model: %s %s",
        new_base_model.objective_direction,
        new_base_model._objective_expression_terms,
    )

    new_base_model.notes = cobra_model.notes.copy() if cobra_model.notes else {}
    new_base_model.annotation = (
        cobra_model.annotation.copy() if cobra_model.annotation else {}
    )

    new_base_model._solver_problem_dirty = True
    logger.info(
        "Successfully converted cobra.Model '%s' to BaseMetabolicModel '%s'.",
        cobra_model.id,
        new_base_model.id,
    )
    return new_base_model


def load_cobra_model_from_sbml(
    filepath: str, model_id_for_pytfa: str | None = None
) -> "BaseMetabolicModel":  # Use string literal
    """
    Loads a model from an SBML file using cobrapy, then converts it to
    a stoika.BaseMetabolicModel.
    """
    # Import BaseMetabolicModel here for type hinting the return

    logger.info(f"Loading SBML model from: {filepath}")
    try:
        import cobra  # local: see the note on the module-level import above

        cobra_model_instance = cobra.io.read_sbml_model(filepath)
        logger.info(
            f"Successfully read SBML into cobra.Model: {cobra_model_instance.id}"
        )
    except Exception as e:
        logger.exception("Failed to read SBML file '%s' using cobrapy.", filepath)
        msg = f"Could not load SBML model from {filepath}: {e}"
        raise ModelError(msg) from e

    return from_cobra_model(cobra_model_instance, model_id=model_id_for_pytfa)
