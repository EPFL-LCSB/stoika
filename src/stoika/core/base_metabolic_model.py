"""
Defines the BaseMetabolicModel class for stoika.
This class serves as the foundation for stoichiometric models,
without direct thermodynamic integration or solver objects.
"""

from collections import Counter, defaultdict
from collections.abc import Iterable
import copy
import logging
import re
from typing import (
    Any,
    Protocol,
    SupportsIndex,
    TypeVar,
    cast,
)

import pandas as pd

from stoika.utils.exceptions import ModelError

from .gene import StoikaGene
from .metabolite import StoikaMetabolite
from .reaction import StoikaReaction

# if TYPE_CHECKING:
# These are only for static analysis, preventing runtime circular imports
# from stoika.optim.problem import AbstractOptimizationProblem
# from stoika.solvers.interface import SolverInterface
# from stoika.solvers.solution import Solution
# from stoika.solvers.config import SolverConfig

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


#: Compartment identifiers conventionally used for the extracellular
#: environment. Consulted only when the model's own compartment *names* carry
#: no hint (iJN1462 ships ``{'c': '', 'e': '', 'p': ''}``).
EXTERNAL_COMPARTMENT_IDS = frozenset({"e", "e0", "ex", "ext", "extracellular"})

#: Substrings that mark a compartment *name* as the extracellular environment.
EXTERNAL_COMPARTMENT_NAME_HINTS = ("extracellular", "external", "environment")


# Define a Protocol that requires an 'id' attribute
class HasId(Protocol):
    @property
    def id(self: "HasId") -> str:  # Added self type here too for completeness
        """The identifier of the object."""
        ...


T = TypeVar("T", bound=HasId)

# Define constant for comparison threshold
MAGIC_COMPARISON_THRESHOLD = 5


# A simple list-like container that also allows access by ID
class ObjectList(list[T]):
    def __init__(self: "ObjectList[T]", *args: Any) -> None:
        super().__init__(*args)
        self._dict: dict[str, T] = {}  # Explicitly typed as dict[str, T] instead of Any

    def __setitem__(
        self: "ObjectList[T]", key: SupportsIndex | slice, value: Any
    ) -> None:
        msg = "Use append/add and remove methods."
        raise NotImplementedError(msg)

    def __delitem__(self: "ObjectList[T]", key: SupportsIndex | slice) -> None:
        msg = "Use remove method."
        raise NotImplementedError(msg)

    def __contains__(self: "ObjectList[T]", item: Any) -> bool:
        if isinstance(item, str):  # <<<<---- Check if the item itself is a string ID
            return item in self._dict
        if hasattr(item, "id"):  # Check if it's an object with an 'id' attribute
            return (
                item.id in self._dict and self._dict[item.id] is item
            )  # Ensure it's the correct instance
        return super().__contains__(item)  # Fallback for other types or direct object

    def append(self: "ObjectList[T]", obj: T) -> None:  # Changed obj type to T
        if not hasattr(obj, "id"):
            error_msg = "Object must have an 'id' attribute to be added."
            raise ValueError(error_msg)

        obj_id = obj.id
        if obj_id in self._dict:
            if self._dict[obj_id] is not obj:
                error_msg = (
                    f"Object with id '{obj_id}' but different instance already exists."
                )
                raise ValueError(error_msg)
            if self._dict[obj_id] is obj and super().__contains__(
                obj
            ):  # Ensure it's in list part
                return

        super().append(obj)
        self._dict[obj_id] = obj

    def add(self: "ObjectList[T]", obj: T) -> None:  # Changed obj type to T
        self.append(obj)

    def _find_obj_and_id_for_removal(
        self: "ObjectList[T]", obj_or_id: Any | str
    ) -> tuple[Any, str]:
        if isinstance(obj_or_id, str):
            obj_id_str = obj_or_id
            if obj_id_str not in self._dict:
                error_msg = f"Object with id '{obj_id_str}' not found in list."
                raise KeyError(error_msg)
            return self._dict[obj_id_str], obj_id_str

        if hasattr(obj_or_id, "id"):
            obj_instance = obj_or_id
            instance_id = obj_instance.id
            if instance_id in self._dict and self._dict[instance_id] is obj_instance:
                return obj_instance, instance_id
            if super().__contains__(obj_instance):
                return obj_instance, instance_id
            error_msg = (
                f"Object instance '{obj_instance}' with id\
                      '{instance_id}' not found "
                f"in list, or not the registered instance for this ID."
            )
            raise KeyError(error_msg)
        error_msg = "Can only remove by object instance (with an 'id') or by string ID."
        raise TypeError(error_msg)

    def remove(self: "ObjectList[T]", obj_or_id: Any | str) -> None:
        obj_to_remove, obj_id = self._find_obj_and_id_for_removal(obj_or_id)
        try:
            super().remove(obj_to_remove)
        except ValueError as err:
            log_message = (
                f"Inconsistency: Object '{obj_id}' (instance: {obj_to_remove}) "
                f"identified for removal but not found in list by super().remove(). "
                f"_dict contained: {self._dict.get(obj_id)}"
            )
            logger.exception(log_message)
            error_msg = (
                f"Inconsistency in ObjectList: object '{obj_id}' "
                "could not be removed from list part."
            )
            raise RuntimeError(error_msg) from err
        else:
            if obj_id in self._dict and self._dict[obj_id] is obj_to_remove:
                del self._dict[obj_id]

    def get_by_id(self: "ObjectList[T]", id_str: str) -> T:
        if id_str in self._dict:
            # Explicitly cast the result to type T to satisfy mypy
            return cast("T", self._dict[id_str])
        error_msg = f"Object with id '{id_str}' not found."
        raise KeyError(error_msg)

    def get_by_any(self: "ObjectList[T]", query: str | int | T) -> list[T]:
        if isinstance(query, str):
            # Assuming obj.name exists if obj is T
            # (HasId might need 'name' too, or use getattr)
            results_str = [
                obj
                for obj in self
                if obj.id == query or getattr(obj, "name", None) == query
            ]
            if results_str:
                return results_str
        if isinstance(query, int):
            try:
                # self[query] will return T
                return [self[query]]
            except IndexError:
                return []
        # If query is T, and T is bound by HasId
        if (
            hasattr(query, "id")  # Redundant due to T bound by HasId
            and query.id in self._dict
            and self._dict[query.id] is query
        ):  # Check if query is an instance already in the list
            if query in self:  # Ensure query is an actual member
                # Explicitly cast to ensure type safety
                return [cast("T", query)]
        return []

    # --- NEW METHOD: __getattr__ for attribute-style access ---
    def __getattr__(self: "ObjectList[T]", name: str) -> T:
        """
        Allows attribute-style access to objects in the list by their ID.
        For example, model.reactions.ATPS4r if 'ATPS4r' is a reaction ID.
        """
        # Check if 'name' is a standard attribute of list or ObjectList first
        # to avoid accidentally trying to look up, e.g., 'append' as an ID.
        # This is usually handled implicitly: if 'name' is a real attribute,
        # __getattribute__ (Python's default) finds it before __getattr__ is called.
        # So, if __getattr__ is called, 'name' is NOT a standard attribute.

        if name in self._dict:
            return cast("T", self._dict[name])

        msg = (
            f"'{type(self).__name__}' object has no attribute '{name}', "
            f"and no item with ID '{name}' was found."
        )
        raise AttributeError(msg)

    # --- Optional: __dir__ for better autocompletion ---
    def __dir__(self: "ObjectList[T]") -> list[str]:
        """
        Enhance autocompletion (e.g., in IPython/Jupyter) to include item IDs.
        """
        # Get standard attributes/methods from list
        standard_attrs = set(super().__dir__())
        # Add own methods/attributes
        standard_attrs.update(self.__dict__.keys())
        standard_attrs.update(k for k in dir(self.__class__) if not k.startswith("__"))

        # Add the IDs from our _dict as potential attributes
        item_ids = set(self._dict.keys())

        return sorted(standard_attrs.union(item_ids))

    def query(
        self: "ObjectList[T]", query: str | re.Pattern[str], attribute: str = "id"
    ) -> "ObjectList[T]":
        results: ObjectList[T] = ObjectList()
        if isinstance(query, str):
            for item in self:
                if hasattr(item, attribute) and getattr(item, attribute) == query:
                    results.add(item)
        elif isinstance(query, re.Pattern):
            for item in self:
                attr_val = getattr(item, attribute, None)
                if attr_val is not None and query.search(str(attr_val)):
                    results.add(item)
        return results

    def _rebuild_dict(self: "ObjectList[T]") -> None:
        self._dict = {obj.id: obj for obj in self}


class BaseMetabolicModel:
    __id: str
    name: str | None
    metabolites: ObjectList[StoikaMetabolite]
    reactions: ObjectList[StoikaReaction]
    genes: ObjectList[StoikaGene]
    compartments: dict[str, str]
    _objective_expression_terms: dict[str, float]
    _objective_direction: str
    notes: dict[str, Any]
    annotation: dict[str, Any]
    _S: Any  # Or more specific type if S matrix is always one type
    _solver_problem_dirty: bool
    _extra_optim_constraints: list[Any]
    _extra_optim_variables: list[Any]

    def _init_from_base_model_instance(
        self: "BaseMetabolicModel",
        base_model_to_copy_from: "BaseMetabolicModel",
        name_override: str | None,
    ) -> None:
        """Helper to initialize from another BaseMetabolicModel instance."""
        self.__id = base_model_to_copy_from.id
        self.name = (
            name_override if name_override is not None else base_model_to_copy_from.name
        )

        self.metabolites = ObjectList()
        self.reactions = ObjectList()
        self.genes = ObjectList()
        metabolite_map: dict[str, StoikaMetabolite] = {}
        gene_map: dict[str, StoikaGene] = {}
        reaction_map: dict[str, StoikaReaction] = {}

        self.compartments = copy.deepcopy(base_model_to_copy_from.compartments)
        self.notes = copy.deepcopy(base_model_to_copy_from.notes)
        self.annotation = copy.deepcopy(base_model_to_copy_from.annotation)

        for met_orig in base_model_to_copy_from.metabolites:
            met_copy = met_orig.copy()
            self.add_metabolites([met_copy])
            metabolite_map[met_copy.id] = met_copy

        for gene_orig in base_model_to_copy_from.genes:
            gene_copy = gene_orig.copy()
            self.add_genes([gene_copy])
            gene_map[gene_copy.id] = gene_copy

        for rxn_orig in base_model_to_copy_from.reactions:
            new_rxn = StoikaReaction(
                id_=rxn_orig.id,
                name=rxn_orig.name,
                subsystem=rxn_orig.subsystem,
                lower_bound=rxn_orig.lower_bound,
                upper_bound=rxn_orig.upper_bound,
                gene_reaction_rule="",
                annotation=copy.deepcopy(rxn_orig.annotation),
                notes=copy.deepcopy(rxn_orig.notes),
                **copy.deepcopy(rxn_orig._unprocessed_attributes),
            )
            new_rxn.thermo = copy.deepcopy(rxn_orig.thermo)
            new_rxn._flux = rxn_orig._flux
            self.add_reactions([new_rxn])
            reaction_map[new_rxn.id] = new_rxn

            stoichiometry_to_add: dict[StoikaMetabolite, float] = {}
            for met_orig_in_rxn, stoich_coeff in rxn_orig.metabolites.items():
                copied_met_for_rxn = metabolite_map.get(met_orig_in_rxn.id)
                if copied_met_for_rxn:
                    stoichiometry_to_add[copied_met_for_rxn] = stoich_coeff
                else:
                    logger.error(
                        f"Metabolite {met_orig_in_rxn.id} not found in map \
                            for {rxn_orig.id}"
                    )
            if stoichiometry_to_add:
                new_rxn.add_metabolites(stoichiometry_to_add)

            new_rxn.gene_reaction_rule = rxn_orig.gene_reaction_rule
            if new_rxn.gene_reaction_rule:
                self._parse_gpr_for_reaction(new_rxn)

        self._objective_expression_terms = (
            base_model_to_copy_from._objective_expression_terms.copy()
        )
        self._objective_direction = base_model_to_copy_from.objective_direction
        self._S = None
        self._solver_problem_dirty = True

        # Copy extra optimization constraints if present
        if hasattr(base_model_to_copy_from, "_extra_optim_constraints"):
            self._extra_optim_constraints = copy.deepcopy(
                base_model_to_copy_from._extra_optim_constraints
            )
        else:
            self._extra_optim_constraints = []

        # Copy extra optimization variables (e.g. catabolite-repression
        # binaries) if present
        if hasattr(base_model_to_copy_from, "_extra_optim_variables"):
            self._extra_optim_variables = copy.deepcopy(
                base_model_to_copy_from._extra_optim_variables
            )
        else:
            self._extra_optim_variables = []

    def __init__(
        self: "BaseMetabolicModel",
        id_or_model: str | Any | None = None,
        name: str | None = None,
    ) -> None:
        if isinstance(id_or_model, str) or id_or_model is None:
            _temp_id = id_or_model if id_or_model else "untitled_model"
            self.__id: str = _temp_id
            self.name: str | None = name
            if self.name is None:
                self.name = self.id
            self.metabolites: ObjectList[StoikaMetabolite] = ObjectList()
            self.reactions: ObjectList[StoikaReaction] = ObjectList()
            self.genes: ObjectList[StoikaGene] = ObjectList()
            self.compartments: dict[str, str] = {}
            self._objective_expression_terms: dict[str, float] = {}
            self._objective_direction: str = "max"
            self.notes: dict[str, Any] = {}
            self.annotation: dict[str, Any] = {}
            self._S: Any = None
            self._solver_problem_dirty: bool = True
            self._extra_optim_constraints: list[Any] = []
            self._extra_optim_variables: list[Any] = []

        elif isinstance(id_or_model, BaseMetabolicModel):
            self._init_from_base_model_instance(id_or_model, name)  # Call helper

        elif hasattr(id_or_model, "id"):
            error_msg = (
                "To create a BaseMetabolicModel from an existing cobra.Model object "
                "(or other foreign model types), "
                "use a dedicated importer/adapter function (e.g., from_cobra_model)."
            )
            raise TypeError(error_msg)
        elif id_or_model is not None:
            error_msg = f"Invalid id_or_model type: {type(id_or_model)}"
            raise TypeError(error_msg)

    @property
    def _id(self: "BaseMetabolicModel") -> str:
        return self.__id

    @_id.setter
    def _id(self: "BaseMetabolicModel", value: str) -> None:
        if not value or not isinstance(value, str):
            error_msg = "Model ID cannot be empty."
            raise ValueError(error_msg)
        self.__id = value
        self._solver_problem_dirty = True

    @property
    def id(self: "BaseMetabolicModel") -> str:
        return self.__id

    @id.setter
    def id(self: "BaseMetabolicModel", value: str) -> None:
        if not value or not isinstance(value, str):
            error_msg = "Model ID must be a non-empty string."
            raise ValueError(error_msg)
        self.__id = value
        self._solver_problem_dirty = True

    def _get_objective(self: "BaseMetabolicModel") -> dict[StoikaReaction, float]:
        obj_dict: dict[StoikaReaction, float] = {}
        if not self._objective_expression_terms:
            return {}
        for rxn_id, coeff in self._objective_expression_terms.items():
            rxn = self.reactions._dict.get(rxn_id)
            if rxn is None:
                logger.warning(
                    f"Reaction '{rxn_id}' in objective not found "
                    "in model.reactions. Skipping."
                )
                continue
            if isinstance(rxn, StoikaReaction):
                obj_dict[rxn] = coeff
            else:
                logger.error(
                    f"Object with ID '{rxn_id}' found in reactions._dict is not a "
                    f"StoikaReaction instance (type: {type(rxn)}). "
                    "Skipping from objective."
                )
        return obj_dict

    def _set_objective(
        self: "BaseMetabolicModel",
        value: str | StoikaReaction | dict[str | StoikaReaction, float] | None,
    ) -> None:
        new_objective_terms = self._parse_objective_value(value)
        if self._objective_expression_terms != new_objective_terms:
            self._objective_expression_terms = new_objective_terms
            self._solver_problem_dirty = True
        logger.debug(f"Objective set to: {self._objective_expression_terms}")

    objective = property(_get_objective, _set_objective)

    def _parse_objective_dict(
        self: "BaseMetabolicModel", obj_dict: dict[str | StoikaReaction, float]
    ) -> dict[str, float]:
        new_terms: dict[str, float] = {}
        if not obj_dict:
            return new_terms
        for k, v_coeff in obj_dict.items():
            rxn_id: str
            if isinstance(k, str):
                rxn_id = k
            elif isinstance(k, StoikaReaction):
                rxn_id = k.id
            else:
                error_msg = (
                    "Objective keys must be reaction ID strings "
                    "or StoikaReaction objects."
                )
                raise TypeError(error_msg)
            if rxn_id not in self.reactions._dict:
                error_msg = f"Reaction '{rxn_id}' in objective dict not found in model."
                raise ValueError(error_msg)
            try:
                coeff = float(v_coeff)
            except (ValueError, TypeError) as err:
                error_msg = f"Objective coefficient for '{rxn_id}' must be a number."
                raise TypeError(error_msg) from err
            else:
                new_terms[rxn_id] = coeff
        return new_terms

    def _parse_objective_value(
        self: "BaseMetabolicModel",
        value: str | StoikaReaction | dict[str | StoikaReaction, float] | None,
    ) -> dict[str, float]:
        if value is None:
            return {}
        if isinstance(value, str):
            try:
                self.reactions.get_by_id(value)
            except KeyError as e:
                error_msg = f"Reaction ID '{value}' not found for objective."
                raise ValueError(error_msg) from e
            else:
                return {value: 1.0}
        if isinstance(value, StoikaReaction):
            if value not in self.reactions:
                error_msg = f"Reaction object '{value.id}' not part of the model."
                raise ValueError(error_msg)
            return {value.id: 1.0}
        if isinstance(value, dict):
            return self._parse_objective_dict(value)
        error_msg = (
            f"Invalid objective type. Must be reaction, ID, dict, or None. "
            f"Got {type(value)}"
        )
        raise TypeError(error_msg)

    @property
    def objective_direction(self: "BaseMetabolicModel") -> str:
        return self._objective_direction

    @objective_direction.setter
    def objective_direction(self: "BaseMetabolicModel", value: str) -> None:
        norm_value = value.lower()
        if norm_value not in ["max", "maximize", "min", "minimize"]:
            error_msg = "Objective direction must be 'max' or 'min'."
            raise ValueError(error_msg)
        direction = "max" if norm_value.startswith("max") else "min"
        if self._objective_direction != direction:
            self._objective_direction = direction
            self._solver_problem_dirty = True
        logger.debug(f"Objective direction set to: {self._objective_direction}")

    def add_metabolites(
        self: "BaseMetabolicModel",
        metabolite_list: StoikaMetabolite | Iterable[StoikaMetabolite],
    ) -> None:
        single_item = False
        if isinstance(metabolite_list, StoikaMetabolite):
            single_item = True
        elif isinstance(metabolite_list, str):
            error_msg = "Cannot add metabolites from a string ID directly here."
            raise TypeError(error_msg)

        if single_item or (not isinstance(metabolite_list, Iterable)):
            metabolite_list = [metabolite_list]  # type: ignore[list-item]

        added_any = False
        for met in metabolite_list:  # type: ignore[union-attr] # Now checked
            if not isinstance(met, StoikaMetabolite):
                error_msg = (
                    f"Can only add StoikaMetabolite objects, not {type(met)}."
                )
                raise TypeError(error_msg)
            if met.id in self.metabolites._dict:
                if self.metabolites._dict[met.id] is met:
                    logger.debug(
                        f"Metabolite {met.id} (same instance) already in model."
                    )
                else:
                    logger.warning(
                        f"Metabolite {met.id} (different instance) "
                        "already in model. Skipping."
                    )
                continue
            self.metabolites.add(met)
            added_any = True
            if met.compartment and met.compartment not in self.compartments:
                self.compartments[met.compartment] = ""
        if added_any:
            self._solver_problem_dirty = True

    def _get_metabolites_to_remove(
        self: "BaseMetabolicModel",
        metabolite_query_list: (
            StoikaMetabolite | Iterable[StoikaMetabolite | str]
        ),
    ) -> list[StoikaMetabolite]:
        actual_query_list: Iterable[Any]
        if isinstance(metabolite_query_list, StoikaMetabolite | str):  # Simplified
            actual_query_list = [metabolite_query_list]
        elif not isinstance(metabolite_query_list, Iterable):
            error_msg = "Input must be a single item or an iterable."
            raise TypeError(error_msg)
        else:
            actual_query_list = metabolite_query_list

        actual_mets_to_remove: list[StoikaMetabolite] = []
        for item in actual_query_list:
            met_obj = None
            if isinstance(item, str):
                met_candidate = self.metabolites._dict.get(item)
                if met_candidate is None:
                    logger.warning(
                        f"Metabolite with ID '{item}' not found for removal."
                    )
                else:
                    met_obj = met_candidate
            elif isinstance(item, StoikaMetabolite):
                if item in self.metabolites:
                    met_obj = item
                else:
                    logger.warning(
                        f"Metabolite object '{item.id}' not in model for removal."
                    )
            else:
                error_msg = "Can only remove StoikaMetabolite objects or their IDs."
                raise TypeError(error_msg)
            if met_obj and met_obj not in actual_mets_to_remove:
                actual_mets_to_remove.append(met_obj)
        return actual_mets_to_remove

    def remove_metabolites(
        self: "BaseMetabolicModel",
        metabolite_list: StoikaMetabolite | Iterable[StoikaMetabolite | str],
        *,
        remove_orphans: bool = False,
    ) -> None:
        mets_to_remove = self._get_metabolites_to_remove(metabolite_list)
        if not mets_to_remove:
            return
        reactions_to_potentially_remove: list[StoikaReaction] = []
        for rxn in list(self.reactions):
            mets_in_this_rxn_to_remove = [
                m for m in mets_to_remove if m in rxn.metabolites
            ]
            if mets_in_this_rxn_to_remove:
                rxn.remove_metabolites(mets_in_this_rxn_to_remove)
                if remove_orphans and not rxn.metabolites:
                    if rxn not in reactions_to_potentially_remove:
                        reactions_to_potentially_remove.append(rxn)
        if reactions_to_potentially_remove:
            logger.info(
                "Removing orphan reactions due to metabolite removal: "
                f"{[rxn.id for rxn in reactions_to_potentially_remove]}."
            )
            self.remove_reactions(reactions_to_potentially_remove)
        for met_obj in mets_to_remove:
            if met_obj.id in self.metabolites._dict:
                self.metabolites.remove(met_obj)
            else:
                logger.warning(
                    f"Metabolite {met_obj.id} was already removed or "
                    "not found during final model list removal."
                )
        self._solver_problem_dirty = True

    def add_reactions(
        self: "BaseMetabolicModel",
        reaction_list: StoikaReaction | Iterable[StoikaReaction],
    ) -> None:
        actual_reaction_list: Iterable[Any]
        if isinstance(reaction_list, StoikaReaction):
            actual_reaction_list = [reaction_list]
        elif not isinstance(reaction_list, Iterable) or isinstance(reaction_list, str):
            error_msg = "Input must be a StoikaReaction or an iterable of them."
            raise TypeError(error_msg)
        else:
            actual_reaction_list = reaction_list

        added_any = False
        for rxn in actual_reaction_list:  # type: ignore[union-attr] # Now checked
            if not isinstance(rxn, StoikaReaction):
                error_msg = f"Can only add StoikaReaction objects, not {type(rxn)}."
                raise TypeError(error_msg)
            if rxn.id in self.reactions._dict:
                if self.reactions._dict[rxn.id] is rxn:
                    logger.debug(f"Reaction {rxn.id} (same instance) already in model.")
                else:
                    logger.warning(
                        f"Reaction {rxn.id} (different instance) "
                        "already in model. Skipping."
                    )
                continue
            for met in rxn.metabolites:  # This metabolites is
                # a copy, direct access to _metabolites
                if met.id not in self.metabolites._dict:  # Check against
                    # model's metabolites
                    error_msg = (
                        f"Metabolite {met.id} in reaction {rxn.id} is not part "
                        "of the model. Add metabolites first."
                    )
                    raise ModelError(error_msg)
            rxn.model = self
            self.reactions.add(rxn)
            added_any = True
            self._parse_gpr_for_reaction(rxn)
        if added_any:
            self._solver_problem_dirty = True

    def _get_reactions_to_remove(
        self: "BaseMetabolicModel",
        reaction_query_list: StoikaReaction | Iterable[StoikaReaction | str],
    ) -> list[StoikaReaction]:
        actual_query_list: Iterable[Any]
        if isinstance(reaction_query_list, StoikaReaction | str):  # Simplified
            actual_query_list = [reaction_query_list]
        elif not isinstance(reaction_query_list, Iterable):
            error_msg = "Input must be a single item or an iterable."
            raise TypeError(error_msg)
        else:
            actual_query_list = reaction_query_list

        actual_rxns_to_remove: list[StoikaReaction] = []
        for item in actual_query_list:
            rxn_obj = None
            if isinstance(item, str):
                try:
                    rxn_obj = self.reactions.get_by_id(item)
                except KeyError:
                    logger.warning(f"Reaction with ID '{item}' not found for removal.")
            elif isinstance(item, StoikaReaction):
                if item in self.reactions:
                    rxn_obj = item
                else:
                    logger.warning(
                        f"Reaction object '{item.id}' not in model for removal."
                    )
            else:
                error_msg = "Can only remove StoikaReaction objects or their IDs."
                raise TypeError(error_msg)
            if rxn_obj and rxn_obj not in actual_rxns_to_remove:
                actual_rxns_to_remove.append(rxn_obj)
        return actual_rxns_to_remove

    def _unlink_reaction_from_dependencies(
        self: "BaseMetabolicModel", rxn_obj: StoikaReaction
    ) -> None:
        for met in list(rxn_obj.metabolites.keys()):
            if hasattr(met, "_remove_reaction") and callable(met._remove_reaction):
                met._remove_reaction(rxn_obj)
            else:
                logger.debug(f"Metabolite {met.id} lacks _remove_reaction method.")
        for gene in list(rxn_obj.genes):
            if hasattr(gene, "_remove_reaction") and callable(gene._remove_reaction):
                gene._remove_reaction(rxn_obj)
            else:
                logger.debug(f"Gene {gene.id} lacks _remove_reaction method.")
        rxn_obj.model = None

    def remove_reactions(
        self: "BaseMetabolicModel",
        reaction_list: StoikaReaction | Iterable[StoikaReaction | str],
    ) -> None:
        rxns_to_remove = self._get_reactions_to_remove(reaction_list)
        if not rxns_to_remove:
            return

        # --- Clean up extra optimization constraints ---
        # Identify variables associated with these reactions so we can remove them
        # from any _extra_optim_constraints that might be present.
        vars_to_remove = set()
        for rxn_obj in rxns_to_remove:
            # Standard IDs and Variable names
            vars_to_remove.add(rxn_obj.id)
            vars_to_remove.add(f"F_{rxn_obj.id}")
            vars_to_remove.add(f"R_{rxn_obj.id}")
            # Potential thermo variable names (duck-typing check)
            if hasattr(rxn_obj, "forward_use_variable_name"):
                vars_to_remove.add(rxn_obj.forward_use_variable_name)
            if hasattr(rxn_obj, "backward_use_variable_name"):
                vars_to_remove.add(rxn_obj.backward_use_variable_name)
            if hasattr(rxn_obj, "not_use_variable_name"):
                vars_to_remove.add(rxn_obj.not_use_variable_name)
            # Add other potential derived names if needed, e.g. "DG_{rxn_obj.id}"

        # Now remove reactions from the model
        for rxn_obj in rxns_to_remove:
            self._unlink_reaction_from_dependencies(rxn_obj)
            if rxn_obj.id in self.reactions._dict:
                self.reactions.remove(rxn_obj)
            else:
                logger.warning(
                    f"Reaction {rxn_obj.id} was already removed or not found."
                )
            if rxn_obj.id in self._objective_expression_terms:
                del self._objective_expression_terms[rxn_obj.id]

        # --- Update _extra_optim_constraints expressions ---
        if hasattr(self, "_extra_optim_constraints") and self._extra_optim_constraints:
            for constraint in self._extra_optim_constraints:
                # Handle dictionary based constraints (JSON loaded)
                if isinstance(constraint, dict):
                    if "expression" in constraint and isinstance(
                        constraint["expression"], dict
                    ):
                        expr = constraint["expression"]
                        keys_to_drop = [k for k in expr if k in vars_to_remove]
                        for k in keys_to_drop:
                            del expr[k]
                        if keys_to_drop:
                            logger.debug(
                                f"Removed {len(keys_to_drop)} terms from constraint "
                                f"'{constraint.get('name', 'unknown')}' due to removal of reactions."
                            )
                # Handle object based constraints (if any)
                elif hasattr(constraint, "expression") and isinstance(
                    constraint.expression, dict
                ):
                    expr = constraint.expression
                    keys_to_drop = [k for k in expr if k in vars_to_remove]
                    for k in keys_to_drop:
                        del expr[k]
                    if keys_to_drop:
                        logger.debug(
                            f"Removed {len(keys_to_drop)} terms from constraint "
                            f"'{getattr(constraint, 'name', 'unknown')}' due to removal of reactions."
                        )

        self._solver_problem_dirty = True

    def add_genes(
        self: "BaseMetabolicModel", gene_list: StoikaGene | Iterable[StoikaGene]
    ) -> None:
        actual_gene_list: Iterable[Any]
        if isinstance(gene_list, StoikaGene):
            actual_gene_list = [gene_list]
        elif not isinstance(gene_list, Iterable) or isinstance(gene_list, str):
            error_msg = "Input must be a StoikaGene or an iterable of them."
            raise TypeError(error_msg)
        else:
            actual_gene_list = gene_list

        for gene in actual_gene_list:  # type: ignore[union-attr] # Now checked
            if not isinstance(gene, StoikaGene):
                error_msg = f"Can only add StoikaGene objects, not {type(gene)}."
                raise TypeError(error_msg)
            if gene.id in self.genes._dict:
                if self.genes._dict[gene.id] is gene:
                    logger.debug(f"Gene {gene.id} (same instance) already in model.")
                else:
                    logger.warning(
                        f"Gene {gene.id} (different instance) "
                        "already in model. Skipping."
                    )
                continue
            self.genes.add(gene)

    def _parse_gpr_for_reaction(
        self: "BaseMetabolicModel", reaction: StoikaReaction
    ) -> None:
        for gene in list(reaction.genes):
            if hasattr(gene, "_remove_reaction"):
                gene._remove_reaction(reaction)
            if hasattr(reaction, "_remove_gene"):
                reaction._remove_gene(gene)
        if not reaction.gene_reaction_rule:
            return
        potential_gene_ids = set(
            re.findall(r"\b([a-zA-Z0-9_.-]+)\b", reaction.gene_reaction_rule)
        )
        gpr_keywords = {"and", "or", "AND", "OR"}
        actual_gene_ids = potential_gene_ids - gpr_keywords
        genes_linked = False
        for gene_id in actual_gene_ids:
            gene_obj = self.genes._dict.get(gene_id)
            if gene_obj is not None:
                if hasattr(reaction, "_add_gene"):
                    reaction._add_gene(gene_obj)
                genes_linked = True
            else:
                warning_msg = (
                    f"Gene '{gene_id}' from GPR of reaction '{reaction.id}' "
                    "not found in model. It will not be linked. Add genes to "
                    "model first for complete GPR parsing."
                )
                logger.warning(warning_msg)
        if genes_linked:
            self._solver_problem_dirty = True

    def _build_s_matrix_coeffs(
        self: "BaseMetabolicModel",
    ) -> tuple[
        list[str],
        list[str],
        defaultdict[str, defaultdict[str, float]],
        dict[str, int],
        dict[str, int],
    ]:
        metabolite_ids = [met.id for met in self.metabolites]
        reaction_ids = [rxn.id for rxn in self.reactions]
        s_matrix_coeffs: defaultdict[str, defaultdict[str, float]] = defaultdict(
            lambda: defaultdict(float)
        )
        met_order = {met_id: i for i, met_id in enumerate(metabolite_ids)}
        rxn_order = {rxn_id: i for i, rxn_id in enumerate(reaction_ids)}
        for rxn in self.reactions:
            for met, stoich in rxn.metabolites.items():
                if met.id in met_order:
                    s_matrix_coeffs[rxn.id][met.id] = stoich
        return metabolite_ids, reaction_ids, s_matrix_coeffs, met_order, rxn_order

    def _create_s_matrix_dataframe(
        self: "BaseMetabolicModel",
        metabolite_ids: list[str],
        reaction_ids: list[str],
        s_matrix_coeffs: defaultdict[str, defaultdict[str, float]],
    ) -> Any:
        dataframe = pd.DataFrame(0.0, index=metabolite_ids, columns=reaction_ids)
        for rxn_id, met_coeffs in s_matrix_coeffs.items():
            if rxn_id in dataframe.columns:
                for met_id, coeff in met_coeffs.items():
                    if met_id in dataframe.index:
                        dataframe.loc[met_id, rxn_id] = coeff
        return dataframe

    def _create_s_matrix_scipy_sparse(
        self: "BaseMetabolicModel",
        metabolite_ids: list[str],
        reaction_ids: list[str],
        s_matrix_coeffs: defaultdict[str, defaultdict[str, float]],
        met_order: dict[str, int],
        rxn_order: dict[str, int],
    ) -> Any:
        from scipy.sparse import dok_matrix

        matrix = dok_matrix((len(metabolite_ids), len(reaction_ids)), dtype=float)
        for rxn_id, met_coeffs_dict in s_matrix_coeffs.items():
            j = rxn_order.get(rxn_id)
            if j is None:
                continue
            for met_id, coeff in met_coeffs_dict.items():
                i = met_order.get(met_id)
                if i is None:
                    continue
                matrix[i, j] = coeff
        return matrix

    def _create_s_matrix_numpy_array(
        self: "BaseMetabolicModel",
        metabolite_ids: list[str],
        reaction_ids: list[str],
        s_matrix_coeffs: defaultdict[str, defaultdict[str, float]],
        met_order: dict[str, int],
        rxn_order: dict[str, int],
    ) -> Any:
        import numpy as np

        matrix = np.zeros((len(metabolite_ids), len(reaction_ids)), dtype=float)
        for rxn_id, met_coeffs_dict in s_matrix_coeffs.items():
            j = rxn_order.get(rxn_id)
            if j is None:
                continue
            for met_id, coeff in met_coeffs_dict.items():
                i = met_order.get(met_id)
                if i is None:
                    continue
                matrix[i, j] = coeff
        return matrix

    def get_stoichiometric_matrix(
        self: "BaseMetabolicModel", array_type: str = "DataFrame"
    ) -> Any:
        met_ids, rxn_ids, s_coeffs, met_ord, rxn_ord = self._build_s_matrix_coeffs()
        if array_type == "DataFrame":
            return self._create_s_matrix_dataframe(met_ids, rxn_ids, s_coeffs)
        if array_type == "dok":
            return self._create_s_matrix_scipy_sparse(
                met_ids, rxn_ids, s_coeffs, met_ord, rxn_ord
            )
        if array_type == "array":
            return self._create_s_matrix_numpy_array(
                met_ids, rxn_ids, s_coeffs, met_ord, rxn_ord
            )
        error_msg = f"Unsupported array_type: {array_type}"
        raise ValueError(error_msg)

    def _format_flux_summary_line(
        self: "BaseMetabolicModel", rxn_id: str, flux_val: Any
    ) -> str:
        flux_str = f"{flux_val:.4f}" if isinstance(flux_val, float) else str(flux_val)
        return f"  {rxn_id}: {flux_str}"

    def _format_fva_summary_line(
        self: "BaseMetabolicModel", rxn_id: str, row: Any
    ) -> str:
        min_flux = row.get("minimum", "N/A")
        max_flux = row.get("maximum", "N/A")
        min_flux_str = (
            f"{min_flux:.4f}" if isinstance(min_flux, float) else str(min_flux)
        )
        max_flux_str = (
            f"{max_flux:.4f}" if isinstance(max_flux, float) else str(max_flux)
        )
        return f"  {rxn_id}: min={min_flux_str}, max={max_flux_str}"

    def summary(
        self: "BaseMetabolicModel", solution: Any | None = None, fva: Any | None = None
    ) -> None:
        logger.info(f"Model ID: {self.id}")
        logger.info(f"Name: {self.name}")
        logger.info(f"Number of metabolites: {len(self.metabolites)}")
        logger.info(f"Number of reactions: {len(self.reactions)}")
        logger.info(f"Number of genes: {len(self.genes)}")
        obj_terms = [
            f"{coeff}*{rxn_id}"
            for rxn_id, coeff in self._objective_expression_terms.items()
        ]
        obj_str = f" ({' + '.join(obj_terms)})" if obj_terms else ": Not set"
        logger.info(f"Objective: {self.objective_direction}{obj_str}")
        if solution:
            logger.info("Solution Summary (Top %s Fluxes):", MAGIC_COMPARISON_THRESHOLD)
            fluxes = solution.fluxes if hasattr(solution, "fluxes") else solution
            if isinstance(fluxes, dict) or hasattr(fluxes, "items"):
                for i, (rxn_id, flux_val) in enumerate(fluxes.items()):
                    if i >= MAGIC_COMPARISON_THRESHOLD:
                        logger.info("... and more.")
                        break
                    logger.info(self._format_flux_summary_line(rxn_id, flux_val))
            else:
                logger.info("  Solution fluxes not in expected format.")
        if fva is not None:
            logger.info(
                "Flux Variability Analysis Summary (Top %s Reactions):",
                MAGIC_COMPARISON_THRESHOLD,
            )
            if hasattr(fva, "iterrows"):
                for i, (rxn_id, row) in enumerate(fva.iterrows()):  # type: ignore[attr-defined]
                    if i >= MAGIC_COMPARISON_THRESHOLD:
                        logger.info("... and more.")
                        break
                    logger.info(self._format_fva_summary_line(rxn_id, row))
            else:
                logger.info("  FVA results not in expected DataFrame format.")

    def _copy_basic_attributes(
        self: "BaseMetabolicModel", new_model: "BaseMetabolicModel"
    ) -> None:
        new_model.compartments = copy.deepcopy(self.compartments)
        new_model.notes = copy.deepcopy(self.notes)
        new_model.annotation = copy.deepcopy(self.annotation)
        # Deep copy extra optimization constraints
        if hasattr(self, "_extra_optim_constraints"):
            new_model._extra_optim_constraints = copy.deepcopy(
                self._extra_optim_constraints
            )
        else:
            new_model._extra_optim_constraints = []
        # Deep copy extra optimization variables (catabolite-repression binaries)
        if hasattr(self, "_extra_optim_variables"):
            new_model._extra_optim_variables = copy.deepcopy(
                self._extra_optim_variables
            )
        else:
            new_model._extra_optim_variables = []

    def _copy_metabolites_to_model(
        self: "BaseMetabolicModel", new_model: "BaseMetabolicModel"
    ) -> dict[str, StoikaMetabolite]:
        metabolite_map: dict[str, StoikaMetabolite] = {}
        mets_to_add = [met_orig.copy() for met_orig in self.metabolites]
        if mets_to_add:
            new_model.add_metabolites(mets_to_add)
        for met_copy in new_model.metabolites:
            metabolite_map[met_copy.id] = met_copy
        return metabolite_map

    def _copy_genes_to_model(
        self: "BaseMetabolicModel", new_model: "BaseMetabolicModel"
    ) -> dict[str, StoikaGene]:
        gene_map: dict[str, StoikaGene] = {}
        genes_to_add = [gene_orig.copy() for gene_orig in self.genes]
        if genes_to_add:
            new_model.add_genes(genes_to_add)
        for gene_copy in new_model.genes:
            gene_map[gene_copy.id] = gene_copy
        return gene_map

    def _copy_reactions_structure_to_model(
        self: "BaseMetabolicModel", new_model: "BaseMetabolicModel"
    ) -> dict[str, StoikaReaction]:
        reaction_map: dict[str, StoikaReaction] = {}
        rxns_to_add = []
        for rxn_orig in self.reactions:
            new_rxn = StoikaReaction(
                id_=rxn_orig.id,
                name=rxn_orig.name,
                subsystem=rxn_orig.subsystem,
                lower_bound=rxn_orig.lower_bound,
                upper_bound=rxn_orig.upper_bound,
                gene_reaction_rule="",
                annotation=copy.deepcopy(rxn_orig.annotation),
                notes=copy.deepcopy(rxn_orig.notes),
                **copy.deepcopy(rxn_orig._unprocessed_attributes),
            )
            new_rxn.thermo = copy.deepcopy(rxn_orig.thermo)
            new_rxn._flux = rxn_orig._flux
            rxns_to_add.append(new_rxn)
        if rxns_to_add:
            new_model.add_reactions(rxns_to_add)
        for rxn_copy in new_model.reactions:
            reaction_map[rxn_copy.id] = rxn_copy
        return reaction_map

    def _copy_reaction_metabolites(
        self: "BaseMetabolicModel",
        reaction_map: dict[str, StoikaReaction],
        metabolite_map: dict[str, StoikaMetabolite],
    ) -> None:
        for rxn_orig_id, rxn_orig in self.reactions._dict.items():
            rxn_copy = reaction_map.get(rxn_orig_id)
            if not rxn_copy:
                logger.error(
                    f"Copied reaction {rxn_orig_id} not found in map for mets."
                )
                continue
            stoichiometry_to_add: dict[StoikaMetabolite, float] = {}
            for met_orig, stoich_coeff in rxn_orig.metabolites.items():
                met_copy = metabolite_map.get(met_orig.id)
                if met_copy is not None:
                    stoichiometry_to_add[met_copy] = stoich_coeff
                else:
                    logger.exception(
                        f"Metabolite '{met_orig.id}' from reaction '{rxn_orig.id}' "
                        f"not found in metabolite_map during copy. This is unexpected."
                    )
                    error_msg = (
                        f"Error during model copy: Metabolite '{met_orig.id}' "
                        f"in reaction '{rxn_orig.id}' is missing from copied "
                        "metabolites."
                    )
                    raise ModelError(error_msg)
            if stoichiometry_to_add:
                rxn_copy.add_metabolites(stoichiometry_to_add)

    def _finalize_copied_model_properties(
        self: "BaseMetabolicModel", new_model: "BaseMetabolicModel"
    ) -> None:
        new_model.objective = self._objective_expression_terms.copy()
        new_model.objective_direction = self.objective_direction
        new_model._solver_problem_dirty = True

    def copy(self: "BaseMetabolicModel") -> "BaseMetabolicModel":
        new_model_id = self.id + "_copy"
        new_model_name = (self.name + "_copy") if self.name else new_model_id
        new_model = self.__class__(id_or_model=new_model_id, name=new_model_name)
        self._copy_basic_attributes(new_model)
        metabolite_map = self._copy_metabolites_to_model(new_model)
        self._copy_genes_to_model(new_model)
        reaction_map = self._copy_reactions_structure_to_model(new_model)
        self._copy_reaction_metabolites(reaction_map, metabolite_map)
        for rxn_orig_id, rxn_orig in self.reactions._dict.items():
            rxn_copy = reaction_map.get(rxn_orig_id)
            if not rxn_copy:
                logger.error(f"Copied reaction {rxn_orig_id} not found in map for GPR.")
                continue
            rxn_copy.gene_reaction_rule = rxn_orig.gene_reaction_rule
            if rxn_copy.gene_reaction_rule:
                new_model._parse_gpr_for_reaction(rxn_copy)
        self._finalize_copied_model_properties(new_model)
        return new_model

    def _notify_reaction_bound_change(
        self: "BaseMetabolicModel", reaction: StoikaReaction
    ) -> None:
        self._solver_problem_dirty = True
        logger.debug(f"Reaction {reaction.id} bounds changed. Model marked dirty.")

    def _notify_reaction_stoichiometry_change(
        self: "BaseMetabolicModel", reaction: StoikaReaction
    ) -> None:
        self._solver_problem_dirty = True
        logger.debug(
            f"Reaction {reaction.id} stoichiometry changed. Model marked dirty."
        )

    def _notify_reaction_gpr_change(
        self: "BaseMetabolicModel", reaction: StoikaReaction
    ) -> None:
        logger.debug(
            f"Reaction {reaction.id} GPR string changed. Reparsing may be needed."
        )
        self._parse_gpr_for_reaction(reaction)

    def __repr__(self: "BaseMetabolicModel") -> str:
        return f"<BaseMetabolicModel {self.id} at {hex(id(self))}>"

    def __len__(self: "BaseMetabolicModel") -> int:
        return len(self.reactions)

    def __getstate__(self: "BaseMetabolicModel") -> dict[str, Any]:
        return self.__dict__

    def __setstate__(self: "BaseMetabolicModel", state: dict[str, Any]) -> None:
        self.__dict__.update(state)

    # ------------------------------------------------------------------
    # boundary-reaction taxonomy
    # ------------------------------------------------------------------
    # `StoikaReaction.is_exchange` is `len(metabolites) == 1`, which is the
    # definition of a *boundary* reaction, not of an exchange. Intracellular
    # sinks (`SK_x_c`, `sink_x_c`) and demands (`DM_x_c`) satisfy it too, and
    # a sink whose lower bound is negative is a *source* of an intracellular
    # metabolite the network cannot otherwise make. Closing one because it
    # looked like an exchange changes the model's chemistry rather than its
    # medium: on iJN1462 that closes `sink_pqqA_kt_c` (the PqqA peptide) and
    # FBA growth drops to exactly 0. The helpers below let medium code act on
    # the environment only.

    def find_external_compartment(self: "BaseMetabolicModel") -> str | None:
        """
        Identify the compartment that this model's boundary reactions treat as
        the environment.

        Decided from the boundary reactions themselves, in three steps, each
        restricted to compartments that actually hold a boundary metabolite:

        1. a compartment *name* containing an external hint
           ("extracellular space", "Extracellular", ...);
        2. failing that, a conventional compartment *id* (``e``, ``e0``, ...) —
           needed for models that ship empty compartment names;
        3. failing that, the compartment holding the most boundary
           metabolites, ties broken by id so the answer is deterministic.

        Returns None when the model has no boundary reaction at all.
        """
        counts: Counter[str] = Counter()
        for rxn in self.reactions:
            if len(rxn.metabolites) != 1:
                continue
            met = next(iter(rxn.metabolites))
            if met.compartment:
                counts[met.compartment] += 1

        if not counts:
            return None

        def _best(candidates: list[str]) -> str:
            return max(sorted(candidates), key=lambda c: counts[c])

        named = [
            cid
            for cid in counts
            if any(
                hint in (self.compartments.get(cid) or "").lower()
                for hint in EXTERNAL_COMPARTMENT_NAME_HINTS
            )
        ]
        if named:
            return _best(named)

        conventional = [
            cid for cid in counts if cid.lower() in EXTERNAL_COMPARTMENT_IDS
        ]
        if conventional:
            return _best(conventional)

        return _best(list(counts))

    def classify_boundary_reactions(
        self: "BaseMetabolicModel",
    ) -> tuple[list[StoikaReaction], list[StoikaReaction]]:
        """
        Split the boundary reactions into environmental exchanges and
        intracellular sinks/demands.

        Returns:
            ``(exchanges, internal_boundaries)``. ``exchanges`` are the
            boundary reactions whose single metabolite sits in the external
            compartment — the ones a medium is entitled to set.
            ``internal_boundaries`` are sinks and demands on intracellular
            metabolites, which belong to the model's chemistry.

            A model whose boundary metabolites are all external — every
            E. coli model here, iSO783 — returns an empty second list, so
            callers that act on ``exchanges`` alone behave exactly as they did
            when they acted on every boundary reaction.

        """
        external = self.find_external_compartment()
        exchanges: list[StoikaReaction] = []
        internal: list[StoikaReaction] = []
        for rxn in self.reactions:
            if len(rxn.metabolites) != 1:
                continue
            met = next(iter(rxn.metabolites))
            if external is None or met.compartment == external:
                exchanges.append(rxn)
            else:
                internal.append(rxn)
        return exchanges, internal

    def apply_medium(
        self: "BaseMetabolicModel",
        medium_definition: dict[str, tuple[float, float]],
        default_unspecified_bounds: tuple[float, float] | None = (0.0, 0.0),
        exclusive: bool = False,  # If True, exchanges not in medium_definition get default_unspecified_bounds
    ) -> int:
        """
        Applies a medium definition by setting bounds of specified exchange reactions.

        Args:
            medium_definition: Dict {exchange_reaction_id: (lower_bound, upper_bound)}.
            default_unspecified_bounds: Tuple (lb, ub) for exchange reactions NOT in
                                         medium_definition. This is ONLY applied if 'exclusive'
                                         is True, OR if this argument is explicitly provided (not None).
                                         If None AND exclusive is False, unspecified exchanges are unchanged.
                                         If exclusive is True and this is None, it defaults to (0.0, 0.0).
            exclusive: If True, all exchange reactions NOT in medium_definition will have their
                       bounds set according to default_unspecified_bounds (which defaults
                       to (0.0, 0.0) if not provided).
                       If False, only exchanges in medium_definition are affected, unless
                       default_unspecified_bounds is explicitly set, in which case those
                       not in medium_definition also get these default bounds.

        Returns:
            Number of reaction bounds changed.

        """
        if not isinstance(medium_definition, dict):
            raise TypeError("medium_definition must be a dictionary.")

        changed_bounds_count = 0
        # The blanket "everything else" pass below must reach environmental
        # exchanges only; intracellular sinks/demands are model chemistry, not
        # medium (see `classify_boundary_reactions`).
        boundary_exchanges, internal_boundaries = self.classify_boundary_reactions()

        if not boundary_exchanges:
            logger.warning(
                f"No exchange reactions found in model '{self.id}'. Medium not applied."
            )
            return 0

        # Apply bounds for reactions specified in the medium_definition
        for rxn_id, bounds in medium_definition.items():
            if rxn_id not in self.reactions:
                logger.warning(
                    f"Reaction ID '{rxn_id}' from medium definition not found in model. Skipping."
                )
                continue

            rxn = self.reactions.get_by_id(rxn_id)
            if not rxn.is_exchange:
                logger.warning(
                    f"Reaction ID '{rxn_id}' from medium definition is not an exchange reaction. Skipping."
                )
                continue

            lb, ub = bounds
            if not (isinstance(lb, (int, float)) and isinstance(ub, (int, float))):
                logger.warning(
                    f"Invalid bounds ({lb}, {ub}) for reaction {rxn.id} in medium definition. Skipping."
                )
                continue
            if lb > ub:  # Keep user's explicit choice, but warn
                logger.warning(
                    f"In medium_definition for {rxn.id}: lower_bound ({lb}) > upper_bound ({ub}). Applying as specified, but please verify."
                )

            if rxn.lower_bound != lb or rxn.upper_bound != ub:
                rxn.lower_bound = lb
                rxn.upper_bound = ub
                changed_bounds_count += 1
                logger.debug(f"Applied medium bounds to {rxn.id}: [{lb:.4g}, {ub:.4g}]")

        # Determine if and how to handle unspecified exchanges
        # Initialize unspecified_lb and unspecified_ub to ensure they are defined before use
        unspecified_lb: float | None = None
        unspecified_ub: float | None = None
        apply_to_unspecified = False

        if exclusive:
            apply_to_unspecified = True
            if default_unspecified_bounds is not None:
                unspecified_lb, unspecified_ub = default_unspecified_bounds
            else:
                # If exclusive and no default specified, close them by default
                unspecified_lb, unspecified_ub = 0.0, 0.0
                logger.debug(
                    "`exclusive=True` and `default_unspecified_bounds` is None. Defaulting unspecified exchanges to [0.0, 0.0]."
                )
        elif (
            default_unspecified_bounds is not None
        ):  # Not exclusive, but a default is given for others
            apply_to_unspecified = True
            unspecified_lb, unspecified_ub = default_unspecified_bounds

        # Now, if we need to apply to unspecified, unspecified_lb and _ub are guaranteed to be set.
        if apply_to_unspecified:
            assert unspecified_lb is not None and unspecified_ub is not None, (
                "Logic error: unspecified bounds should be set if apply_to_unspecified is True"
            )

            modified_unspecified_count = 0
            for rxn_model in boundary_exchanges:
                if rxn_model.id not in medium_definition:
                    if (
                        rxn_model.lower_bound != unspecified_lb
                        or rxn_model.upper_bound != unspecified_ub
                    ):
                        rxn_model.lower_bound = unspecified_lb
                        rxn_model.upper_bound = unspecified_ub
                        changed_bounds_count += 1
                        modified_unspecified_count += 1
                        logger.debug(
                            f"Set unspecified exchange {rxn_model.id} to default: [{unspecified_lb:.4g}, {unspecified_ub:.4g}]"
                        )
            if modified_unspecified_count > 0:
                logger.info(
                    f"Set {modified_unspecified_count} unspecified exchange reactions to default bounds: [{unspecified_lb:.4g}, {unspecified_ub:.4g}]"
                )
            skipped = [
                r.id for r in internal_boundaries if r.id not in medium_definition
            ]
            if skipped:
                logger.info(
                    f"Left {len(skipped)} intracellular sink/demand reactions at "
                    f"their shipped bounds (not part of the medium): "
                    f"{', '.join(sorted(skipped)[:5])}"
                    f"{' ...' if len(skipped) > 5 else ''}"
                )

        if changed_bounds_count > 0:
            self._solver_problem_dirty = True
            logger.info(
                f"Applied medium to model '{self.id}': {changed_bounds_count} total exchange reaction bounds changed."
            )
        else:
            logger.info(
                f"No exchange reaction bounds were changed by applying the medium to model '{self.id}'."
            )
        return changed_bounds_count
