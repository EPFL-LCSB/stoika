"""
Defines the StoikaMetabolite class for stoika.
"""

from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from stoika.core.reaction import StoikaReaction
import copy
import logging

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


class StoikaMetabolite:
    """
    Represents a metabolite in the stoika model.

    This class is primarily a data container for metabolite properties.
    It does not interact directly with optimization solvers.
    Thermodynamic properties will be handled by a wrapper or in ThermoModel.
    """

    _id: str

    def __init__(
        self: "StoikaMetabolite",
        id_: str,
        name: str | None = None,
        formula: str | None = None,
        charge: (
            float | None
        ) = None,  # Changed from int to float to align with cobrapy & thermo
        compartment: str | None = None,
        annotation: dict[str, Any] | None = None,
        notes: dict[str, Any] | None = None,
        **kwargs: Any,  # For additional, unprocessed attributes from SBML/cobrapy
    ):
        """
        :param id_: The metabolite identifier (string, required).
        :param name: A human-readable name for the metabolite (string, optional).
        :param formula: The chemical formula (string, optional).
        :param charge: The charge of the metabolite (float, optional).
        :param compartment: The identifier of the compartment where the metabo \
            lite resides (string, optional).
        :param annotation: A dictionary of annotations (optional).
        :param notes: A dictionary for notes (optional).
        :param kwargs: Additional keyword arguments are stored in
            `_unprocessed_sbml_attributes`.
        """
        if not id_ or not isinstance(id_, str):
            msg = "Metabolite ID must be a non-empty string."
            raise ValueError(msg)

        self._id: str = id_
        self.name: str = name if name is not None else ""
        self.formula: str | None = formula
        self._charge: float | None = charge  # Store as float
        self.compartment: str | None = compartment
        self.annotation: dict[str, Any] = annotation if annotation is not None else {}
        self.notes: dict[str, Any] = notes if notes is not None else {}
        self._unprocessed_attributes: dict[str, Any] = kwargs
        self.thermo: dict[str, Any] = {}

    @property
    def id(self: "StoikaMetabolite") -> str:
        """The identifier of the metabolite."""
        return self._id

    # It's good practice to prevent direct setting of ID after instantiation
    # if it's meant to be immutable for the object's lifetime.
    # @id.setter
    # def id(self, value: str) -> None:
    #     raise AttributeError("Metabolite ID cannot be changed after instantiation.")

    @property
    def charge(self: "StoikaMetabolite") -> float | None:
        """The charge of the metabolite."""
        return self._charge

    @charge.setter
    def charge(self: "StoikaMetabolite", value: float | None) -> None:
        if value is not None and not isinstance(value, int | float):
            try:
                value = float(value)
            except (ValueError, TypeError) as e:
                msg = (
                    f"Charge for metabolite '{self.id}' must be a number or None, "
                    f"not {type(value).__name__}."
                )
                raise TypeError(msg) from e
        self._charge = value

    def __repr__(self: "StoikaMetabolite") -> str:
        return f"<StoikaMetabolite {self.id} at {id(self)}>"

    def __str__(self: "StoikaMetabolite") -> str:
        return self.id

    def __eq__(self: "StoikaMetabolite", other: object) -> bool:
        if not isinstance(other, StoikaMetabolite):
            return False
        return self._id == other._id

    def __hash__(self: "StoikaMetabolite") -> int:
        return hash(self._id)

    def copy(self: "StoikaMetabolite") -> "StoikaMetabolite":
        """Return a deep copy of the metabolite."""
        new_met = self.__class__(  # Use self.__class__ to support inheritance
            id_=self.id,
            name=self.name,
            formula=self.formula,
            charge=self.charge,
            compartment=self.compartment,
            # Use deepcopy for mutable dictionary attributes
            annotation=copy.deepcopy(self.annotation) if self.annotation else {},
            notes=copy.deepcopy(self.notes) if self.notes else {},
            **(
                copy.deepcopy(self._unprocessed_attributes)
                if self._unprocessed_attributes
                else {}
            ),
        )
        new_met.thermo = copy.deepcopy(self.thermo)  # Deepcopy thermo dict too
        return new_met

    # Add this method to the StoikaMetabolite class
    def _remove_reaction(
        self: "StoikaMetabolite", reaction: "StoikaReaction"
    ) -> None:
        """
        Remove a reaction association from this metabolite.
        This is called by the model when a reaction is removed.
        """
        # Since metabolites don't currently store reactions directly,
        # this is just a placeholder method to provide the expected interface.
        # If metabolites did store reactions, we would remove the reaction here.
        pass

    # Placeholder for future methods, e.g., related to elements
    # def elements(self) -> Dict[str, int]:
    #     """Return the elemental composition of the metabolite."""
    #     if not self.formula:
    #         return {}
    #     # Add formula parsing logic here (e.g., from cobrapy.core.formula.Formula)
    #     # For now, this is a placeholder
    #     logger.warning(f"elements() not yet implemented for {self.id}")
    #     return {}
