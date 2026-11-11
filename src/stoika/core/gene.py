"""
Defines the StoikaGene class for stoika.
"""

import copy
import logging
from typing import Any

from .reaction import StoikaReaction

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


class StoikaGene:
    """
    Represents a gene in the stoika model.

    Primarily a data container. Functional status or relation to reactions
    (GPRs) will be handled at the Reaction or Model level.
    """

    _id: str

    def __init__(
        self: "StoikaGene",
        id_: str,
        name: str | None = None,
        annotation: dict[str, Any] | None = None,
        notes: dict[str, Any] | None = None,
        **kwargs: Any,
    ):
        """
        :param id_: The gene identifier (string, required).
        :param name: A human-readable name for the gene (string, optional).
        :param annotation: A dictionary of annotations (optional).
        :param notes: A dictionary for notes (optional).
        :param kwargs: Additional keyword arguments are stored.
        """
        if not id_ or not isinstance(id_, str):
            msg = "Gene ID must be a non-empty string."
            raise ValueError(msg)

        self._id: str = id_
        self.name: str = name if name is not None else ""
        self.annotation: dict[str, Any] = annotation if annotation is not None else {}
        self.notes: dict[str, Any] = notes if notes is not None else {}
        self._unprocessed_attributes: dict[str, Any] = kwargs
        self._reactions: set[StoikaReaction] = set()

    @property
    def id(self: "StoikaGene") -> str:
        """The identifier of the gene."""
        return self._id

    @property
    def reactions(
        self: "StoikaGene",
    ) -> set[StoikaReaction]:  # Type hint uses the imported class
        """Set of reactions associated with this gene."""
        return self._reactions

    def __repr__(self: "StoikaGene") -> str:
        return f"<StoikaGene {self.id} at {id(self)}>"

    def __str__(self: "StoikaGene") -> str:
        return self.id

    def __eq__(self: "StoikaGene", other: object) -> bool:
        if not isinstance(other, StoikaGene):
            return False
        return self._id == other._id

    def __hash__(self: "StoikaGene") -> int:
        return hash(self._id)

    def copy(self: "StoikaGene") -> "StoikaGene":
        """Return a deep copy of the gene."""
        return self.__class__(
            id_=self.id,
            name=self.name,
            annotation=copy.deepcopy(self.annotation) if self.annotation else {},
            notes=copy.deepcopy(self.notes) if self.notes else {},
            **(
                copy.deepcopy(self._unprocessed_attributes)
                if self._unprocessed_attributes
                else {}
            ),
        )
        # _reactions are relationships managed by the model and are not deep copied
        # here.
        # The new gene copy starts with an empty set of reactions.

    def _add_reaction(self: "StoikaGene", reaction: "StoikaReaction") -> None:
        """Associate a reaction with this gene. Called by the model."""
        if not isinstance(reaction, StoikaReaction):
            msg = f"Can only associate StoikaReaction objects,\
                got {type(reaction).__name__}"
            raise TypeError(msg)

        # Add to gene's reaction set
        self._reactions.add(reaction)

        # Make sure the reaction also links back to this gene
        if self not in reaction._genes:
            reaction._add_gene(self)

    def _remove_reaction(self: "StoikaGene", reaction: "StoikaReaction") -> None:
        """Disassociate a reaction from this gene. Called by the model."""
        # Remove from gene's reaction set
        self._reactions.discard(reaction)

        # Make sure the reaction also removes its link to this gene
        if self in reaction._genes:
            reaction._remove_gene(self)
