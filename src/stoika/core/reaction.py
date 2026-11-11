# src/stoika/core/reaction.py
"""
Defines the StoikaReaction class for stoika.
"""

from contextlib import contextmanager
import copy
from dataclasses import dataclass
import logging
from typing import (
    TYPE_CHECKING,
    Any,
    Iterator,
    Optional,
)

# Import StoikaMetabolite directly for runtime checks
from .metabolite import StoikaMetabolite

if TYPE_CHECKING:
    from .base_metabolic_model import BaseMetabolicModel
    from .gene import StoikaGene

# Import EPSILON from where it's defined
from stoika.utils.exceptions import ModelError
from stoika.utils.numerics import EPSILON

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())

REACTION_INF_BOUND = 1e18


@dataclass(frozen=True)
class BoundCoercion:
    """One occasion on which setting a bound dragged the opposite bound with it.

    ``pinned`` is the case that matters: the two bounds ended up equal, so the
    reaction is no longer merely constrained, it is fixed at a single flux. A
    clamp of ``[-1000, -500]`` to a +/-100 window produces ``[-100, -100]`` --
    a forced flux of exactly -100, not a wide box.
    """

    reaction_id: str
    which: str  # "lower_bound", "upper_bound" or "bounds"
    requested: float
    previous_lb: float
    previous_ub: float
    resulting_lb: float
    resulting_ub: float

    @property
    def pinned(self) -> bool:
        return abs(self.resulting_ub - self.resulting_lb) <= EPSILON

    @property
    def forced_nonzero(self) -> bool:
        return self.pinned and abs(self.resulting_lb) > EPSILON


# Active recorder, or None when nobody is collecting. Kept off by default so
# long runs do not accumulate records nobody reads.
_BOUND_COERCION_SINK: Optional[list[BoundCoercion]] = None


def _record_bound_coercion(record: BoundCoercion) -> None:
    if _BOUND_COERCION_SINK is not None:
        _BOUND_COERCION_SINK.append(record)


@contextmanager
def collect_bound_coercions() -> Iterator[list[BoundCoercion]]:
    """Collect every bound coercion performed inside the block.

    The bound setters repair an inverted box by dragging the opposite bound.
    That repair is legitimate -- ``lb > ub`` is not a solvable box -- but it
    is a change the caller did not ask for, and when the two bounds meet, the
    reaction is pinned to a forced flux. Callers that mutate bounds in bulk
    (``clamp_loaded_bounds``, medium application, perturbation overrides)
    should wrap the mutation so the collateral changes appear in their own
    statistics rather than only in the log:

    >>> from stoika.core.reaction import collect_bound_coercions
    >>> with collect_bound_coercions() as coercions:
    ...     stats = clamp_loaded_bounds(model)          # doctest: +SKIP
    >>> pinned = [c for c in coercions if c.forced_nonzero]  # doctest: +SKIP

    Re-entrant blocks share one sink; the inner block sees the outer one's
    records too, which is the conservative reading for an audit.
    """
    global _BOUND_COERCION_SINK
    previous = _BOUND_COERCION_SINK
    sink: list[BoundCoercion] = [] if previous is None else previous
    _BOUND_COERCION_SINK = sink
    try:
        yield sink
    finally:
        _BOUND_COERCION_SINK = previous


class StoikaReaction:
    """
    Represents a biochemical reaction in the stoika model.

    This class holds stoichiometric information, bounds, GPR rules,
    and will be the basis for constructing flux variables and constraints.
    """

    _id: str

    def __init__(
        self: "StoikaReaction",
        id_: str,
        name: str | None = None,
        subsystem: str | None = None,
        lower_bound: float = -REACTION_INF_BOUND,
        upper_bound: float = REACTION_INF_BOUND,
        gene_reaction_rule: str | None = None,
        annotation: dict[str, Any] | None = None,
        notes: dict[str, Any] | None = None,
        **kwargs: Any,
    ):
        if not id_ or not isinstance(id_, str):
            msg = "Reaction ID must be a non-empty string."
            raise ValueError(msg)

        self._id: str = id_
        self.name: str = name if name is not None else ""
        self.subsystem: str | None = subsystem

        # Initialize bounds carefully, ensuring consistency
        try:
            _lb = float(lower_bound)
            _ub = float(upper_bound)
        except (ValueError, TypeError) as e:
            raise TypeError(f"Bounds for reaction '{id_}' must be numeric.") from e

        if _lb > _ub:
            logger.warning(
                f"Initial lower bound ({_lb}) for reaction '{id_}' is greater than "
                f"its upper bound ({_ub}). Swapping them to maintain consistency."
            )
            _lb, _ub = _ub, _lb

        self._lower_bound: float = _lb
        self._upper_bound: float = _ub

        self.gene_reaction_rule: str | None = gene_reaction_rule
        self.annotation: dict[str, Any] = annotation if annotation is not None else {}
        self.notes: dict[str, Any] = notes if notes is not None else {}
        self._unprocessed_attributes: dict[str, Any] = kwargs
        self._metabolites: dict[StoikaMetabolite, float] = {}
        self._genes: set[StoikaGene] = set()
        self._model: BaseMetabolicModel | None = None
        self.thermo: dict[str, Any] = {}
        self._flux: float | None = None

        # Derived variable names
        self.forward_variable_name: str = f"F_{self.id}"
        self.reverse_variable_name: str = f"R_{self.id}"
        self.forward_use_variable_name: str = f"FU_{self.id}"
        self.backward_use_variable_name: str = f"BU_{self.id}"
        self.not_use_variable_name: str = f"NU_{self.id}"

    @property
    def id(self: "StoikaReaction") -> str:
        return self._id

    @id.setter
    def id(self: "StoikaReaction", value: str) -> None:
        """
        Set the reaction ID.
        Updates the internal ID, derived variable names, and attempts to update the model index if attached.
        """
        if self._id == value:
            return
        if not value or not isinstance(value, str):
            raise ValueError("Reaction ID must be a non-empty string.")

        # If attached to a model, verify uniqueness before proceeding
        if self._model and value in self._model.reactions:
            raise ValueError(
                f"The reaction ID '{value}' already exists in the model '{self._model.id}'."
            )

        old_id = self._id
        self._id = value

        # Update variable names derived from ID to maintain consistency
        self.forward_variable_name = f"F_{self.id}"
        self.reverse_variable_name = f"R_{self.id}"
        self.forward_use_variable_name = f"FU_{self.id}"
        self.backward_use_variable_name = f"BU_{self.id}"
        self.not_use_variable_name = f"NU_{self.id}"

        # Attempt to update the model's index to reflect the change
        if self._model:
            reactions_container = self._model.reactions

            # 1. Try standard 'rename' method (Preferred, used by cobra.DictList)
            if hasattr(reactions_container, "rename"):
                try:
                    reactions_container.rename(old_id, value)
                except Exception as e:
                    logger.warning(
                        f"Could not update model index for reaction rename from '{old_id}' to '{value}': {e}"
                    )

            # 2. Try updating internal '_dict' (Common implementation detail for ObjectLists)
            elif hasattr(reactions_container, "_dict") and isinstance(
                reactions_container._dict, dict
            ):
                if old_id in reactions_container._dict:
                    reactions_container._dict[value] = reactions_container._dict.pop(
                        old_id
                    )

            # 3. Fallback: If the container itself behaves like a dictionary
            elif isinstance(reactions_container, dict):
                if old_id in reactions_container:
                    reactions_container[value] = reactions_container.pop(old_id)

    @property
    def model(self: "StoikaReaction") -> Optional["BaseMetabolicModel"]:
        return self._model

    @model.setter
    def model(self: "StoikaReaction", value: Optional["BaseMetabolicModel"]) -> None:
        if self._model is not None and self._model is not value and value is not None:
            msg = (
                f"Reaction '{self.id}' is already associated with another model "
                f"('{self._model.id}'). To move, remove from old model first."
            )
            raise AttributeError(msg)
        self._model = value

    @property
    def metabolites(self: "StoikaReaction") -> dict[StoikaMetabolite, float]:
        return self._metabolites.copy()

    @property
    def genes(self: "StoikaReaction") -> set["StoikaGene"]:
        return self._genes

    def _announce_bound_coercion(
        self: "StoikaReaction",
        *,
        which: str,
        requested: float,
        previous_lb: float,
        previous_ub: float,
        resulting_lb: float,
        resulting_ub: float,
    ) -> None:
        """Log and record a bound change that dragged the opposite bound.

        Setting one bound past the other leaves an inverted box, which is not
        solvable, so the setter moves the opposite bound too. That second
        move is collateral: the caller asked for one bound and got two. When
        the two meet at a non-zero value the reaction is *pinned* to a forced
        flux, which is a much stronger statement than the caller made.
        """
        record = BoundCoercion(
            reaction_id=self.id,
            which=which,
            requested=requested,
            previous_lb=previous_lb,
            previous_ub=previous_ub,
            resulting_lb=resulting_lb,
            resulting_ub=resulting_ub,
        )
        _record_bound_coercion(record)

        head = (
            f"Reaction '{self.id}': setting {which} to {requested:.6g} inverted the box "
            f"[{previous_lb:.6g}, {previous_ub:.6g}], so the opposite bound was dragged "
            f"with it. Resulting bounds: [{resulting_lb:.6g}, {resulting_ub:.6g}]."
        )
        if record.forced_nonzero:
            logger.warning(
                "%s The reaction is now PINNED to a forced flux of exactly "
                "%.6g -- it can no longer carry any other value, including "
                "zero. If this came from a bulk clamp, the reaction's declared "
                "box lay entirely outside the clamp window and needs an "
                "explicit decision.",
                head,
                resulting_lb,
            )
        elif record.pinned:
            logger.warning("%s The reaction is now pinned to zero flux.", head)
        else:
            logger.warning(head)

    @property
    def lower_bound(self: "StoikaReaction") -> float:
        return self._lower_bound

    @lower_bound.setter
    def lower_bound(self: "StoikaReaction", value: float) -> None:
        try:
            val = float(value)
        except (ValueError, TypeError) as e:
            msg = f"Lower bound for reaction '{self.id}' must be a number, not {type(value).__name__}."
            raise TypeError(msg) from e

        # Use a small tolerance for comparison to avoid floating point issues
        if val > self._upper_bound + EPSILON:
            previous_lb, previous_ub = self._lower_bound, self._upper_bound
            self._upper_bound = val  # This ensures lb <= ub
            self._announce_bound_coercion(
                which="lower_bound",
                requested=val,
                previous_lb=previous_lb,
                previous_ub=previous_ub,
                resulting_lb=val,
                resulting_ub=val,
            )

        self._lower_bound = val
        if self._model:
            self._model._notify_reaction_bound_change(self)

    @property
    def upper_bound(self: "StoikaReaction") -> float:
        return self._upper_bound

    @upper_bound.setter
    def upper_bound(self: "StoikaReaction", value: float) -> None:
        try:
            val = float(value)
        except (ValueError, TypeError) as e:
            msg = f"Upper bound for reaction '{self.id}' must be a number, not {type(value).__name__}."
            raise TypeError(msg) from e

        if val < self._lower_bound - EPSILON:
            previous_lb, previous_ub = self._lower_bound, self._upper_bound
            self._lower_bound = val  # This ensures lb <= ub
            self._announce_bound_coercion(
                which="upper_bound",
                requested=val,
                previous_lb=previous_lb,
                previous_ub=previous_ub,
                resulting_lb=val,
                resulting_ub=val,
            )

        self._upper_bound = val
        if self._model:
            self._model._notify_reaction_bound_change(self)

    # --- NEW bounds property ---
    @property
    def bounds(self: "StoikaReaction") -> tuple[float, float]:
        """
        Get or set the lower and upper flux bounds of the reaction simultaneously.
        Returns a tuple (lower_bound, upper_bound).
        When setting, expects a tuple (new_lower_bound, new_upper_bound).
        """
        return (self._lower_bound, self._upper_bound)

    @bounds.setter
    def bounds(self: "StoikaReaction", value: tuple[float, float]) -> None:
        if not isinstance(value, tuple) or len(value) != 2:
            raise TypeError(
                f"Bounds for reaction '{self.id}' must be a tuple of (lower_bound, upper_bound)."
            )

        try:
            new_lb = float(value[0])
            new_ub = float(value[1])
        except (ValueError, TypeError) as e:
            raise TypeError(
                f"Both lower and upper bounds for reaction '{self.id}' must be numeric."
            ) from e

        if new_lb > new_ub + EPSILON:
            logger.warning(
                f"Setting bounds for reaction '{self.id}': lower_bound ({new_lb:.4g}) > upper_bound ({new_ub:.4g}). "
                f"Swapping to maintain consistency: lb={new_ub:.4g}, ub={new_lb:.4g}."
            )
            final_lb, final_ub = min(new_lb, new_ub), max(new_lb, new_ub)
            # Recorded as well as logged so a bulk caller can count it. The
            # repair here is a swap of the *requested* pair, not a drag of an
            # existing bound, but it is the same class of unrequested change.
            _record_bound_coercion(
                BoundCoercion(
                    reaction_id=self.id,
                    which="bounds",
                    requested=new_lb,
                    previous_lb=self._lower_bound,
                    previous_ub=self._upper_bound,
                    resulting_lb=final_lb,
                    resulting_ub=final_ub,
                )
            )
            if new_lb > new_ub:
                logger.info(
                    f"Corrected bounds for reaction '{self.id}' to ensure lb <= ub: new_lb={final_lb:.4g}, new_ub={final_ub:.4g}"
                )
        else:
            final_lb, final_ub = new_lb, new_ub

        if final_lb > self._upper_bound + EPSILON:
            self.upper_bound = final_ub
            self.lower_bound = final_lb
        elif final_ub < self._lower_bound - EPSILON:
            self.lower_bound = final_lb
            self.upper_bound = final_ub
        else:
            self.lower_bound = final_lb
            self.upper_bound = final_ub

    # --- End of NEW bounds property ---

    @property
    def flux(self: "StoikaReaction") -> float | None:
        return self._flux

    @flux.setter
    def flux(self: "StoikaReaction", value: float | None) -> None:
        if value is not None:
            try:
                self._flux = float(value)
            except (ValueError, TypeError):
                logger.warning(
                    f"Could not set flux for {self.id}' to non-numeric value '{value}'. Setting to None."
                )
                self._flux = None
        else:
            self._flux = None

    @property
    def reversibility(self: "StoikaReaction") -> bool:
        return self._lower_bound < -EPSILON and self._upper_bound > EPSILON

    @property
    def is_exchange(self: "StoikaReaction") -> bool:
        return len(self._metabolites) == 1

    @property
    def is_transport(self: "StoikaReaction") -> bool:
        """
        True iff any chemical-identity signature appears on both sides of
        this reaction in distinct compartments.

        Uses the same three-tier identity fallback as
        ``stoika.thermo.transport.find_transported_mets`` so that
        BiGG- and SEED-annotated models behave identically.
        """
        # Local import to avoid a circular dependency at module-import time.
        from stoika.thermo.transport import find_transported_mets

        return bool(find_transported_mets(self))

    @property
    def reaction_string(self: "StoikaReaction") -> str:
        return self.build_reaction_string(use_metabolite_names=False)

    def add_metabolites(
        self: "StoikaReaction",
        metabolites_to_add: dict[StoikaMetabolite, float],
        *,
        combine: bool = True,
    ) -> None:
        for met_passed_in, stoich in metabolites_to_add.items():
            self._add_single_metabolite(met_passed_in, stoich, combine=combine)
        if self._model:
            self._model._notify_reaction_stoichiometry_change(self)

    def _add_single_metabolite(
        self: "StoikaReaction",
        met_passed_in: StoikaMetabolite,
        stoich: float,
        *,
        combine: bool = True,
    ) -> None:
        if not isinstance(met_passed_in, StoikaMetabolite):
            msg = f"Keys in metabolites_to_add must be StoikaMetabolite objects, not {type(met_passed_in).__name__}."
            raise TypeError(msg)
        if not isinstance(stoich, (int, float)):
            msg = f"Stoichiometric coefficient for {met_passed_in.id} must be a number, not {type(stoich).__name__}."
            raise TypeError(msg)

        met_key_to_use: StoikaMetabolite
        if self._model is not None:
            try:
                met_key_to_use = self._model.metabolites.get_by_id(met_passed_in.id)
            except KeyError as e:
                msg = (
                    f"Metabolite {met_passed_in.id} is not in the model '{self._model.id}' "
                    f"associated with reaction '{self.id}'. Cannot add to stoichiometry."
                )
                raise ModelError(msg) from e
        else:
            met_key_to_use = met_passed_in

        if met_key_to_use in self._metabolites and combine:
            self._metabolites[met_key_to_use] += stoich
        else:
            self._metabolites[met_key_to_use] = stoich

        current_stoich = self._metabolites[met_key_to_use]

        if abs(current_stoich) < EPSILON:
            del self._metabolites[met_key_to_use]
            if hasattr(met_key_to_use, "_remove_reaction"):
                met_key_to_use._remove_reaction(self)
        elif hasattr(met_key_to_use, "_add_reaction"):
            met_key_to_use._add_reaction(self)

    def remove_metabolites(
        self: "StoikaReaction", metabolites_to_remove: list["StoikaMetabolite"]
    ) -> None:
        for met in metabolites_to_remove:
            if met in self._metabolites:
                del self._metabolites[met]
                if self._model and hasattr(met, "_remove_reaction"):
                    met._remove_reaction(self)
            else:
                met_in_reaction = next(
                    (m for m in self._metabolites if m.id == met.id), None
                )
                if met_in_reaction:
                    del self._metabolites[met_in_reaction]
                    if self._model and hasattr(met_in_reaction, "_remove_reaction"):
                        met_in_reaction._remove_reaction(self)
        if self._model:
            self._model._notify_reaction_stoichiometry_change(self)

    def update_gene_reaction_rule(
        self: "StoikaReaction", new_rule: str | None
    ) -> None:
        self.gene_reaction_rule = new_rule
        if self._model:
            self._model._parse_gpr_for_reaction(self)
            self._model._notify_reaction_gpr_change(self)

    def check_mass_balance(self: "StoikaReaction") -> dict[str, float]:
        logger.warning(f"check_mass_balance() not yet fully implemented for {self.id}")
        return {}

    def __repr__(self: "StoikaReaction") -> str:
        return f"<StoikaReaction {self.id} at {hex(id(self))}>"

    def __str__(self: "StoikaReaction") -> str:
        return f"{self.id}: {self.reaction_string}"

    def __eq__(self: "StoikaReaction", other: object) -> bool:
        if not isinstance(other, StoikaReaction):
            return False
        return self._id == other._id

    def __hash__(self: "StoikaReaction") -> int:
        return hash(self._id)

    def copy(self: "StoikaReaction") -> "StoikaReaction":
        new_reaction = self.__class__(
            id_=self.id,
            name=self.name,
            subsystem=self.subsystem,
            lower_bound=self.lower_bound,
            upper_bound=self.upper_bound,
            gene_reaction_rule=self.gene_reaction_rule,
            annotation=copy.deepcopy(self.annotation) if self.annotation else {},
            notes=copy.deepcopy(self.notes) if self.notes else {},
            **(
                copy.deepcopy(self._unprocessed_attributes)
                if self._unprocessed_attributes
                else {}
            ),
        )
        new_reaction.thermo = copy.deepcopy(self.thermo)
        new_reaction._flux = self._flux
        new_reaction._metabolites = {
            met_obj: coeff for met_obj, coeff in self._metabolites.items()
        }

        return new_reaction

    def _add_gene(self: "StoikaReaction", gene: "StoikaGene") -> None:
        self._genes.add(gene)
        if self not in gene.reactions:
            gene._add_reaction(self)

    def _remove_gene(self: "StoikaReaction", gene: "StoikaGene") -> None:
        self._genes.discard(gene)
        if self in gene.reactions:
            gene._remove_reaction(self)

    def build_reaction_string(
        self: "StoikaReaction", use_metabolite_names: bool = False
    ) -> str:
        if not self._metabolites:
            return "Empty reaction"
        # Pairs of (sort_key, rendered_string) so we sort by metabolite ID
        # (or name when use_metabolite_names=True) instead of by the rendered
        # string with leading coefficient — otherwise "2 b_c" sorts before
        # "a_c" because '2' < 'a' in ASCII.
        reactants: list[tuple[str, str]] = []
        products: list[tuple[str, str]] = []

        def get_met_label(met):
            if use_metabolite_names and met.name:
                return met.name
            return met.id

        for met, stoich in self._metabolites.items():
            label = get_met_label(met)
            if stoich < 0:
                coeff_str = f"{-stoich} " if abs(stoich - (-1.0)) > EPSILON else ""
                reactants.append((label, f"{coeff_str}{label}".strip()))
            elif stoich > 0:
                coeff_str = f"{stoich} " if abs(stoich - 1.0) > EPSILON else ""
                products.append((label, f"{coeff_str}{label}".strip()))
        reactant_str = (
            " + ".join(s for _, s in sorted(reactants, key=lambda p: p[0]))
            if reactants
            else "EMPTY"
        )
        product_str = (
            " + ".join(s for _, s in sorted(products, key=lambda p: p[0]))
            if products
            else "EMPTY"
        )

        # Determine arrow based on current bounds
        lb, ub = self.lower_bound, self.upper_bound
        if lb < -EPSILON and ub > EPSILON:
            arrow = "<=>"
        elif ub > EPSILON and lb >= -EPSILON:
            arrow = "-->"
        elif lb < -EPSILON and ub <= EPSILON:
            arrow = "<--"
        else:
            arrow = "---"

        if arrow == "<--":
            return f"{product_str} --> {reactant_str}"
        return f"{reactant_str} {arrow} {product_str}"
