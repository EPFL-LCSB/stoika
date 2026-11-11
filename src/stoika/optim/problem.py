# src/stoika/optim/problem.py
"""Defines the AbstractOptimizationProblem structure."""

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Union, Any, Literal  # Added Optional and Dict
from copy import deepcopy

from .constraints import IndicatorConstraint, OptimizationConstraint
from .objective import OptimizationObjective
from .variables import OptimizationVariable

SOSType = Literal[1, 2]


@dataclass
class SOSConstraint:
    """Represents a Special Ordered Set (SOS) constraint."""

    sos_type: SOSType
    variables: List[str]  # List of variable names in the set
    weights: List[float] = field(default_factory=list)  # Optional weights
    name: Optional[str] = None  # Optional name for the constraint


# Helper container for variables and constraints
class OptimComponentContainer:
    """
    A container for optimization variables or constraints that allows
    list-like iteration, dictionary-like access by name, and
    attribute-like access by name.
    """

    def __init__(self):
        self._list: List[Union[OptimizationVariable, OptimizationConstraint]] = []
        self._dict: Dict[str, Union[OptimizationVariable, OptimizationConstraint]] = {}

    def add(self, item: Union[OptimizationVariable, OptimizationConstraint]):
        if not hasattr(item, "name") or not item.name:
            raise ValueError("Item must have a non-empty 'name' attribute.")
        if item.name in self._dict:
            # Allow re-adding the same object instance, but not a different one with the same name
            if self._dict[item.name] is not item:
                raise ValueError(
                    f"An item with name '{item.name}' but different instance already exists."
                )
            # If it's the exact same object, do nothing if it's already in the list part
            if item in self._list:
                return

        self._list.append(item)
        self._dict[item.name] = item

    def get(
        self, name: str, default: Optional[Any] = None
    ) -> Optional[Union[OptimizationVariable, OptimizationConstraint]]:
        return self._dict.get(name, default)

    def __getitem__(
        self, name_or_index: Union[str, int]
    ) -> Union[OptimizationVariable, OptimizationConstraint]:
        if isinstance(name_or_index, str):
            if name_or_index in self._dict:
                return self._dict[name_or_index]
            raise KeyError(f"No item found with name '{name_or_index}'.")
        elif isinstance(name_or_index, int):
            return self._list[name_or_index]
        raise TypeError("Index must be an int or a name string.")

    def __contains__(
        self, name_or_item: Union[str, OptimizationVariable, OptimizationConstraint]
    ) -> bool:
        if isinstance(name_or_item, str):
            return name_or_item in self._dict
        if hasattr(name_or_item, "name"):
            return (
                name_or_item.name in self._dict
                and self._dict[name_or_item.name] is name_or_item
            )
        return False

    def __iter__(self):
        return iter(self._list)

    def __len__(self):
        return len(self._list)

    def __getattr__(
        self, name: str
    ) -> Union[OptimizationVariable, OptimizationConstraint]:
        # `__getattr__` runs only for names normal lookup did not find.
        #
        # NOTE (2026-09-04): the guard below is essential. During
        # `copy.deepcopy` and during unpickling, Python creates a bare instance
        # and probes it for `__deepcopy__`, `__getstate__`, `__setstate__`,
        # `__reduce_ex__` and friends BEFORE `_dict` exists. The previous
        # implementation went straight to `self._dict`, which re-entered this
        # method looking for `_dict`, which re-entered again -- so every
        # abstract problem was undeepcopyable AND unpicklable with a
        # RecursionError rather than a useful message. That matters beyond
        # convenience: this project parallelises with ProcessPoolExecutor and
        # requires picklable arguments.
        #
        # A component is never named with a leading underscore, so refusing
        # those before any lookup costs nothing and breaks the cycle.
        # Regression: tests/unit/optim/test_problem_copy_and_pickle.py
        if name.startswith("_"):
            raise AttributeError(name)
        try:
            items = object.__getattribute__(self, "_dict")
        except AttributeError:
            raise AttributeError(name) from None
        if name in items:
            return items[name]
        raise AttributeError(
            f"'{self.__class__.__name__}' object has no attribute '{name}', nor an item with that name."
        )

    def __dir__(self):
        # For better autocompletion
        standard_attrs = set(super().__dir__())
        standard_attrs.update(self.__dict__.keys())
        standard_attrs.update(k for k in dir(self.__class__) if not k.startswith("__"))
        item_names = set(self._dict.keys())
        return sorted(standard_attrs.union(item_names))

    def extend(self, items: List[Union[OptimizationVariable, OptimizationConstraint]]):
        for item in items:
            self.add(item)

    def remove(
        self, name_or_item: Union[str, OptimizationVariable, OptimizationConstraint]
    ):
        item_to_remove: Optional[
            Union[OptimizationVariable, OptimizationConstraint]
        ] = None
        name_to_remove: Optional[str] = None

        if isinstance(name_or_item, str):
            name_to_remove = name_or_item
            item_to_remove = self._dict.get(name_to_remove)
            if item_to_remove is None:
                raise KeyError(f"No item with name '{name_to_remove}' to remove.")
        elif hasattr(name_or_item, "name"):
            item_to_remove = name_or_item
            name_to_remove = item_to_remove.name  # type: ignore
            if (
                name_to_remove not in self._dict
                or self._dict[name_to_remove] is not item_to_remove
            ):
                raise KeyError(
                    f"Item '{name_to_remove}' not found or is a different instance."
                )
        else:
            raise TypeError("Can only remove by name (str) or by item instance.")

        if item_to_remove in self._list:
            self._list.remove(item_to_remove)
        if name_to_remove in self._dict:  # type: ignore
            del self._dict[name_to_remove]  # type: ignore


@dataclass
class AbstractOptimizationProblem:
    """
    A solver-agnostic representation of an optimization problem.
    """

    name: str = field(default="opt_problem")
    # Replace simple lists with OptimComponentContainer
    _variables_container: OptimComponentContainer = field(
        default_factory=OptimComponentContainer, init=False, repr=False
    )
    _constraints_container: OptimComponentContainer = field(
        default_factory=OptimComponentContainer, init=False, repr=False
    )
    objective: OptimizationObjective = field(default_factory=OptimizationObjective)

    sos_constraints: List[SOSConstraint] = field(default_factory=list, init=False)
    indicator_constraints: List[IndicatorConstraint] = field(
        default_factory=list, init=False
    )

    # Store the initial lists passed to constructor if any, then populate containers
    # These are only used during __post_init__
    variables_init: Optional[List[OptimizationVariable]] = field(
        default=None, repr=False
    )
    constraints_init: Optional[List[OptimizationConstraint]] = field(
        default=None, repr=False
    )
    indicator_constraints_init: Optional[List[IndicatorConstraint]] = field(
        default=None, repr=False
    )

    def __post_init__(self: "AbstractOptimizationProblem") -> None:
        if not isinstance(self.name, str) or not self.name:
            msg = "Problem name must be a non-empty string."
            raise ValueError(msg)

        # Populate containers from init lists if provided
        if self.variables_init is not None:
            for var in self.variables_init:
                self._variables_container.add(var)
            self.variables_init = None  # Clear it after use

        if self.constraints_init is not None:
            for constr in self.constraints_init:
                self._constraints_container.add(constr)
            self.constraints_init = None  # Clear it after use

        if self.indicator_constraints_init is not None:
            for ind in self.indicator_constraints_init:
                self.indicator_constraints.append(ind)
            self.indicator_constraints_init = None

    @property
    def variables(self) -> OptimComponentContainer:
        return self._variables_container

    @variables.setter
    def variables(self, value: List[OptimizationVariable]):
        # This setter allows replacing the whole list, which will repopulate the container
        self._variables_container = OptimComponentContainer()  # Reset
        if isinstance(value, list):
            for var in value:
                self._variables_container.add(var)
        elif isinstance(value, OptimComponentContainer):
            # If someone tries to assign an OptimComponentContainer directly
            self._variables_container = value
        else:
            raise TypeError(
                "Variables must be a list of OptimizationVariable objects or an OptimComponentContainer."
            )

    @property
    def constraints(self) -> OptimComponentContainer:
        return self._constraints_container

    @constraints.setter
    def constraints(self, value: List[OptimizationConstraint]):
        self._constraints_container = OptimComponentContainer()  # Reset
        if isinstance(value, list):
            for constr in value:
                self._constraints_container.add(constr)
        elif isinstance(value, OptimComponentContainer):
            self._constraints_container = value
        else:
            raise TypeError(
                "Constraints must be a list of OptimizationConstraint objects or an OptimComponentContainer."
            )

    def copy(self) -> "AbstractOptimizationProblem":
        """
        Creates a deep copy of the optimization problem.

        This method ensures that all components of the problem, including
        variables, constraints, and the objective, are duplicated, so that
        modifications to the new problem instance do not affect the original.

        :return: A new AbstractOptimizationProblem instance with copied data.
        """
        # Create a new instance of the problem.
        # We pass the name and deepcopies of the mutable collections to the constructor.
        # The constructor's __post_init__ will handle populating the containers.
        new_problem = self.__class__(
            name=f"{self.name}_copy",
            variables_init=[v.copy() for v in self.variables],
            constraints_init=[c.copy() for c in self.constraints],
            indicator_constraints_init=[i.copy() for i in self.indicator_constraints],
            objective=self.objective.copy(),
        )

        # Don't forget to copy the SOS constraints as well.
        # Use deepcopy here as SOSConstraint is a dataclass without its own copy method.
        new_problem.sos_constraints = deepcopy(self.sos_constraints)

        return new_problem

    # Optional: methods to add/remove single variables/constraints if needed directly on problem
    def add_variable(self, variable: OptimizationVariable):
        self._variables_container.add(variable)

    def add_constraint(self, constraint: OptimizationConstraint):
        self._constraints_container.add(constraint)

    def add_indicator_constraint(self, indicator: IndicatorConstraint) -> None:
        """Add an :class:`IndicatorConstraint` to the problem definition."""
        if not isinstance(indicator, IndicatorConstraint):
            raise TypeError(
                "add_indicator_constraint expects an IndicatorConstraint instance."
            )
        self.indicator_constraints.append(indicator)

    def add_sos_constraint(
        self,
        sos_type: SOSType,
        variables: List[str],
        weights: Optional[List[float]] = None,
        name: Optional[str] = None,
    ):
        """Adds an SOS constraint to the problem definition."""
        if sos_type not in [1, 2]:
            raise ValueError("SOS type must be 1 or 2.")
        if not all(isinstance(v, str) for v in variables):
            raise TypeError("SOS variables must be a list of variable names (strings).")

        # Make a copy of weights if provided
        weights_list = list(weights) if weights is not None else []

        self.sos_constraints.append(
            SOSConstraint(
                sos_type=sos_type,
                variables=variables,
                weights=weights_list,
                name=name,
            )
        )

    def remove_variable(
        self, variable_name_or_instance: Union[str, OptimizationVariable]
    ):
        self._variables_container.remove(variable_name_or_instance)

    def remove_constraint(
        self, constraint_name_or_instance: Union[str, OptimizationConstraint]
    ):
        self._constraints_container.remove(constraint_name_or_instance)
