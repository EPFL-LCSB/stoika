# src/stoika/optim/variables.py
"""Defines solver-agnostic variable structures."""

from dataclasses import dataclass, field
from typing import Literal

from stoika.utils.numerics import EPSILON  # For bound checks

VariableType = Literal["continuous", "binary", "integer"]


@dataclass
class OptimizationVariable:
    """
    Represents the definition of an optimization variable.
    Solver-agnostic.
    """

    name: str
    lb: float = field(default=-float("inf"))
    ub: float = field(default=float("inf"))
    type: VariableType = field(default="continuous")

    def __post_init__(self: "OptimizationVariable") -> None:
        if not isinstance(self.name, str) or not self.name:
            msg = "Variable name must be a non-empty string."
            raise ValueError(msg)
        if not isinstance(self.lb, int | float):
            msg = f"Lower bound for variable '{self.name}' must be numeric."
            raise TypeError(msg)
        if not isinstance(self.ub, int | float):
            msg = f"Upper bound for variable '{self.name}' must be numeric."
            raise TypeError(msg)

        # Convert to float for consistent comparisons
        _lb = float(self.lb)
        _ub = float(self.ub)

        if _lb > _ub + EPSILON:  # Add tolerance for comparison
            msg = (
                f"Lower bound ({_lb}) cannot be greater than upper bound ({_ub}) "
                f"for variable '{self.name}'."
            )
            raise ValueError(msg)

        if self.type not in ["continuous", "binary", "integer"]:
            msg = (
                f"Invalid variable type '{self.type}' for variable '{self.name}'. "
                "Must be 'continuous', 'binary', or 'integer'."
            )
            raise ValueError(msg)

        # Enforce standard bounds for binary variables AFTER other checks
        if self.type == "binary":
            self.lb = 0.0
            self.ub = 1.0
        else:  # For continuous and integer, assign the (potentially float-converted)
            # values
            self.lb = _lb
            self.ub = _ub

    # --- ADD THE NEW COPY METHOD HERE ---
    def copy(self) -> "OptimizationVariable":
        """
        Creates a copy of the optimization variable.

        :return: A new OptimizationVariable instance.
        """
        return OptimizationVariable(
            name=self.name, lb=self.lb, ub=self.ub, type=self.type
        )
