# src/stoika/optim/constraints.py
"""Defines solver-agnostic constraint structures."""

from dataclasses import dataclass, field
from typing import Literal

# import logging # Not strictly needed here, can be \
# removed if logger.warning is not used

# logger = logging.getLogger(__name__)
# if not logger.hasHandlers():
#     logger.addHandler(logging.NullHandler())


ConstraintSense = Literal["<=", ">=", "=="]


@dataclass
class OptimizationConstraint:
    """
    Represents the definition of an optimization constraint.
    Solver-agnostic.
    expression is a dict of {variable_name: coefficient}.
    lb <= expression <= ub
    """

    name: str
    expression: dict[str, float] = field(default_factory=dict)
    lb: float = field(default=-float("inf"))
    ub: float = field(default=float("inf"))

    def __post_init__(self: "OptimizationConstraint") -> None:
        if not isinstance(self.name, str) or not self.name:
            msg = "Constraint name must be a non-empty string."
            raise ValueError(msg)
        if not isinstance(self.expression, dict):
            msg = "Constraint expression must be a dictionary."
            raise TypeError(msg)
        for var_name, coeff in self.expression.items():
            if not isinstance(var_name, str):
                msg = "Variable names in expression must be strings."
                raise TypeError(msg)
            if not isinstance(coeff, int | float):
                msg = (
                    f"Coefficient for variable '{var_name}' in constraint "
                    f"'{self.name}' must be numeric."
                )
                raise TypeError(msg)
        if not isinstance(self.lb, int | float):
            msg = f"Lower bound for constraint '{self.name}' must be numeric."
            raise TypeError(msg)
        if not isinstance(self.ub, int | float):
            msg = f"Upper bound for constraint '{self.name}' must be numeric."
            raise TypeError(msg)
        # It's okay for lb > ub for infeasible constraints, but usually lb <= ub
        # if self.lb > self.ub:
        #     logger.warning(
        #         f"Lower bound ({self.lb}) is greater than upper bound ({self.ub}) "
        #         f"for constraint '{self.name}'. "
        #         f"This might be intended for infeasibility."
        #     )

    # --- ADD THE NEW COPY METHOD HERE ---
    def copy(self) -> "OptimizationConstraint":
        """
        Creates a copy of the optimization constraint.

        :return: A new OptimizationConstraint instance.
        """
        # Remember to copy the mutable expression dictionary.
        return OptimizationConstraint(
            name=self.name,
            expression=self.expression.copy(),
            lb=self.lb,
            ub=self.ub,
        )


@dataclass
class IndicatorConstraint:
    """
    Solver-agnostic representation of an *indicator* (on/off) constraint.

    Semantics:
        if <binary_variable> == <active_value> then
            sum(coeff * var for var, coeff in expression.items()) <sense> rhs

    Both Gurobi (``Model.addGenConstrIndicator``) and CPLEX
    (``Cplex.indicator_constraints.add`` / ``docplex.Model.add_indicator``) natively
    support this form. Using it lets the solver branch on the indicator or derive
    its own tight Big-M during preprocessing, avoiding the numerically unstable
    hand-chosen Big-M coefficients that would otherwise dominate the constraint
    matrix's dynamic range.

    Attributes:
        name: Solver-unique name for the indicator constraint.
        binary_variable: Name of the 0/1 variable that acts as the switch.
            Must refer to an existing ``OptimizationVariable`` with
            ``type == "binary"`` (or ``integer`` with 0/1 bounds — the solver
            will coerce it to binary anyway).
        active_value: 0 or 1. The binary value that triggers enforcement.
        expression: Linear-expression dict ``{var_name: coefficient}`` defining
            the left-hand side.
        sense: ``"<="``, ``">="``, or ``"=="``.
        rhs: Right-hand side of the linear inequality / equality.

    """

    name: str
    binary_variable: str
    active_value: Literal[0, 1]
    expression: dict[str, float] = field(default_factory=dict)
    sense: ConstraintSense = "<="
    rhs: float = 0.0

    def __post_init__(self: "IndicatorConstraint") -> None:
        if not isinstance(self.name, str) or not self.name:
            msg = "IndicatorConstraint name must be a non-empty string."
            raise ValueError(msg)
        if not isinstance(self.binary_variable, str) or not self.binary_variable:
            msg = (
                f"IndicatorConstraint '{self.name}' requires a non-empty "
                "binary_variable name."
            )
            raise ValueError(msg)
        if self.active_value not in (0, 1):
            msg = (
                f"IndicatorConstraint '{self.name}' active_value must be 0 or 1, "
                f"got {self.active_value!r}."
            )
            raise ValueError(msg)
        if not isinstance(self.expression, dict) or not self.expression:
            msg = (
                f"IndicatorConstraint '{self.name}' expression must be a non-empty "
                "dict of {var_name: coefficient}."
            )
            raise TypeError(msg)
        for var_name, coeff in self.expression.items():
            if not isinstance(var_name, str):
                msg = (
                    f"IndicatorConstraint '{self.name}' expression has non-string "
                    "variable name."
                )
                raise TypeError(msg)
            if not isinstance(coeff, int | float):
                msg = (
                    f"IndicatorConstraint '{self.name}' coefficient for "
                    f"'{var_name}' must be numeric."
                )
                raise TypeError(msg)
        if self.sense not in ("<=", ">=", "=="):
            msg = (
                f"IndicatorConstraint '{self.name}' sense must be one of "
                f"'<=', '>=', '==', got {self.sense!r}."
            )
            raise ValueError(msg)
        if not isinstance(self.rhs, int | float):
            msg = f"IndicatorConstraint '{self.name}' rhs must be numeric."
            raise TypeError(msg)
        self.rhs = float(self.rhs)

    def copy(self) -> "IndicatorConstraint":
        """Creates a copy of the indicator constraint (deep-copies the expression)."""
        return IndicatorConstraint(
            name=self.name,
            binary_variable=self.binary_variable,
            active_value=self.active_value,
            expression=self.expression.copy(),
            sense=self.sense,
            rhs=self.rhs,
        )
