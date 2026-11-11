# src/stoika/optim/objective.py
"""Defines solver-agnostic objective structures."""

from dataclasses import dataclass, field
from typing import Literal  # pylint: disable=unused-import # For Dict type hint

ObjectiveDirection = Literal["min", "max"]


@dataclass
class OptimizationObjective:
    """
    Represents the definition of an optimization objective.
    Solver-agnostic.

    Attributes
    ----------
    expression : dict[str, float]
        Linear part of the objective: ``{variable_name: coefficient}``.
        Always permitted.
    quadratic_expression : dict[tuple[str, str], float]
        Quadratic part of the objective: ``{(var_i, var_j): q_ij}``.
        Default empty (purely linear objective). When non-empty the
        objective is ``c · x + x^T Q x`` where the upper-triangular
        ``Q`` is encoded as the dict's values. For symmetric off-diagonal
        terms set ``(var_i, var_j)`` once with the full coefficient — the
        Gurobi adapter handles symmetrisation. Solvers that don't
        support quadratic objectives raise ``SolverError`` when this is
        non-empty. Added Worker 19 (2026-05-19) to support L2 tiebreak
        in ``compute_stoichiometric_lump`` (Stage 2 lumped-stoichiometry
        LP).
    """

    expression: dict[str, float] = field(default_factory=dict)
    quadratic_expression: dict[tuple[str, str], float] = field(default_factory=dict)
    direction: ObjectiveDirection = field(default="max")
    name: str = field(default="objective")  # Optional name for the objective

    def __post_init__(self: "OptimizationObjective") -> None:
        if not isinstance(self.expression, dict):
            msg = "Objective expression must be a dictionary."
            raise TypeError(msg)
        for var_name, coeff in self.expression.items():
            if not isinstance(var_name, str):
                msg = "Variable names in objective expression must be strings."
                raise TypeError(msg)
            if not isinstance(coeff, int | float):
                msg = (
                    f"Coefficient for variable '{var_name}' in objective "
                    f"must be numeric."
                )
                raise TypeError(msg)
        if not isinstance(self.quadratic_expression, dict):
            msg = "Objective quadratic_expression must be a dictionary."
            raise TypeError(msg)
        for key, coeff in self.quadratic_expression.items():
            if not (isinstance(key, tuple) and len(key) == 2
                    and all(isinstance(k, str) for k in key)):
                msg = (
                    "Keys of quadratic_expression must be (str, str) tuples; "
                    f"got {key!r}."
                )
                raise TypeError(msg)
            if not isinstance(coeff, int | float):
                msg = (
                    f"Coefficient for quadratic term {key!r} must be numeric."
                )
                raise TypeError(msg)
        if self.direction not in ["min", "max"]:
            msg = "Objective direction must be 'min' or 'max'."
            raise ValueError(msg)
        if not isinstance(self.name, str):
            msg = "Objective name must be a string."
            raise TypeError(msg)

    def copy(self) -> "OptimizationObjective":
        """
        Creates a copy of the optimization objective.

        :return: A new OptimizationObjective instance.
        """
        # The expression dictionary is a mutable object, so we must
        # explicitly create a copy of it.
        return OptimizationObjective(
            expression=self.expression.copy(),
            quadratic_expression=self.quadratic_expression.copy(),
            direction=self.direction,
            name=self.name,
        )

    @property
    def is_quadratic(self) -> bool:
        """True iff the objective has any quadratic terms."""
        return bool(self.quadratic_expression)
