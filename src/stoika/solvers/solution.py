# src/stoika/solvers/solution.py
"""Defines the Solution dataclass for optimization results."""

from dataclasses import dataclass, field
from typing import Any


@dataclass
class Solution:
    """
    Represents the solution of an optimization problem.
    Includes status, objective value, primals (variable values),
    duals (shadow prices), reduced costs, and diagnostic information.
    """

    status: str  # e.g., 'optimal', 'infeasible', 'unbounded', 'error'

    objective_value: float | None = field(default=None)

    # Variable primals (fluxes for FBA/TFA)
    primals: dict[str, float] = field(default_factory=dict)

    # Constraint duals (shadow prices in econ terms)
    duals: dict[str, float] = field(default_factory=dict)

    # Variable reduced costs
    reduced_costs: dict[str, float] = field(default_factory=dict)

    # Execution time in seconds
    solve_time: float | None = field(default=None)

    # Best dual bound (MILP only).
    # For maximisation: tightest known upper bound on the true optimum.
    # For minimisation: tightest known lower bound on the true optimum.
    # On `status="optimal"`, equals `objective_value`. On non-optimal
    # exits ("time_limit", "objective_limit", "suboptimal"), this is the
    # tightest bound the MILP solver established before stopping — so
    # `abs(best_bound - objective_value) / max(abs(objective_value), 1)`
    # is the relative MIP gap actually achieved at termination. None for
    # LP solves and for paths where the solver doesn't expose a bound.
    # See `GurobiInterface.optimize()` for the ObjBound retrieval logic.
    best_bound: float | None = field(default=None)

    # Diagnostic information (e.g., Irreducible Infeasible Set data)
    iis_info: dict[str, Any] | None = field(default=None, repr=False)

    # Failure metadata to separate model-build issues from solve failures.
    failure_stage: str | None = field(default=None)
    error_message: str | None = field(default=None)
    diagnostics: dict[str, Any] | None = field(default=None, repr=False)

    # Optional: a reference to the solver's internal solution object for
    # advanced inspection
    internal_solution_object: Any = field(default=None, repr=False)

    @property
    def fluxes(self: "Solution") -> dict[str, float]:
        """Alias for primals, used in FBA/TFA context."""
        return self.primals

    @property
    def shadow_prices(self: "Solution") -> dict[str, float]:
        """Alias for duals, used in economics/optimization context."""
        return self.duals
