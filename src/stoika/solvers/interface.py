# src/stoika/solvers/interface.py
"""Defines the abstract solver interface for stoika."""

from __future__ import annotations

from abc import ABC, abstractmethod
from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, Literal


from .config import SolverConfig  # Import SolverConfig
from .solution import Solution

# NOTE (2026-09-04): layer-2 types are imported under TYPE_CHECKING, never at
# runtime. `stoika.optim` (layer 2) reaches `stoika.solvers` (layer 3)
# via utils -> analysis, so a runtime import back the other way closed a cycle
# and made `import stoika.optim` fail outright. These names are needed only
# for annotations, so the layer boundary holds at import time too.
# Pinned by tests/unit/architecture/test_layer_import_independence.py.
if TYPE_CHECKING:
    from stoika.optim.problem import AbstractOptimizationProblem


class SolverInterface(ABC):
    """
    Abstract Base Class for solver interfaces.
    Defines the common methods that specific solver wrappers (e.g., Gurobi, CPLEX)
    must implement.
    """

    def __init__(self: "SolverInterface", model_name: str = "stoika_model") -> None:
        self.model_name = model_name
        self._problem_loaded: bool = False
        self._solver_problem: Any = None  # Solver-specific model object

    @abstractmethod
    def build_problem_from_abstract(
        self: "SolverInterface",
        abstract_problem: AbstractOptimizationProblem,
        config: SolverConfig | None = None,
    ) -> None:
        """
        Constructs the solver-specific optimization model from an
        AbstractOptimizationProblem.
        This should populate self._solver_problem and set self._problem_loaded = True.
        """
        pass

    @abstractmethod
    def add_variable(
        self: "SolverInterface",
        name: str,
        lb: float,
        ub: float,
        var_type: str = "continuous",  # 'continuous', 'binary', 'integer'
        *,
        update_problem: bool = True,
    ) -> Any:  # Returns solver-specific variable object
        """Adds a single variable to the solver model."""
        pass

    @abstractmethod
    def add_constraint(
        self: "SolverInterface",
        name: str,
        expression_map: dict[str, float],  # {var_name: coeff}
        lb: float,
        ub: float,
        *,
        update_problem: bool = True,
    ) -> Any:  # Returns solver-specific constraint object
        """Adds a single constraint to the solver model."""
        pass

    @abstractmethod
    def add_sos_constraint(
        self: "SolverInterface",
        name: str,
        sos_type: int,  # 1 or 2
        variable_names: Sequence[str],
        weights: Sequence[float] | None = None,
        *,
        update_problem: bool = True,
    ) -> Any:
        """
        Adds an SOS constraint.

        Args:
            name: A solver-unique SOS name.
            sos_type: 1 (SOS1) or 2 (SOS2).
            variable_names: Ordered variables participating in the SOS.
            weights: Optional ordering weights (same length as variable_names).
                     If None, the solver implementation may use 1..n.

        """
        pass

    @abstractmethod
    def add_indicator_constraint(
        self: "SolverInterface",
        name: str,
        binary_variable: str,
        active_value: Literal[0, 1],
        expression_map: dict[str, float],
        sense: Literal["<=", ">=", "=="],
        rhs: float,
        *,
        update_problem: bool = True,
    ) -> Any:
        """
        Adds a native indicator constraint of the form::

            binary_variable == active_value  =>  sum(coeff * x) <sense> rhs

        Solvers (Gurobi, CPLEX) natively support this without a user-chosen Big-M,
        which is the preferred way to express on/off flux and thermodynamic
        feasibility constraints for MILPs.
        """
        pass

    # add near the other abstract methods
    @abstractmethod
    def remove_constraint(self: "SolverInterface", constraint_name: str) -> None:
        """Removes a single constraint by name from the solver model."""
        pass

    @abstractmethod
    def set_objective(
        self: "SolverInterface",
        expression_map: dict[str, float],  # {var_name: coeff}
        direction: str,  # 'min' or 'max'
        *,
        update_problem: bool = True,
    ) -> None:
        """Sets the objective function for the solver model."""
        pass

    @abstractmethod
    def optimize(self: "SolverInterface") -> Solution:
        """
        Solves the optimization problem.
        Returns a Solution object.
        """
        pass

    @abstractmethod
    def get_variable_primal(
        self: "SolverInterface", variable_name: str
    ) -> float | None:
        """Gets the primal value of a single variable after optimization."""
        pass

    @abstractmethod
    def get_primal_values(self: "SolverInterface") -> dict[str, float]:
        """Gets all variable primal values."""
        pass

    @abstractmethod
    def get_dual_values(self: "SolverInterface") -> dict[str, float]:
        """Gets all constraint dual values (shadow prices)."""
        pass

    @abstractmethod
    def get_reduced_costs(self: "SolverInterface") -> dict[str, float]:
        """Gets all variable reduced costs."""
        pass

    @abstractmethod
    def get_objective_value(self: "SolverInterface") -> float | None:
        """Gets the value of the objective function after optimization."""
        pass

    @abstractmethod
    def get_status(self: "SolverInterface") -> str:
        """Gets the solver status (e.g., 'optimal', 'infeasible')."""
        pass

    @abstractmethod
    def write_to_file(self: "SolverInterface", filepath: str) -> None:
        """Writes the current solver model to a file (e.g., LP, MPS)."""
        pass

    @abstractmethod
    def get_solver_name(self: "SolverInterface") -> str:
        """Returns the name of the solver (e.g., 'gurobi', 'cplex')."""
        pass

    @abstractmethod
    def set_parameter(self: "SolverInterface", param_name: str, value: Any) -> None:
        """Sets a solver-specific parameter."""
        pass

    @abstractmethod
    def get_parameter(self: "SolverInterface", param_name: str) -> Any:
        """Gets a solver-specific parameter."""
        pass

    @abstractmethod
    def clear_problem(self: "SolverInterface") -> None:
        """Clears the current problem from the solver instance."""
        self._problem_loaded = False
        self._solver_problem = None  # Or solver-specific clear method

    @abstractmethod
    def change_variable_bounds(
        self: "SolverInterface",
        variable_name: str,
        lb: float | None = None,  # None means don't change
        ub: float | None = None,  # None means don't change
        *,
        update_problem: bool = True,
    ) -> None:
        """Changes the lower and/or upper bound of an existing variable."""
        pass

    @abstractmethod
    def get_variable_bounds(self, variable_name: str) -> tuple[float, float]:
        """
        Gets the lower and upper bounds of a variable.

        Args:
            variable_name: The name of the variable to query.

        Returns:
            A tuple (lower_bound, upper_bound).

        """
        pass

    @abstractmethod
    def change_constraint_bounds(
        self: "SolverInterface",
        constraint_name: str,
        lb: float | None = None,  # None means don't change
        ub: float | None = None,  # None means don't change
        *,
        update_problem: bool = True,
    ) -> None:
        """Changes the lower and/or upper bound of an existing constraint."""
        pass

    @abstractmethod
    def change_objective_coefficient(
        self: "SolverInterface",
        variable_name: str,
        coefficient: float,
        *,
        update_problem: bool = True,
    ) -> None:
        """Changes the coefficient of a variable in the objective function."""
        pass

    @abstractmethod
    def change_objective_direction(
        self: "SolverInterface", direction: str, *, update_problem: bool = True
    ) -> None:
        """Changes the optimization direction ('min' or 'max')."""
        pass

    @abstractmethod
    def perform_fva_on_reactions(
        self: "SolverInterface",
        reaction_ids: list[str],
        processes: int | None = None,
        **kwargs: Any,
    ) -> dict[str, tuple[float | None, float | None]]:
        """
        Performs Flux Variability Analysis for a list of net reaction flux variables.

        The problem state (including any fraction_of_optimum constraint)
        should already be set in self._solver_problem before calling this.

        Args:
            reaction_ids: List of reaction IDs (which correspond to net flux
                          variable names) to perform FVA on.
            processes: Number of processes to use for parallel FVA.
                       Defaults to os.cpu_count().
            **kwargs: Additional solver-specific FVA options.

        Returns:
            A dictionary mapping reaction IDs to (min_flux, max_flux) tuples.
            Fluxes can be None if optimization for that reaction/direction failed.

        """
        pass

    @abstractmethod
    def sync_from_abstract(self, abstract_problem: AbstractOptimizationProblem) -> None:
        """Fast synchronization without rebuilding the entire model."""
        pass

    # <<< NEW METHODS START HERE >>>

    @abstractmethod
    def get_warm_start(self) -> dict[str, Any]:
        """
        Extracts a warm start basis from the current solver state.
        For MILPs, this should return a dictionary of primal values for variables.
        For LPs, it could return basis information.

        Returns:
            A dictionary containing warm start information, suitable for serialization.

        """
        pass

    @abstractmethod
    def set_warm_start(self, warm_start_basis: dict[str, Any]) -> None:
        """
        Applies a warm start basis to the solver.

        Args:
            warm_start_basis: A dictionary with warm start information, typically
                              from a previous call to get_warm_start().

        """
        pass

    @abstractmethod
    def get_feasibility_tolerance(self, default: float = 1e-6) -> float:
        """
        Gets the solver's current feasibility tolerance.

        Args:
            default: The default value to return if the parameter cannot be queried.

        Returns:
            The feasibility tolerance as a float.

        """
        pass

    @abstractmethod
    def set_threads(self, num_threads: int) -> None:  # <<< ADDED for worker
        """Sets the number of threads for the solver."""
        pass

    @abstractmethod
    def build_problem_from_file(
        self, filepath: str, config: SolverConfig | None = None
    ) -> None:  # <<< ADDED for worker
        """Builds a problem from a file (LP, MPS, SAV, etc.)."""
        pass

    @abstractmethod
    def set_objective_from_dict(
        self, objective_dict: dict[str, float], direction: str
    ) -> None:  # <<< ADDED for worker
        """Sets the objective from a simple dictionary."""
        pass
