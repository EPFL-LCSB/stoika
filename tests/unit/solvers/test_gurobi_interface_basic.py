# tests/unit/solvers/test_gurobi_interface_basic.py
from pathlib import Path
import tempfile
from typing import Any

import pytest

from stoika.optim.constraints import OptimizationConstraint
from stoika.optim.objective import OptimizationObjective
from stoika.optim.problem import AbstractOptimizationProblem
from stoika.optim.variables import OptimizationVariable

# Constants for test values to avoid magic numbers
POINT_FIVE = 0.5
POINT_THREE = 0.3
POINT_TWO = 0.2
EXPECTED_OBJECTIVE_VALUE = 25.0 / 3.0
EXPECTED_X_VALUE = 5.0 / 3.0
EXPECTED_Y_VALUE = 10.0 / 3.0

# Attempt to import GurobiInterface and GUROBI_AVAILABLE from our package first
try:
    from stoika.solvers.gurobi_interface import GUROBI_AVAILABLE, GurobiInterface
except ImportError:
    # This case would mean stoika.solvers.gurobi_interface itself has an issue
    # or is not found, which is a deeper problem than just Gurobi not being installed.
    GUROBI_AVAILABLE = False
    # Use Type[Any] to avoid mypy error about assigning None to a type
    GurobiInterface = None  # type: ignore[assignment, misc]

# Now, separately try to import gurobipy for test-specific constants,
# but don't redefine gp or GRB if they were successfully imported from our interface
# (though our interface doesn't expose them directly)
_gp_test_module: Any = None
_GRB_TEST_CONSTANTS: Any = None

if (
    GUROBI_AVAILABLE
):  # Only try to import gurobipy if our interface says it should be there
    try:
        import gurobipy as _gp_test_module_runtime
        from gurobipy import GRB

        _gp_test_module = _gp_test_module_runtime
        _GRB_TEST_CONSTANTS = GRB
    except ImportError:
        # This would be unexpected if GUROBI_AVAILABLE was True,
        # but handle it to prevent test crashes.
        GUROBI_AVAILABLE = False  # Correct our earlier assumption


@pytest.fixture
def simple_opt_problem() -> AbstractOptimizationProblem:
    """A very simple LP: max x s.t. x <= 1, x >= 0"""
    var_x = OptimizationVariable(name="x", lb=0.0, ub=1.0)
    constraint_1 = OptimizationConstraint(
        name="c1", expression={"x": 1.0}, lb=-float("inf"), ub=1.0
    )

    objective = OptimizationObjective(expression={"x": 1.0}, direction="max")
    return AbstractOptimizationProblem(
        name="simple_lp",
        variables_init=[var_x],
        constraints_init=[constraint_1],
        objective=objective,
    )


@pytest.fixture
def infeasible_opt_problem() -> AbstractOptimizationProblem:
    """An infeasible LP: max x s.t. x <= 1, x >= 2"""
    var_x = OptimizationVariable(name="x", lb=2.0, ub=10.0)
    var_y = OptimizationVariable(name="y", lb=0.0, ub=10.0)
    constr1 = OptimizationConstraint(name="c1", expression={"x": 1.0}, ub=1.0)  # x <= 1

    objective = OptimizationObjective(expression={"x": 1.0, "y": 1.0}, direction="max")
    return AbstractOptimizationProblem(
        name="infeasible_lp",
        variables_init=[var_x, var_y],
        constraints_init=[constr1],
        objective=objective,
    )


@pytest.mark.skipif(not GUROBI_AVAILABLE, reason="Gurobi not available or licensed")
def test_gurobi_interface_init() -> None:
    assert GurobiInterface is not None  # Ensure it was imported
    interface = GurobiInterface(model_name="test_init")
    assert interface.get_solver_name() == "gurobi"
    assert interface.model_name == "test_init"
    assert interface._solver_problem is not None


@pytest.mark.skipif(not GUROBI_AVAILABLE, reason="Gurobi not available or licensed")
def test_gurobi_build_and_solve_simple_lp(
    simple_opt_problem: AbstractOptimizationProblem,
) -> None:
    assert GurobiInterface is not None
    interface = GurobiInterface()
    interface.build_problem_from_abstract(simple_opt_problem)
    assert interface._problem_loaded

    solution = interface.optimize()
    assert solution.status == "optimal"
    assert solution.objective_value == pytest.approx(1.0)
    assert solution.primals is not None
    assert solution.primals.get("x") == pytest.approx(1.0)


@pytest.mark.skipif(not GUROBI_AVAILABLE, reason="Gurobi not available or licensed")
def test_gurobi_solve_infeasible_lp(
    infeasible_opt_problem: AbstractOptimizationProblem,
) -> None:
    assert GurobiInterface is not None
    interface = GurobiInterface()
    interface.build_problem_from_abstract(infeasible_opt_problem)
    solution = interface.optimize()
    assert solution.status == "infeasible"
    assert solution.objective_value is None


@pytest.mark.skipif(not GUROBI_AVAILABLE, reason="Gurobi not available or licensed")
def test_gurobi_write_to_file(simple_opt_problem: AbstractOptimizationProblem) -> None:
    assert GurobiInterface is not None
    interface = GurobiInterface()
    interface.build_problem_from_abstract(simple_opt_problem)
    with tempfile.TemporaryDirectory() as tmpdir:
        filepath = Path(tmpdir) / "test_model.lp"
        interface.write_to_file(str(filepath))
        assert filepath.exists()
        assert filepath.stat().st_size > 0


@pytest.mark.skipif(not GUROBI_AVAILABLE, reason="Gurobi not available or licensed")
def test_gurobi_add_var_constraint_objective_incrementally() -> None:
    assert GurobiInterface is not None
    interface = GurobiInterface(model_name="incremental_build")
    interface.build_problem_from_abstract(
        AbstractOptimizationProblem(name="empty_for_incremental")
    )

    interface.add_variable(name="x", lb=0.0, ub=10.0)
    interface.add_variable(name="y", lb=-5.0, ub=5.0)
    assert "x" in interface._var_map
    assert "y" in interface._var_map

    interface.add_constraint(
        name="c1", expression_map={"x": 1.0, "y": 1.0}, lb=-float("inf"), ub=5.0
    )
    interface.add_constraint(
        name="c2", expression_map={"x": 2.0, "y": -1.0}, lb=0.0, ub=float("inf")
    )
    assert "c1" in interface._constr_map
    assert "c2" in interface._constr_map

    interface.set_objective(expression_map={"x": 1.0, "y": 2.0}, direction="max")
    solution = interface.optimize()

    assert solution.status == "optimal"
    assert solution.objective_value == pytest.approx(EXPECTED_OBJECTIVE_VALUE, abs=1e-4)
    assert solution.primals is not None
    assert solution.primals.get("x") == pytest.approx(EXPECTED_X_VALUE, abs=1e-4)
    assert solution.primals.get("y") == pytest.approx(EXPECTED_Y_VALUE, abs=1e-4)


@pytest.mark.skipif(not GUROBI_AVAILABLE, reason="Gurobi not available or licensed")
def test_gurobi_change_variable_bounds(
    simple_opt_problem: AbstractOptimizationProblem,
) -> None:
    assert GurobiInterface is not None
    interface = GurobiInterface()
    interface.build_problem_from_abstract(simple_opt_problem)
    solution1 = interface.optimize()
    assert solution1.primals is not None
    assert solution1.primals.get("x") == pytest.approx(1.0)

    interface.change_variable_bounds(variable_name="x", ub=POINT_FIVE)
    solution2 = interface.optimize()
    assert solution2.status == "optimal"
    assert solution2.objective_value == pytest.approx(POINT_FIVE)
    assert solution2.primals is not None
    assert solution2.primals.get("x") == pytest.approx(POINT_FIVE)

    interface.change_variable_bounds(variable_name="x", lb=POINT_TWO, ub=POINT_THREE)
    solution3 = interface.optimize()
    assert solution3.status == "optimal"
    assert solution3.objective_value == pytest.approx(POINT_THREE)
    assert solution3.primals is not None
    assert solution3.primals.get("x") == pytest.approx(POINT_THREE)


@pytest.mark.skipif(not GUROBI_AVAILABLE, reason="Gurobi not available or licensed")
def test_gurobi_change_objective(
    simple_opt_problem: AbstractOptimizationProblem,
) -> None:
    assert GurobiInterface is not None
    interface = GurobiInterface()
    interface.build_problem_from_abstract(simple_opt_problem)

    interface.change_objective_direction(direction="min")
    solution1 = interface.optimize()
    assert solution1.status == "optimal"
    assert solution1.objective_value == pytest.approx(0.0)
    assert solution1.primals is not None
    assert solution1.primals.get("x") == pytest.approx(0.0)

    interface.change_objective_coefficient(variable_name="x", coefficient=-2.0)
    interface.change_objective_direction(direction="max")
    solution2 = interface.optimize()
    assert solution2.status == "optimal"
    assert solution2.objective_value == pytest.approx(0.0)
    assert solution2.primals is not None
    assert solution2.primals.get("x") == pytest.approx(0.0)


@pytest.mark.skipif(not GUROBI_AVAILABLE, reason="Gurobi not available or licensed")
def test_gurobi_clear_problem(simple_opt_problem: AbstractOptimizationProblem) -> None:
    assert GurobiInterface is not None
    interface = GurobiInterface()
    interface.build_problem_from_abstract(simple_opt_problem)
    assert interface._problem_loaded
    assert len(interface._var_map) > 0

    interface.clear_problem()
    assert not interface._problem_loaded
    assert len(interface._var_map) == 0
    assert len(interface._constr_map) == 0

    interface.build_problem_from_abstract(simple_opt_problem)
    assert interface._problem_loaded
    solution = interface.optimize()
    assert solution.status == "optimal"
