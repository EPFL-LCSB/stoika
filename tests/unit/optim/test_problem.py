# tests/unit/optim/test_problem.py
import pytest

from stoika.optim.constraints import OptimizationConstraint
from stoika.optim.objective import OptimizationObjective
from stoika.optim.problem import AbstractOptimizationProblem
from stoika.optim.variables import OptimizationVariable

# Constants for test values to avoid magic numbers
VAR_UB_VALUE = 10
CONSTRAINT_UB_VALUE = 5
HALF_VALUE = 0.5


def test_optimization_variable_creation() -> None:
    var = OptimizationVariable(name="v1", lb=0, ub=VAR_UB_VALUE, type="continuous")
    assert var.name == "v1"
    assert var.lb == 0
    assert var.ub == VAR_UB_VALUE
    assert var.type == "continuous"

    var_bin = OptimizationVariable(name="vb1", type="binary")
    assert var_bin.lb == 0.0
    assert var_bin.ub == 1.0

    var_bin_custom_bounds = OptimizationVariable(
        name="vb2", lb=0.0, ub=1.0, type="binary"
    )  # Corrected to float
    assert var_bin_custom_bounds.lb == 0.0
    assert var_bin_custom_bounds.ub == 1.0

    # Test slightly off bounds for binary that should be corrected
    var_bin_off_bounds = OptimizationVariable(
        name="vb3", lb=-0.0000000001, ub=1.0000000001, type="binary"
    )
    assert var_bin_off_bounds.lb == 0.0
    assert var_bin_off_bounds.ub == 1.0


def test_optimization_variable_invalid() -> None:
    with pytest.raises(ValueError, match="Variable name must be a non-empty string."):
        OptimizationVariable(name="", lb=0, ub=1)
    with pytest.raises(TypeError, match="Lower bound for variable .* must be numeric"):
        OptimizationVariable(name="v", lb="0")  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="Upper bound for variable .* must be numeric"):
        OptimizationVariable(name="v", ub="1")  # type: ignore[arg-type]
    with pytest.raises(
        ValueError, match="Lower bound .* cannot be greater than upper bound"
    ):
        OptimizationVariable(name="v", lb=VAR_UB_VALUE, ub=0)
    with pytest.raises(ValueError, match="Invalid variable type"):
        OptimizationVariable(name="v", type="float")  # type: ignore[arg-type]


def test_optimization_constraint_creation() -> None:
    const = OptimizationConstraint(
        name="c1", expression={"v1": 1.0, "v2": -2.0}, lb=0, ub=CONSTRAINT_UB_VALUE
    )
    assert const.name == "c1"
    assert const.expression == {"v1": 1.0, "v2": -2.0}
    assert const.lb == 0
    assert const.ub == CONSTRAINT_UB_VALUE


def test_optimization_constraint_invalid() -> None:
    with pytest.raises(ValueError, match="Constraint name must be a non-empty string."):
        OptimizationConstraint(name="")
    with pytest.raises(TypeError, match="Constraint expression must be a dictionary."):
        OptimizationConstraint(name="c", expression=[])  # type: ignore[arg-type]
    with pytest.raises(
        TypeError, match="Variable names in expression must be strings."
    ):
        OptimizationConstraint(name="c", expression={1: 1.0})  # type: ignore[dict-item]
    with pytest.raises(TypeError, match="Coefficient for variable .* must be numeric."):
        OptimizationConstraint(name="c", expression={"v": "1"})  # type: ignore[dict-item]
    with pytest.raises(
        TypeError, match="Lower bound for constraint .* must be numeric"
    ):
        OptimizationConstraint(name="c", lb="0")  # type: ignore[arg-type]


def test_optimization_objective_creation() -> None:
    obj = OptimizationObjective(expression={"v1": 1.0}, direction="max", name="my_obj")
    assert obj.expression == {"v1": 1.0}
    assert obj.direction == "max"
    assert obj.name == "my_obj"

    obj_default = OptimizationObjective()
    assert obj_default.expression == {}
    assert obj_default.direction == "max"
    assert obj_default.name == "objective"


def test_optimization_objective_invalid() -> None:
    with pytest.raises(ValueError, match="Objective direction must be 'min' or 'max'."):
        OptimizationObjective(direction="maximize")  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="Objective expression must be a dictionary."):
        OptimizationObjective(expression=[])  # type: ignore[arg-type]


def test_abstract_optimization_problem_creation() -> None:
    var1 = OptimizationVariable(name="x", lb=0, ub=1)
    const1 = OptimizationConstraint(name="c1", expression={"x": 1.0}, ub=HALF_VALUE)
    obj = OptimizationObjective(expression={"x": 1.0}, direction="max")
    problem = AbstractOptimizationProblem(
        name="test_problem", variables_init=[var1], constraints_init=[const1], objective=obj
    )
    assert problem.name == "test_problem"
    assert len(problem.variables) == 1
    assert problem.variables[0].name == "x"
    assert len(problem.constraints) == 1
    assert problem.objective.direction == "max"

    default_problem = AbstractOptimizationProblem()
    assert default_problem.name == "opt_problem"
    assert not default_problem.variables
    assert not default_problem.constraints
    assert default_problem.objective.expression == {}


def test_abstract_optimization_problem_invalid_name() -> None:
    with pytest.raises(ValueError, match="Problem name must be a non-empty string."):
        AbstractOptimizationProblem(name="")
