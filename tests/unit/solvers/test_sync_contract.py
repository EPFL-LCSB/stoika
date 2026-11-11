"""Unsupported sync edits must fail before any native write, not just warn."""

from __future__ import annotations

from copy import deepcopy
from types import SimpleNamespace
from typing import NoReturn

import pytest

from stoika.optim.constraints import IndicatorConstraint, OptimizationConstraint
from stoika.optim.objective import OptimizationObjective
from stoika.optim.problem import AbstractOptimizationProblem, SOSConstraint
from stoika.optim.variables import OptimizationVariable
from stoika.solvers._sync_contract import declaration_snapshot
from stoika.solvers.cplex_interface import CplexInterface
from stoika.solvers.gurobi_interface import GurobiInterface
from stoika.utils.exceptions import SolverError


def problem() -> AbstractOptimizationProblem:
    result = AbstractOptimizationProblem(
        name="sync_contract",
        variables_init=[
            OptimizationVariable("x", lb=0.0, ub=10.0),
            OptimizationVariable("y", lb=0.0, ub=10.0),
            OptimizationVariable("b", lb=0.0, ub=1.0, type="binary"),
        ],
        constraints_init=[OptimizationConstraint("cap", {"x": 1.0}, ub=8.0)],
        objective=OptimizationObjective({"x": 1.0}),
        indicator_constraints_init=[
            IndicatorConstraint("on", "b", 1, {"y": 1.0}, "<=", 4.0),
        ],
    )
    result.sos_constraints = [SOSConstraint(1, ["x", "y"], [1.0, 2.0], "choice")]
    return result


class NoNativeAccess:
    """Any backend read/write here would precede a required rejection."""

    def __getattr__(self, name: str) -> NoReturn:
        message = f"Unexpected native access before rejection: {name}"
        raise AssertionError(message)


def synthetic_interface(
    backend: str, declaration: AbstractOptimizationProblem
) -> GurobiInterface | CplexInterface:
    cls = GurobiInterface if backend == "gurobi" else CplexInterface
    interface = object.__new__(cls)
    interface._problem_loaded = True
    interface._solver_problem = NoNativeAccess()
    interface._sync_snapshot = declaration_snapshot(declaration)
    interface._var_map = {v.name: i for i, v in enumerate(declaration.variables)}
    interface._constr_map = {c.name: i for i, c in enumerate(declaration.constraints)}
    interface._indicator_map = {
        c.name: i for i, c in enumerate(declaration.indicator_constraints)
    }
    interface.model_name = "synthetic_sync"
    return interface


def mutate(declaration: AbstractOptimizationProblem, edit: str) -> None:
    if edit == "variable_rename":
        declaration.variables["y"].name = "other"
    elif edit == "row_rename":
        declaration.constraints["cap"].name = "other"
    elif edit == "row_coefficients":
        declaration.constraints["cap"].expression["x"] = 2.0
    elif edit == "variable_domain":
        declaration.variables["x"].type = "integer"
    elif edit == "indicator_rhs":
        declaration.indicator_constraints[0].rhs = 3.0
    elif edit == "indicator_coefficients":
        declaration.indicator_constraints[0].expression["y"] = 2.0
    elif edit == "indicator_trigger":
        declaration.indicator_constraints[0].active_value = 0
    elif edit == "sos_weights":
        declaration.sos_constraints[0].weights[:] = [2.0, 1.0]
    elif edit == "sos_order":
        declaration.sos_constraints[0].variables.reverse()
    elif edit == "quadratic_objective":
        declaration.objective.quadratic_expression = {("x", "x"): 1.0}
    elif edit == "range_transition":
        declaration.constraints["cap"].lb = 1.0
    elif edit == "free_transition":
        declaration.constraints["cap"].ub = float("inf")
    elif edit == "invalid_bounds":
        declaration.variables["y"].lb = 20.0
    elif edit == "nan_bounds":
        declaration.variables["y"].ub = float("nan")
    elif edit == "unknown_objective_variable":
        declaration.objective.expression = {"not_a_variable": 1.0}
    elif edit == "nonfinite_objective":
        declaration.objective.expression["x"] = float("nan")
    else:
        raise AssertionError(edit)


@pytest.mark.parametrize("backend", ["gurobi", "cplex"])
@pytest.mark.parametrize(
    "edit",
    [
        "variable_rename",
        "row_rename",
        "row_coefficients",
        "variable_domain",
        "indicator_rhs",
        "indicator_coefficients",
        "indicator_trigger",
        "sos_weights",
        "sos_order",
        "quadratic_objective",
        "range_transition",
        "free_transition",
        "invalid_bounds",
        "nan_bounds",
        "unknown_objective_variable",
        "nonfinite_objective",
    ],
)
def test_rejection_precedes_all_native_access_and_preserves_baseline(
    backend: str, edit: str
) -> None:
    declaration = problem()
    interface = synthetic_interface(backend, declaration)
    baseline = deepcopy(interface._sync_snapshot)
    # A supported edit first must not leak through before a later bad edit.
    declaration.variables["x"].ub = 3.0
    mutate(declaration, edit)
    with pytest.raises(SolverError, match="[Rr]ebuild"):
        interface.sync_from_abstract(declaration)
    assert interface._sync_snapshot == baseline


@pytest.mark.parametrize("backend", ["gurobi", "cplex"])
def test_unknown_build_history_requires_rebuild(backend: str) -> None:
    declaration = problem()
    interface = synthetic_interface(backend, declaration)
    interface._sync_snapshot = None
    with pytest.raises(SolverError, match="no current abstract-build snapshot"):
        interface.sync_from_abstract(declaration)


@pytest.mark.parametrize("edit", ["row_bound", "objective", "direction"])
def test_cplex_explicitly_rejects_non_bound_edits(edit: str) -> None:
    declaration = problem()
    interface = synthetic_interface("cplex", declaration)
    declaration.variables["x"].ub = 3.0
    if edit == "row_bound":
        declaration.constraints["cap"].ub = 4.0
    elif edit == "objective":
        declaration.objective.expression = {"y": 1.0}
    else:
        declaration.objective.direction = "min"
    with pytest.raises(SolverError, match="variable bounds only"):
        interface.sync_from_abstract(declaration)


def test_cplex_bound_updates_follow_names_after_reordering() -> None:
    declaration = problem()
    interface = synthetic_interface("cplex", declaration)
    calls = []
    interface._solver_problem = SimpleNamespace(
        variables=SimpleNamespace(
            set_lower_bounds=lambda values: calls.append(("lb", values)),
            set_upper_bounds=lambda values: calls.append(("ub", values)),
        )
    )
    declaration.variables = list(reversed(list(declaration.variables)))
    declaration.variables["x"].ub = 3.0
    interface.sync_from_abstract(declaration)
    assert calls == [
        ("lb", [(2, 0.0), (1, 0.0), (0, 0.0)]),
        ("ub", [(2, 1.0), (1, 10.0), (0, 3.0)]),
    ]
    assert interface._sync_snapshot == declaration_snapshot(declaration)


def test_cplex_backend_failure_invalidates_snapshot(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import stoika.solvers.cplex_interface as module

    class BackendFailureError(Exception):
        pass

    monkeypatch.setattr(module, "CplexError", BackendFailureError)
    declaration = problem()
    interface = synthetic_interface("cplex", declaration)
    calls = []

    def fail(_values: list) -> NoReturn:
        message = "simulated second setter failure"
        raise BackendFailureError(message)

    interface._solver_problem = SimpleNamespace(
        variables=SimpleNamespace(
            set_lower_bounds=lambda values: calls.append(values),
            set_upper_bounds=fail,
        )
    )
    with pytest.raises(SolverError, match="rebuild before reuse"):
        interface.sync_from_abstract(declaration)
    assert len(calls) == 1
    assert interface._sync_snapshot is None


def test_gurobi_native_supported_updates_and_rejection_preserve_math() -> None:
    declaration = problem()
    solver = GurobiInterface("native_sync_contract")
    try:
        solver.build_problem_from_abstract(declaration)
        solver.set_parameter("Threads", 1)
        assert solver._sync_snapshot == declaration_snapshot(declaration)
        original = solver._solver_problem.Fingerprint
        declaration.variables["x"].ub = 3.0
        declaration.constraints["cap"].expression["x"] = 2.0
        with pytest.raises(SolverError, match="changed rows"):
            solver.sync_from_abstract(declaration)
        solver._solver_problem.update()
        assert solver._solver_problem.Fingerprint == original
        assert solver.get_variable_bounds("x") == (0.0, 10.0)
        declaration.constraints["cap"].expression["x"] = 1.0
        declaration.constraints["cap"].ub = 2.0
        declaration.objective.expression = {"x": 2.0}
        solver.sync_from_abstract(declaration)
        assert solver.optimize().objective_value == pytest.approx(4.0)
        # A supported one-sided/equality transition and objective direction.
        declaration.constraints["cap"].lb = 1.5
        declaration.constraints["cap"].ub = 1.5
        declaration.objective.direction = "min"
        solver.sync_from_abstract(declaration)
        assert solver.optimize().objective_value == pytest.approx(3.0)
        assert solver._sync_snapshot == declaration_snapshot(declaration)
        solver.add_constraint("new", {"y": 1.0}, -float("inf"), 1.0)
        assert solver._sync_snapshot is None
        with pytest.raises(SolverError, match="no current abstract-build snapshot"):
            solver.sync_from_abstract(declaration)
    finally:
        solver._solver_problem.dispose()


def test_gurobi_native_ranged_updates_reuse_slack_and_reject_class_transition() -> None:
    declaration = AbstractOptimizationProblem(
        variables_init=[OptimizationVariable("x", lb=0.0, ub=10.0)],
        constraints_init=[OptimizationConstraint("range", {"x": 1.0}, 1.0, 8.0)],
        objective=OptimizationObjective({"x": 1.0}),
    )
    solver = GurobiInterface("ranged_sync_contract")
    try:
        solver.build_problem_from_abstract(declaration)
        solver.set_parameter("Threads", 1)
        count = solver._solver_problem.NumVars
        for lower, upper in [(2.0, 5.0), (3.0, 4.0)]:
            declaration.constraints["range"].lb = lower
            declaration.constraints["range"].ub = upper
            solver.sync_from_abstract(declaration)
            assert solver._solver_problem.NumVars == count
            assert solver.optimize().objective_value == pytest.approx(upper)
            declaration.objective.direction = "min"
            solver.sync_from_abstract(declaration)
            assert solver.optimize().objective_value == pytest.approx(lower)
            declaration.objective.direction = "max"
        original = solver._solver_problem.Fingerprint
        declaration.variables["x"].ub = 3.5
        declaration.constraints["range"].lb = -float("inf")
        with pytest.raises(SolverError, match="range/free row class"):
            solver.sync_from_abstract(declaration)
        solver._solver_problem.update()
        assert solver._solver_problem.Fingerprint == original
    finally:
        solver._solver_problem.dispose()
