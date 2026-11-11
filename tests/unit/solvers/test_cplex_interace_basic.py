# tests/unit/solvers/test_cplex_interface_basic.py

import pytest

from stoika.optim.problem import AbstractOptimizationProblem

# Import other necessary dataclasses if you test build_problem_from_abstract later

try:
    from stoika.solvers.cplex_interface import CPLEX_AVAILABLE, CplexInterface
except ImportError:
    CPLEX_AVAILABLE = False
    # Use Type[Any] to avoid mypy error about assigning None to a type
    CplexInterface = None  # type: ignore[assignment, misc]


@pytest.mark.skipif(not CPLEX_AVAILABLE, reason="CPLEX not available or licensed")
def test_cplex_interface_init() -> None:
    """
    Tests basic initialization of the CplexInterface.
    Most methods will raise NotImplementedError for now.
    """
    interface = CplexInterface(model_name="test_cplex_init")
    assert interface.get_solver_name() == "cplex"
    assert interface.model_name == "test_cplex_init"
    # CPLEX model object might be created on demand in build_problem,
    # or in __init__. If in __init__, assert it's not None.
    # For now, we'll assume __init__ sets it up if cplex is available.
    # assert interface._solver_problem is not None
    # This depends on __init__ implementation


@pytest.mark.skipif(not CPLEX_AVAILABLE, reason="CPLEX not available or licensed")
def test_cplex_not_implemented_methods_raise_error() -> None:
    """
    Tests that calling a not-yet-implemented method raises NotImplementedError.
    """
    interface = CplexInterface()
    dummy_problem = AbstractOptimizationProblem(name="dummy")
    with pytest.raises(NotImplementedError):
        interface.build_problem_from_abstract(dummy_problem)

    # Pick one or two more methods to test the NotImplementedError
    with pytest.raises(NotImplementedError):
        interface.optimize()

    with pytest.raises(NotImplementedError):
        interface.add_variable("test_var", 0, 1)


# Add more tests here as CplexInterface gets implemented.
# For example, a simple LP solve like in the Gurobi tests.
