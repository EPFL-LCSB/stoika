# tests/unit/solvers/test_solution.py
from stoika.solvers.solution import Solution

# Constants for test values
OBJECTIVE_VALUE = 10.5
ACK_FLUX_VALUE = 10.0
PFK_FLUX_VALUE = 20.0
ADP_DUAL_VALUE = 0.1
ATP_DUAL_VALUE = -0.2


def test_solution_creation_minimal() -> None:
    sol = Solution(status="optimal")
    assert sol.status == "optimal"
    assert sol.objective_value is None
    assert sol.primals == {}
    assert sol.fluxes == {}  # Check alias
    assert sol.duals == {}
    assert sol.shadow_prices == {}  # Check alias
    assert sol.reduced_costs == {}
    assert sol.internal_solution_object is None


def test_solution_creation_full() -> None:
    primals_data = {"v1": 1.0, "v2": 0.5}
    duals_data = {"c1": -0.1}
    reduced_costs_data = {"v1": 0.0, "v2": 0.01}
    mock_solver_obj = object()

    sol = Solution(
        status="optimal",
        objective_value=OBJECTIVE_VALUE,
        primals=primals_data,
        duals=duals_data,
        reduced_costs=reduced_costs_data,
        internal_solution_object=mock_solver_obj,
    )
    assert sol.status == "optimal"
    assert sol.objective_value == OBJECTIVE_VALUE
    assert sol.primals == primals_data
    assert sol.fluxes == primals_data
    assert sol.duals == duals_data
    assert sol.shadow_prices == duals_data
    assert sol.reduced_costs == reduced_costs_data
    assert sol.internal_solution_object is mock_solver_obj


def test_solution_fluxes_property() -> None:
    sol = Solution(status="optimal", primals={"R_PFK": PFK_FLUX_VALUE})
    assert sol.fluxes == {"R_PFK": PFK_FLUX_VALUE}
    sol.primals["R_ACKr"] = ACK_FLUX_VALUE
    assert sol.fluxes["R_ACKr"] == ACK_FLUX_VALUE


def test_solution_shadow_prices_property() -> None:
    sol = Solution(status="optimal", duals={"M_atp_c": ATP_DUAL_VALUE})
    assert sol.shadow_prices == {"M_atp_c": ATP_DUAL_VALUE}
    sol.duals["M_adp_c"] = ADP_DUAL_VALUE
    assert sol.shadow_prices["M_adp_c"] == ADP_DUAL_VALUE
