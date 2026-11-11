#!/usr/bin/env python3
"""Solver-free regressions for scientific selection and independent audit gates."""
from __future__ import annotations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import query_budget as Q
AN = Q.module("query_budget_regression_analysis", HERE / "query_budget_analysis.py")
compare_outcomes, source_witness_errors = AN.compare_outcomes, AN.source_witness_errors


def main():
    import numpy as np
    from scipy.sparse import csr_matrix
    model = {"reactions": [{"id": "BIO", "objective_coefficient": 1.0, "metabolites": {"m": -1}},
                            {"id": "EX_ac(e)", "metabolites": {"ac[e]": -1}},
                            {"id": "EX_but(e)", "metabolites": {"but[e]": -1}}]}
    queries = Q.select_queries(model)
    assert len(queries) == 30 and [q["name"] for q in queries[:3]] == ["growth", "acetate", "butyrate"]
    assert queries[1]["coefficients"] == {"EX_ac(e)": 1.0}
    assert queries[3]["state"] == "unavailable"
    ambiguous = dict(model, reactions=model["reactions"] + [{"id": "EX_ac_e", "metabolites": {"ac[e]": -1}}])
    assert Q.select_queries(ambiguous)[1]["state"] == "unavailable"
    reversed_exchange = dict(model, reactions=[model["reactions"][0], dict(model["reactions"][1], metabolites={"ac[e]": 1}), model["reactions"][2]])
    assert Q.select_queries(reversed_exchange)[1]["reason"] == "unsupported_prespecified_singleton_exchange_orientation"
    duplicate_objective = dict(model, reactions=[dict(model["reactions"][0], objective_coefficient=0), dict(model["reactions"][1], objective_coefficient=1), model["reactions"][2]])
    try:
        Q.select_queries(duplicate_objective)
    except AssertionError:
        pass
    else:
        raise AssertionError("Duplicate objective vectors were silently accepted")
    S = csr_matrix([[1.0, -1.0]])
    lower, upper = np.asarray([0.0, 0.0]), np.asarray([2.0, 2.0])
    valid = source_witness_errors(S, lower, upper, np.asarray([1.0, 1.0]), np.asarray([0.0, 1.0]), 1.0, np.asarray([1.0, 0.0]), 0.9)
    assert max(valid.values()) == 0
    invalid = source_witness_errors(S, lower, upper, np.asarray([3.0, 2.0]), np.asarray([0.0, 1.0]), 1.0, np.asarray([1.0, 0.0]), 4.0)
    assert invalid == {"row_residual": 1.0, "bound_violation": 1.0, "objective_error": 1.0, "growth_floor_violation": 1.0}
    a = {("model", "condition", "growth"): {"state": "accepted_optimal", "status": 2, "reason": None, "objective": 1.0}}
    assert compare_outcomes(a, a, 1e-6) == 0
    b = {key: dict(value, objective=1.01) for key, value in a.items()}
    try:
        compare_outcomes(a, b, 1e-6)
    except AssertionError:
        pass
    else:
        raise AssertionError("Scalar disagreement not rejected")
    assert Q.A.R is Q.R and Q.R.PROFILE["Threads"] == 1 and Q.R.PROFILE["TimeLimit"] == 30
    receipt = {"state": "passed_solver_free", "cases": ["fixed30query_panel", "alias_ambiguity", "exchange_orientation", "objective_distinctness", "independent_row_bound_objective_floor_errors", "scalar_parity_rejects_corruption", "frozen_native_module_binding"],
               "solver_calls": 0, "native_models": 0, "producer_sha256": Q.sha(Path(__file__))}
    Q.write_json(Q.OUT / "offline_checks.json", receipt)
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
