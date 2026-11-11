import sys
from pathlib import Path
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/census"))
from census_evidence_policy import qualify_absence


def record(solver, status="infeasible", positive=False, query="same"):
    return {"solver": solver, "status": status, "valid_membership": positive, "query_sha256": query}


def test_two_matched_negatives_and_time_limit():
    assert qualify_absence(record("SCIP"), record("Gurobi"))["qualified"]
    assert not qualify_absence(record("SCIP"), record("Gurobi", "time_limit"))["qualified"]


def test_audited_counterexample_overrides_negative():
    result = qualify_absence(record("SCIP"), record("Gurobi", "optimal", True))
    assert result["conflict"] and not result["qualified"]


def test_wrong_family_or_shared_engine_cannot_corroborate():
    with pytest.raises(ValueError):
        qualify_absence(record("SCIP"), record("Gurobi", query="other"))
    with pytest.raises(ValueError):
        qualify_absence(record("SCIP"), record("SCIP"))
