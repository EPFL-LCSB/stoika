"""Thermodynamic primal audits: flux validity alone is insufficient. No solves."""
import copy
import sys
from pathlib import Path
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"scripts/census"))
from census_union_thermo import FrozenUnionBackend, audit_frozen_problem, digest


def example():
    data = {"name":"audit", "variables":[
        {"name":"LC", "lb":-10.,"ub":10.,"type":"continuous"},
        {"name":"DG", "lb":-10.,"ub":10.,"type":"continuous"},
        {"name":"DGSTD", "lb":-10.,"ub":10.,"type":"continuous"},
        {"name":"shared", "lb":-1.,"ub":1.,"type":"continuous"},
        {"name":"FU", "lb":0.,"ub":1.,"type":"binary"}],
        "constraints":[
            {"name":"GIBBS_r","expression":{"DG":1.,"DGSTD":-1.,"LC":-1.},"lb":0.,"ub":0.},
            {"name":"CC_coupling_r","expression":{"DGSTD":1.,"shared":-1.},"lb":0.,"ub":0.}],
        "indicators":[{"name":"TD_FEAS_F_r","binary_variable":"FU","active_value":1,
                       "expression":{"DG":1.},"sense":"<=","rhs":0.}]}
    data["sha256"] = digest(data)
    return data, {"LC":-2.,"DG":-2.,"DGSTD":0.,"shared":0.,"FU":1.}


def test_complete_valid_thermodynamic_primal_is_accepted():
    data, primal = example()
    result = audit_frozen_problem(data,primal)
    assert result["valid"] and result["n_active_indicators"]==1
    assert result["max_violation_by_row_kind"]["GIBBS"]==0.


def test_positive_gibbs_energy_in_an_active_direction_is_rejected():
    data, primal = example()
    primal.update(LC=2.,DG=2.)  # balances and Gibbs equality still hold
    result = audit_frozen_problem(data,primal)
    assert not result["valid"] and result["max_violation_by_row_kind"]["TD_FEAS"]==2.


def test_changed_concentration_breaks_gibbs_equality():
    data, primal = example()
    primal["LC"] = -1.
    result = audit_frozen_problem(data,primal)
    assert not result["valid"] and result["max_violation_by_row_kind"]["GIBBS"]==1.


def test_shared_uncertainty_coupling_is_audited():
    data, primal = example()
    primal["shared"] = .5
    result = audit_frozen_problem(data,primal)
    assert not result["valid"] and result["max_violation_by_row_kind"]["CC_"]==.5


def test_inactive_indicator_does_not_enforce_the_active_direction():
    data, primal = example()
    primal.update(LC=2.,DG=2.,FU=0.)
    assert audit_frozen_problem(data,primal)["valid"]
    primal["FU"] = .5
    assert not audit_frozen_problem(data,primal)["valid"]


@pytest.mark.parametrize("alteration", ["missing", "nonfinite", "bound"])
def test_all_base_variables_must_be_finite_present_and_bounded(alteration):
    data, primal = example()
    if alteration=="missing": del primal["DG"]
    elif alteration=="nonfinite": primal["DG"]=float("nan")
    else: primal["LC"]=-20.
    assert not audit_frozen_problem(data,primal)["valid"]


def test_mutated_frozen_problem_is_refused():
    data,_ = example()
    FrozenUnionBackend(data,arm="tfa")
    bad=copy.deepcopy(data)
    bad["constraints"][0]["ub"] = 1.
    with pytest.raises(ValueError,match="digest mismatch"):
        FrozenUnionBackend(bad,arm="tfa")
