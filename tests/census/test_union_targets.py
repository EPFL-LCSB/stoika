"""Containment, whole-primal and representation invariants; no native solves."""
import copy
from dataclasses import replace
from pathlib import Path
import sys
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"scripts/census"))
from census_reference import Case,NumericalPolicy
from census_fixtures import F4
from census_union_thermo import FrozenUnionBackend,audit_frozen_problem
from census_union_targets import minimum_bracket,enclose_relative_union
from census_publication_models import add_loopless,scale_flux_coordinates,strict_dg,PhysicalAuditBackend
from census_activity_numerics import NormalisedActivityBackend
from run_union_thermo_qualification import controlled_problem


def target(C,lo,hi):
    return {"case_id":"same","counted":["a","b","c"],"absolute_ceiling":C,
            "a_minus":lo,"a_plus":hi,"invalid":False}


def test_outer_only_positive_is_not_a_true_near_minimum_positive():
    inner=target(1,["a"],["a"])
    outer=target(2,["a","b","c"],["a","b","c"])
    result=enclose_relative_union(inner,outer,lower=1,upper=2,slack=0)
    assert result["a_minus"]==["a"] and result["unresolved"]==["b","c"]
    assert not result["union_closed"]


def test_union_can_close_while_minimum_is_open():
    result=enclose_relative_union(target(2,["a"],["a","b"]),
        target(3,["a"],["a"]),lower=2,upper=3,slack=0)
    assert result["union_closed"] and not result["minimum_closed"]


def test_empty_smaller_family_is_valid_lower_evidence():
    result=enclose_relative_union(target(0,[],[]),target(2,["a"],["a","b"]),
        lower=0,upper=2,slack=0)
    assert result["a_minus"]==[] and result["a_plus"]==["a","b"]


@pytest.mark.parametrize("change",["ceiling","case","universe","invalid","contradiction"])
def test_incompatible_enclosure_evidence_is_refused(change):
    inner,outer=target(1,["a"],["a","b"]),target(2,["a"],["a","b"])
    if change=="ceiling":outer["absolute_ceiling"]=3
    if change=="case":outer["case_id"]="other"
    if change=="universe":outer["counted"]=["a","b"]
    if change=="invalid":outer["invalid"]=True
    if change=="contradiction":outer["a_plus"]=["b"]
    with pytest.raises(ValueError):enclose_relative_union(inner,outer,lower=1,upper=2,slack=0)


@pytest.mark.parametrize("status",["time_limit","optimal","interrupted"])
def test_audited_incumbent_is_upper_bound_and_global_integer_bound_is_lower(status):
    p={"status":status,"best_bound":2.0000000001,"witness":{"support":["a","b","c"],"audit":{"valid":True}}}
    assert minimum_bracket(p,5)=={"lower":2,"upper":3,"certified":False,"feasible":True,"infeasible":False}


@pytest.mark.parametrize("status",["cutoff","numeric","infeasible_or_unbounded"])
def test_ambiguous_solver_bound_does_not_condition_the_minimum(status):
    assert minimum_bracket({"status":status,"best_bound":3.,"witness":None},5)["lower"]==0


def test_rejected_incumbent_cannot_be_upper_bound():
    assert minimum_bracket({"status":"time_limit","best_bound":1.,"witness":
        {"support":["a"],"audit":{"valid":False}}},5)["upper"] is None


def test_inconsistent_minimum_bounds_are_rejected():
    with pytest.raises(ValueError):
        minimum_bracket({"status":"optimal","best_bound":3.,"witness":
            {"support":["a"],"audit":{"valid":True}}},5)


def f4():
    data,rx,req,ann,_=controlled_problem("fba")
    return data,Case("F4",rx,tuple(F4.counted),req),ann


def test_loopless_row_space_has_zero_dot_product_with_a_closed_cycle():
    data,case,ann=f4()
    ll=add_loopless(data,case,ann)
    assert "LL_g_u" not in {v["name"] for v in ll["variables"]}
    assert "LL_g_DEMAND" not in {v["name"] for v in ll["variables"]}
    cycle={"r":1.,"q":1.}
    # For arbitrary metabolite potentials the r+q cycle energy is zero.
    for mu1,mu2 in [(-8.,3.),(0.,0.),(2.7,-0.3)]:
        energies={j:sum(c*{"M1":mu1,"M2":mu2}.get(met,0.) for met,c in case.reactions[j][0].items())
                  for j in cycle}
        assert sum(cycle[j]*energies[j] for j in cycle)==pytest.approx(0.)
        assert not all(energies[j]<=-1. for j in cycle)
    FrozenUnionBackend(ll,arm="loopless")  # digest, including all added rows


def test_coordinate_change_preserves_physical_flux_and_activity_audit():
    data,case,ann=f4()
    p=NumericalPolicy(activity_eps=1e-5)
    scaled,scase=scale_flux_coordinates(data,case,100.)
    backend=PhysicalAuditBackend(scaled,arm="fba",physical_data=data,physical_case=case,physical_policy=p,factor=100.)
    primal={"u":100.,"r":200.,"q":100.,"s":100.,"DEMAND":100.}
    w={"flux":primal,"base_primals":primal,"base_problem_sha256":scaled["sha256"],
       "activity":{j:1. for j in case.counted},"support":sorted(case.counted)}
    assert backend.audit(scase,replace(p,activity_eps=1e-3),w,k_star=0,slack=4)["valid"]
    w["flux"]={**primal,"DEMAND":0.}
    assert not backend.audit(scase,replace(p,activity_eps=1e-3),w,k_star=0,slack=4)["valid"]


def test_strict_gibbs_changes_direction_margin_and_preserves_shared_rows():
    data,_,_,_,_=controlled_problem("tfa")
    strict=strict_dg(data,.001)
    assert strict["constraints"]==data["constraints"] and strict["variables"]==data["variables"]
    assert all(c["rhs"]==-0.001 for c in strict["indicators"])
    assert data["indicators"][0]["rhs"]==0.
    with pytest.raises(ValueError):strict_dg(data,0.)


def test_normalised_activity_direction_primals_are_audited_independently():
    data,case,_=f4();p=NumericalPolicy(activity_eps=1e-5)
    backend=NormalisedActivityBackend(data,arm="fba")
    primal={"u":1.,"r":2.,"q":1.,"s":1.,"DEMAND":1.}
    w={"flux":primal,"base_primals":primal,"base_problem_sha256":data["sha256"],
       "activity":{j:1. for j in case.counted},"support":sorted(case.counted),
       "activity_directions":{j:{"f":1.,"b":0.} for j in case.counted},"qualified_minimum_lower":3}
    assert backend.audit(case,p,w,k_star=0,slack=4)["valid"]
    wrong=copy.deepcopy(w);wrong["activity_directions"]["r"]={"f":0.,"b":1.}
    assert not backend.audit(case,p,wrong,k_star=0,slack=4)["valid"]
    missing=copy.deepcopy(w);del missing["activity_directions"]
    assert not backend.audit(case,p,missing,k_star=0,slack=4)["valid"]
    wrong=copy.deepcopy(w);wrong["qualified_minimum_lower"]=5
    assert not backend.audit(case,p,wrong,k_star=0,slack=4)["valid"]
