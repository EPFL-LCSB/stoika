"""Exercise Gurobi's real lazy-bound API without calling any optimiser."""
from pathlib import Path
import sys
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"scripts/census"))
from census_reference import Case,NumericalPolicy
from census_union import audit_witness
import census_union_targets_checked_bounds as target_module


def test_reverse_forward_probe_restores_bounds_before_a_later_reaction(monkeypatch):
    case=Case("lazy_bounds",{"a":({"T":1.},0.,10.),"rev":({},-10.,10.),
        "x":({},0.,10.),"DEMAND":({"T":-1.},0.,10.)},("a","rev","x"),("DEMAND",1.))
    policy=NumericalPolicy(activity_eps=1e-5)
    flux={"a":1.,"rev":0.,"x":0.,"DEMAND":1.};activity={"a":1.,"rev":0.,"x":0.}
    initial={"flux":flux,"activity":activity,"support":["a"],
             "audit":audit_witness(case,policy,flux,activity)}
    recorded=[]
    def no_native_solve(m,p,ledger,*,detail,**kwargs):
        recorded.append((detail["target"],detail["direction"],m.getVarByName("rev").LB,m.getVarByName("rev").UB))
        # These probes really are infeasible at C=1. a supplies the task and
        # both neutral reactions would require a second active bit.
        return {"status":"infeasible","objective":None,"best_bound":None,
                "native_sec":0.,"wall_sec":0.,"has_incumbent":False}
    monkeypatch.setattr(target_module,"solve_logged",no_native_solve)
    result=target_module.run_target(case,policy,None,absolute_ceiling=1,method="reaction_enum",initial=initial)
    assert result["union_closed"] and result["a_minus"]==["a"]
    assert recorded==[("a",0,-10.,10.),("rev",-1,-10.,-1e-5),
                      ("rev",1,1e-5,10.),("x",1,-10.,10.)]
