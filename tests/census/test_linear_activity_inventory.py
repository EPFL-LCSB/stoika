"""The formulation switch must preserve base thermodynamics without optimising."""
from pathlib import Path
import sys
import gurobipy as gp

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"scripts/census"))
from census_reference import Case
from census_linear_activity import LinearActivityBackend,LinearNumericalPolicy
from census_union_thermo import digest


def test_linear_activity_removes_only_activity_indicators():
    case=Case("inventory",{"r":({},-3.,7.)},("r",),("r",1.))
    data={"name":"inventory","variables":[{"name":"r","lb":-3.,"ub":7.,"type":"continuous"},
        {"name":"direction","lb":0.,"ub":1.,"type":"binary"}],"constraints":[],
        "indicators":[{"name":"TD_FEAS_kept","expression":{"r":1.},"binary_variable":"direction",
            "active_value":1,"sense":">=","rhs":0.}]}
    data["sha256"]=digest(data)
    policy=LinearNumericalPolicy(activity_eps=1e-5)
    with gp.Env(empty=True) as env:
        env.setParam("OutputFlag",0);env.start()
        m,v,z=LinearActivityBackend(data,arm="tfa").build(case,policy,env)
        assert [c.GenConstrName for c in m.getGenConstrs()]==["TD_FEAS_kept"]
        # Check the allowed intervals directly for every exclusive direction.
        lower=m.getConstrByName("linear_activity_lower_r");upper=m.getConstrByName("linear_activity_upper_r")
        f=m.getVarByName("f_r");b=m.getVarByName("b_r")
        assert m.getCoeff(lower,v["r"])==m.getCoeff(upper,v["r"])==1.
        for fv,bv,expected in [(0,0,(0.,0.)),(1,0,(1e-5,7.)),(0,1,(-3.,-1e-5))]:
            lb=lower.RHS-m.getCoeff(lower,f)*fv-m.getCoeff(lower,b)*bv
            ub=upper.RHS-m.getCoeff(upper,f)*fv-m.getCoeff(upper,b)*bv
            assert (lb,ub)==expected
        m.dispose()
