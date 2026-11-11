"""Explicit linear two-way activity; no activity indicator reformulation."""
import math
import gurobipy as gp
from census_activity_numerics import NormalisedActivityBackend
from census_reference import NumericalPolicy
from census_union_thermo import FrozenUnionBackend


class LinearNumericalPolicy(NumericalPolicy):
    def apply(self,model,time_limit):
        super().apply(model,time_limit)
        model.Params.IntegralityFocus=1

    def read_back(self,model):
        return {**super().read_back(model),"IntegralityFocus":model.Params.IntegralityFocus}


class LinearActivityBackend(NormalisedActivityBackend):
    def __init__(self,data,*,arm,initial=None):
        super().__init__(data,arm=arm)
        self.initial=initial
        self.certificate_scope="Explicit linear two-way net activity, bounded native fluxes, full primal and direction audit"
        names={v["name"] for v in data["variables"]}
        if any(("f_"+j in names or "b_"+j in names or "active["+j+"]" in names) for j in names):
            raise ValueError("activity helper name collision")

    def build(self,case,policy,env,*,k_star=None,slack=0):
        m,v,z=FrozenUnionBackend.build(self,case,policy,env,k_star=k_star,slack=slack)
        helper_names={z[j].VarName for j in case.counted}|{"f_"+j for j in case.counted}|{"b_"+j for j in case.counted}
        remove=[]
        for constraint in m.getGenConstrs():
            binary,*_=m.getGenConstrIndicator(constraint)
            if binary.VarName in helper_names:remove.append(constraint)
        if len(remove)!=3*len(case.counted):raise RuntimeError("activity indicator inventory changed")
        m.remove(remove)
        for j in case.counted:
            lb,ub=case.reactions[j][1:];f=m.getVarByName("f_"+j);b=m.getVarByName("b_"+j)
            m.addConstr(v[j]>=policy.activity_eps*f+lb*b,name="linear_activity_lower_"+j)
            m.addConstr(v[j]<=ub*f-policy.activity_eps*b,name="linear_activity_upper_"+j)
        if k_star is not None and self.minimum_lower is not None:
            m.addConstr(gp.quicksum(z.values())>=self.minimum_lower,name="qualified_cardinality_lower_bound")
        m.update()
        if k_star is None and self.initial is not None:
            self.warm_start(m,self.initial)
            for j in v:v[j].Start=self.initial["flux"][j]
            for j in z:z[j].Start=self.initial["activity"][j]
        return m,v,z

    def audit(self,case,policy,witness,*,k_star=None,slack=0):
        result=super().audit(case,policy,witness,k_star=k_star,slack=slack)
        error=0.
        for j,values in witness.get("activity_directions",{}).items():
            lb,ub=case.reactions[j][1:];f,b=values["f"],values["b"];flux=witness["flux"][j]
            error=max(error,policy.activity_eps*f+lb*b-flux,flux-ub*f+policy.activity_eps*b)
        result["linear_activity_max_violation"]=error
        if error>10*policy.feasibility_tol:
            result["failures"].append("explicit linear activity row violation");result["valid"]=False
        return result
