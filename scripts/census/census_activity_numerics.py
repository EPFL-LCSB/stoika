"""Equivalent normalised activity indicators and an explicit proved lower bound."""
import math
import gurobipy as gp
from census_union import harvest
from census_union_thermo import FrozenUnionBackend


class NormalisedActivityBackend(FrozenUnionBackend):
    def __init__(self,data,*,arm):
        super().__init__(data,arm=arm)
        self.minimum_lower=None
        self.certificate_scope += "; normalised equivalent activity indicators and qualified cardinality lower bound"

    def build(self,case,policy,env,*,k_star=None,slack=0):
        m,v,z=super().build(case,policy,env,k_star=k_star,slack=slack)
        for j in case.counted:
            m.addGenConstrIndicator(m.getVarByName("f_"+j),True,v[j]/policy.activity_eps>=1.,name="normalised_forward_"+j)
            m.addGenConstrIndicator(m.getVarByName("b_"+j),True,v[j]/policy.activity_eps<=-1.,name="normalised_backward_"+j)
            m.addGenConstrIndicator(z[j],False,v[j]/policy.activity_eps==0.,name="normalised_inactive_"+j)
        if k_star is not None and self.minimum_lower is not None:
            m.addConstr(gp.quicksum(z.values())>=self.minimum_lower,name="qualified_cardinality_lower_bound")
        m.update()
        return m,v,z

    def harvest(self,case,policy,m,v,z,*,k_star=None,slack=0):
        w=harvest(case,policy,v,z,k_star=k_star,slack=slack)
        w["base_primals"]={var["name"]:float(m.getVarByName(var["name"]).X) for var in self.data["variables"]}
        w["base_problem_sha256"]=self.data["sha256"]
        w["activity_directions"]={j:{d:float(m.getVarByName(d+"_"+j).X) for d in ["f","b"]} for j in case.counted}
        w["qualified_minimum_lower"]=self.minimum_lower
        w["audit"]=self.audit(case,policy,w,k_star=k_star,slack=slack)
        return w

    def audit(self,case,policy,witness,*,k_star=None,slack=0):
        result=super().audit(case,policy,witness,k_star=k_star,slack=slack)
        directions=witness.get("activity_directions",{})
        failures=[]
        tol=10*policy.feasibility_tol
        if set(directions)!=set(case.counted):failures.append("missing activity direction primals")
        else:
            for j,values in directions.items():
                if set(values)!={"f","b"} or not all(math.isfinite(v) for v in values.values()):
                    failures.append("invalid activity direction primals");continue
                f,b=values["f"],values["b"]
                if any(x < -tol or x > 1+tol or abs(x-round(x))>10*policy.integrality_tol for x in [f,b]):
                    failures.append("invalid activity direction binary")
                if abs(witness["activity"][j]-f-b)>tol:failures.append("activity directions do not sum to the activity bit")
                if f>.5 and witness["flux"][j]<policy.activity_eps-tol:failures.append("forward activity violates the floor")
                if b>.5 and witness["flux"][j]>-policy.activity_eps+tol:failures.append("backward activity violates the floor")
        lower=witness.get("qualified_minimum_lower")
        if lower is not None and len(witness["support"])<lower:failures.append("witness below the qualified cardinality lower bound")
        result["activity_direction_audit"]={"valid":not failures,"failures":sorted(set(failures))}
        if failures:result["failures"].extend(sorted(set(failures)));result["valid"]=False
        return result

    def warm_start(self,m,witness):
        super().warm_start(m,witness)
        for j,values in witness["activity_directions"].items():
            for d,value in values.items():m.getVarByName(d+"_"+j).Start=value
