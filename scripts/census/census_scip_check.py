"""Independent SCIP compilation of selected frozen CENSUS targets."""
from __future__ import annotations
import math
import time
from census_union_thermo import FrozenUnionBackend


def solve_scip(data,case,policy,ledger,*,limit,ceiling=None,target=None):
    from pyscipopt import Model,quicksum
    m = Model("census_independent")
    m.hideOutput()
    settings = {"limits/time":float(limit),"parallel/maxnthreads":1,
                "randomization/randomseedshift":policy.seed,"numerics/feastol":policy.feasibility_tol,
                "numerics/epsilon":1e-12,"numerics/sumepsilon":1e-12,
                "limits/gap":0.,"limits/absgap":0.}
    for name,value in settings.items():m.setParam(name,value)
    types = {"continuous":"C","binary":"B","integer":"I"}
    x = {v["name"]:m.addVar(v["name"],vtype=types[v["type"]],lb=v["lb"],ub=v["ub"])
         for v in data["variables"]}
    def expr(c):return quicksum(value*x[j] for j,value in c["expression"].items())
    for c in data["constraints"]:
        e = expr(c)
        if c["lb"] is not None and c["lb"]==c["ub"]:m.addCons(e==c["lb"],name=c["name"])
        else:
            if c["lb"] is not None:m.addCons(e>=c["lb"],name=c["name"]+"__lb")
            if c["ub"] is not None:m.addCons(e<=c["ub"],name=c["name"]+"__ub")
    for c in data["indicators"]:
        e = expr(c);b = x[c["binary_variable"]]
        if c["sense"] in {"<=","=="}:m.addConsIndicator(e<=c["rhs"],binvar=b,activeone=bool(c["active_value"]),name=c["name"]+"__le")
        if c["sense"] in {">=","=="}:m.addConsIndicator(-e<=-c["rhs"],binvar=b,activeone=bool(c["active_value"]),name=c["name"]+"__ge")
    z = {j:m.addVar("active_"+j,vtype="B") for j in case.counted}
    for j in case.counted:
        lb,ub = case.reactions[j][1:]
        f = m.addVar("activity_forward_"+j,vtype="B",ub=float(ub>=policy.activity_eps))
        b = m.addVar("activity_backward_"+j,vtype="B",ub=float(lb<=-policy.activity_eps))
        m.addCons(z[j]==f+b)
        m.addConsIndicator(x[j]<=0.,binvar=z[j],activeone=False)
        m.addConsIndicator(-x[j]<=0.,binvar=z[j],activeone=False)
        m.addConsIndicator(-x[j]<=-policy.activity_eps,binvar=f)
        m.addConsIndicator(x[j]<=-policy.activity_eps,binvar=b)
    card = quicksum(z.values())
    if ceiling is None:m.setObjective(card,"minimize")
    else:
        m.addCons(card<=ceiling);m.setObjective(0.,"minimize")
        if target is not None:m.addCons(z[target]==1)
    t0 = time.perf_counter()
    with ledger.call(stage="publication_scip",kind="milp",detail={"case":case.case_id,"ceiling":ceiling,"target":target}) as rec:
        m.optimize()
        status = str(m.getStatus())
        sol = m.getBestSol()
        bound = float(m.getDualbound());bound = bound if math.isfinite(bound) and abs(bound)<1e19 else None
        objective = float(m.getSolObjVal(sol)) if sol is not None else None
        rec.done(status=status,runtime_sec=float(m.getSolvingTime()),objective=objective,
                 best_bound=bound,solver="SCIP",native_settings={k:m.getParam(k) for k in settings})
    w = None
    if sol is not None:
        flux = {j:float(m.getSolVal(sol,x[j])) for j in case.reactions}
        activity = {j:float(m.getSolVal(sol,z[j])) for j in case.counted}
        w = {"flux":flux,"activity":activity,"support":sorted(j for j in activity if activity[j]>.5),
             "base_primals":{j:float(m.getSolVal(sol,v)) for j,v in x.items()},"base_problem_sha256":data["sha256"]}
        w["audit"] = FrozenUnionBackend(data,arm="independent_scip").audit(case,policy,w,
                            k_star=0 if ceiling is not None else None,slack=ceiling or 0)
    out = {"case_id":case.case_id,"solver":"SCIP","status":status,"best_bound":bound,"objective":objective,
           "absolute_ceiling":ceiling,"target":target,"native_sec":float(m.getSolvingTime()),
           "wall_sec":time.perf_counter()-t0,"witness":w,
           "certified_minimum":bool(ceiling is None and status=="optimal" and w and w["audit"]["valid"] and
                                    bound is not None and len(w["support"])-1+1e-6<bound<=len(w["support"])+1e-6),
           "valid_membership":bool(ceiling is not None and w and w["audit"]["valid"] and (target is None or target in w["support"])),
           "excluded":bool(ceiling is not None and status=="infeasible")}
    m.freeProb()
    return out
