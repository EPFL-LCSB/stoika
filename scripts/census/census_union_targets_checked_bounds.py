"""Union queries with checked native bounds and reliable state restoration.

The native model, harvest and audit are shared with the frozen-model backend;
the target logic does not manufacture a certified minimum. All optimisations
consume an explicitly supplied phase ledger.
"""
from __future__ import annotations
import math
import time
import gurobipy as gp
from gurobipy import GRB
from census_union import audit_witness, build_activity_model, harvest, solve_logged
from stoika.analysis.parsimony.reaction_activity.coverage_proof import zero_unseen_coverage_proven

METHODS = ("membership", "expansion", "max_coverage", "hybrid", "reaction_enum", "enumeration")


def minimum_bracket(prepared, n_counted):
    """An incumbent is an upper bound, never a minimum without its certificate."""
    w = prepared.get("witness")
    upper = len(w["support"]) if w and w["audit"]["valid"] else None
    bound = prepared.get("best_bound")
    eligible = prepared.get("status") in {"optimal", "time_limit", "interrupted", "node_limit"}
    lower = max(0, math.ceil(bound - 1e-6)) if eligible and bound is not None and math.isfinite(bound) else 0
    if lower > n_counted or upper is not None and lower > upper:
        raise ValueError("inconsistent minimum bracket")
    return {"lower": lower, "upper": upper, "certified": bool(prepared.get("certified")),
            "feasible": upper is not None, "infeasible": prepared.get("status") == "infeasible"}


def enclose_relative_union(inner, outer, *, lower, upper, slack):
    """Containment gives inner positives and outer exclusions, in that order."""
    if lower < 0 or upper < lower or slack < 0:
        raise ValueError("invalid minimum bracket or slack")
    if inner["absolute_ceiling"] != lower + slack or outer["absolute_ceiling"] != upper + slack:
        raise ValueError("targets do not match the minimum bracket")
    if inner["case_id"] != outer["case_id"] or inner["counted"] != outer["counted"]:
        raise ValueError("different families/counting universes")
    if inner.get("invalid") or outer.get("invalid"):
        raise ValueError("invalid target evidence")
    lo, hi = set(inner["a_minus"]), set(outer["a_plus"])
    if not lo <= hi:
        raise ValueError("contradictory union bounds")
    return {"case_id": inner["case_id"], "minimum_lower": lower, "minimum_upper": upper,
            "slack": slack, "a_minus": sorted(lo), "a_plus": sorted(hi),
            "unresolved": sorted(hi-lo), "union_closed": lo == hi,
            "minimum_closed": lower == upper,
            "scope": "positive evidence at L+m; negative evidence at U+m"}


def run_target(case, policy, ledger, *, absolute_ceiling, method, initial=None,
               backend=None, budget_sec=20., per_call_sec=5., call_cap=96):
    if method not in METHODS or not isinstance(absolute_ceiling, int) or absolute_ceiling < 0:
        raise ValueError("invalid union method or absolute ceiling")
    t0 = time.perf_counter()
    J = set(case.counted)
    seen, absent, attempted = set(), set(), set()
    witnesses, queries, events, support_keys = [], [], [], set()
    terminal, family_closed, empty, invalid = "unresolved", False, False, False
    closure_sec = None
    def audit(w):
        return (audit_witness(case,policy,w["flux"],w["activity"],k_star=0,slack=absolute_ceiling)
                if backend is None else backend.audit(case,policy,w,k_star=0,slack=absolute_ceiling))
    def event(evidence):
        events.append({"elapsed_sec":time.perf_counter()-t0,"solver_calls":len(queries),
                       "seen":sorted(seen),"absent":sorted(absent),"evidence":evidence})
    def accept(w):
        nonlocal seen
        a = audit(w)
        if not a["valid"] or set(w["support"]) != set(a["support"]) or set(w["support"]) & absent:
            return False
        key = frozenset(w["support"])
        if key not in support_keys:
            witnesses.append(w);support_keys.add(key)
        seen |= set(w["support"])
        return True
    # A point outside the ceiling is simply unusable as a seed. No false claim
    # that an upper-target point is feasible in the lower-target family.
    if initial is not None and len(initial["support"]) <= absolute_ceiling:
        if not accept(initial):
            raise ValueError("initial witness failed full revalidation")
        event("shared feasible witness within absolute ceiling")
    with gp.Env(empty=True) as env:
        env.setParam("OutputFlag",0);env.start()
        builder = build_activity_model if backend is None else backend.build
        m,v,z = builder(case,policy,env,k_star=0,slack=absolute_ceiling)
        try:
            if witnesses:
                if backend is not None:backend.warm_start(m,witnesses[0])
                for j in v:v[j].Start = witnesses[0]["flux"][j]
                for j in z:z[j].Start = witnesses[0]["activity"][j]
            def query(mode, target=None, direction=None):
                # Gurobi attribute changes are lazy. Flush restoration before
                # reading bounds or constructing a subsequent direction probe.
                m.update()
                for j in v:
                    lb,ub=case.reactions[j][1:]
                    if mode=="reaction_enum" and j==target:
                        if direction==0:lb,ub=0.,0.
                        elif direction==-1:ub=-policy.activity_eps
                        else:lb=policy.activity_eps
                    if not math.isclose(v[j].LB,lb,rel_tol=0.,abs_tol=1e-12) or not math.isclose(v[j].UB,ub,rel_tol=0.,abs_tol=1e-12):
                        raise RuntimeError("query changed the flux family: "+j)
                for j in z:
                    expected=1. if mode=="membership" and j==target else 0.
                    if z[j].LB!=expected or z[j].UB!=1.:raise RuntimeError("query changed the activity bounds: "+j)
                left = budget_sec-(time.perf_counter()-t0)
                q = solve_logged(m,policy,ledger,stage="publication_union_"+method,
                    case_id=case.case_id,limit=min(max(0.,left),per_call_sec),
                    detail={"absolute_ceiling":absolute_ceiling,"mode":mode,
                            "target":target,"direction":direction,"seed":policy.seed})
                q.update(mode=mode,target=target,direction=direction,gain=[],certificate=None)
                queries.append(q)
                return q
            def get_witness():
                return (harvest(case,policy,v,z,k_star=0,slack=absolute_ceiling) if backend is None else
                        backend.harvest(case,policy,m,v,z,k_star=0,slack=absolute_ceiling))
            if not witnesses:
                m.setObjective(0.,GRB.MINIMIZE)
                q = query("target_feasibility")
                if q["status"] == "infeasible":
                    absent |= J;empty = True;family_closed = True;terminal = "empty_family"
                    q["certificate"] = "absolute_ceiling_family_infeasible"
                elif m.SolCount:
                    w = get_witness()
                    if accept(w):q["gain"] = sorted(seen)
                    else:q["rejected_witness"] = w;invalid = True;terminal = "invalid_witness"
                else:terminal = "unresolved_target_feasibility"
                event(q["certificate"] or terminal)
            seed_support = set(seen)
            flip_plan = []
            direction_status = {}
            if method == "reaction_enum" and witnesses:
                seed_support = set(witnesses[0]["support"])
                for j in sorted(J):
                    if j in seed_support:flip_plan.append((j,0))
                    else:
                        lb,ub = case.reactions[j][1:]
                        ds = ([-1] if lb <= -policy.activity_eps else []) + ([1] if ub >= policy.activity_eps else [])
                        direction_status[j] = {d:None for d in ds}
                        if not ds:absent.add(j)
                        flip_plan.extend((j,d) for d in ds)
            def cut(s):
                m.addConstr(gp.quicksum(1-z[j] if j in s else z[j] for j in case.counted)>=1)
            if method == "enumeration" and witnesses:cut(seed_support)
            while witnesses and not empty and not invalid:
                residual = J-seen-absent
                if not residual and closure_sec is None:closure_sec = time.perf_counter()-t0
                if not residual and method != "enumeration":terminal = "union_closed";break
                remaining = budget_sec-(time.perf_counter()-t0)
                if remaining <= 0 or len(queries) >= call_cap:terminal = "budget";break
                mode = "max_coverage" if method == "hybrid" and len(queries)<2 else "membership" if method=="hybrid" else method
                row,target,direction,old_bounds = None,None,None,None
                if mode == "membership":
                    candidates = sorted(residual-attempted)
                    if not candidates:terminal = "unresolved_membership";break
                    target = candidates[0];attempted.add(target);z[target].LB = 1.
                    m.setObjective(0.,GRB.MINIMIZE)
                elif mode == "reaction_enum":
                    if not flip_plan:terminal = "state_flip_plan_complete";break
                    target,direction = flip_plan.pop(0)
                    m.update()
                    old_bounds = (v[target].LB,v[target].UB)
                    if direction == 0:v[target].LB = 0.;v[target].UB = 0.
                    elif direction == -1:v[target].UB = -policy.activity_eps
                    else:v[target].LB = policy.activity_eps
                    m.setObjective(0.,GRB.MINIMIZE)
                elif mode == "expansion":
                    row = m.addConstr(gp.quicksum(z[j] for j in residual)>=1)
                    m.setObjective(0.,GRB.MINIMIZE)
                elif mode == "max_coverage":m.setObjective(gp.quicksum(z[j] for j in residual),GRB.MAXIMIZE)
                else:m.setObjective(0.,GRB.MINIMIZE)
                q = query(mode,target,direction)
                if q["status"] == "infeasible":
                    if mode == "membership":absent.add(target);q["certificate"] = "membership_infeasible"
                    elif mode == "reaction_enum":
                        if direction != 0:
                            direction_status[target][direction] = "infeasible"
                            if all(s=="infeasible" for s in direction_status[target].values()):
                                absent.add(target);q["certificate"] = "all_activity_directions_infeasible"
                        else:q["certificate"] = "inactivation_infeasible_not_union_absence"
                    elif mode in {"expansion","enumeration"}:
                        absent |= residual;family_closed = mode=="enumeration"
                        q["certificate"] = "family_exhausted" if family_closed else "unseen_expansion_infeasible"
                    else:invalid=True;terminal="invalid_unchanged_family_infeasibility"
                elif m.SolCount:
                    w = get_witness();before = set(seen)
                    extra_valid = ((mode!="membership" or target in w["support"]) and
                        (mode!="reaction_enum" or direction==0 and target not in w["support"] or
                         direction in {-1,1} and direction*w["flux"][target]>=policy.activity_eps-10*policy.feasibility_tol) and
                        (mode!="expansion" or bool(set(w["support"])-seen)))
                    if not extra_valid or not accept(w):
                        q["rejected_witness"] = w;invalid=True;terminal="invalid_witness"
                    else:
                        q["gain"] = sorted(seen-before)
                        if mode=="enumeration":cut(set(w["support"]))
                        if mode=="reaction_enum" and direction != 0:direction_status[target][direction]="feasible"
                if mode=="max_coverage" and not invalid:
                    zero = zero_unseen_coverage_proven(status=q["status"],best_bound=q["best_bound"],
                                                       n_unseen=len(residual),sense="max_active")
                    if zero and q["gain"]:invalid=True;terminal="invalid_coverage_bound"
                    elif zero:absent |= residual;q["certificate"]="global_coverage_bound_below_one"
                    elif not q["gain"] and method!="hybrid":terminal="zero_gain_without_bound"
                if old_bounds is not None:v[target].LB,v[target].UB = old_bounds
                elif target is not None:z[target].LB = 0.
                if row is not None:m.remove(row)
                m.update()
                event(q["certificate"] or ("validated_witness" if q["gain"] else q["status"]))
                if invalid or terminal=="zero_gain_without_bound":break
                if family_closed:terminal="family_closed";break
                if mode in {"expansion","enumeration"} and not q["has_incumbent"] and q["status"]!="infeasible":
                    terminal="unresolved:"+q["status"];break
        finally:m.dispose()
    residual = J-seen-absent
    closed = not residual and not invalid
    if closed and closure_sec is None:closure_sec=time.perf_counter()-t0
    return {"case_id":case.case_id,"counted":sorted(J),"method":method,"seed":policy.seed,
            "absolute_ceiling":absolute_ceiling,"a_minus":sorted(seen),"a_plus":sorted(J-absent),
            "excluded":sorted(absent),"unresolved":sorted(residual),"union_closed":closed,
            "family_closed":family_closed,"empty_family":empty,"invalid":invalid,"terminal":terminal,
            "union_closure_sec":closure_sec,"wall_sec":time.perf_counter()-t0,
            "native_sec":sum(q["native_sec"] for q in queries),"solver_calls":len(queries),
            "n_witnesses":len(witnesses),"witnesses":witnesses,"queries":queries,"events":events,
            "certificate_scope":"absolute-ceiling family under declared model and numerical policy"}
