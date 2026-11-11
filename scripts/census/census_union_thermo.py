#!/usr/bin/env python
"""Frozen solver-agnostic FBA/TFA problems for the shared direct-union loop.

No optimization is performed during freezing or auditing. Every base variable,
linear row and indicator is retained and rechecked, including log concentrations,
Gibbs energies, shared uncertainty and directional flux variables. Unsupported
constraint types are refused rather than silently omitted.
"""
from __future__ import annotations

from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path
import time

import gurobipy as gp
from gurobipy import GRB

from census_reference import Case
from census_union import add_activity_layer, audit_witness, harvest

REPO = Path(__file__).resolve().parents[2]


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def freeze_problem(problem):
    if problem.sos_constraints:
        raise ValueError("SOS constraints are not supported by this qualification")
    def finite_bound(x):
        return float(x) if math.isfinite(x) else None
    data = {"name": problem.name,
            "variables": [{"name": v.name, "lb": finite_bound(v.lb), "ub": finite_bound(v.ub), "type": v.type}
                          for v in problem.variables],
            "constraints": [{"name": c.name, "expression": dict(c.expression),
                             "lb": finite_bound(c.lb), "ub": finite_bound(c.ub)} for c in problem.constraints],
            "indicators": [asdict(c) for c in problem.indicator_constraints]}
    names = [v["name"] for v in data["variables"]]
    if len(set(names)) != len(names):
        raise ValueError("duplicate base variables")
    for row in data["constraints"] + data["indicators"]:
        if set(row["expression"]) - set(names):
            raise ValueError(f"unknown variables in {row['name']}")
    data["sha256"] = digest(data)
    return data


def audit_frozen_problem(data, primals, *, tolerance=1e-8, integrality_tolerance=1e-8):
    names = {v["name"] for v in data["variables"]}
    if set(primals) != names or any(not math.isfinite(x) for x in primals.values()):
        return {"valid": False, "failures": ["missing or nonfinite base primals"]}
    failures, worst_rows = [], []
    max_bound, max_integer, max_row = 0., 0., 0.
    by_kind = {}
    for v in data["variables"]:
        x = primals[v["name"]]
        error = max(0., (v["lb"] - x) if v["lb"] is not None else 0.,
                    (x - v["ub"]) if v["ub"] is not None else 0.)
        max_bound = max(max_bound, error)
        if v["type"] in {"binary", "integer"}:
            max_integer = max(max_integer, abs(x-round(x)))
        if error > tolerance:
            worst_rows.append({"name":v["name"], "kind":"bound", "violation":error})
    active_indicators = 0
    for row in data["constraints"] + data["indicators"]:
        if "binary_variable" in row:
            if abs(primals[row["binary_variable"]] - row["active_value"]) > integrality_tolerance:
                continue
            active_indicators += 1
            lb = row["rhs"] if row["sense"] in {">=", "=="} else None
            ub = row["rhs"] if row["sense"] in {"<=", "=="} else None
        else:
            lb, ub = row["lb"], row["ub"]
        lhs = math.fsum(float(c)*primals[j] for j,c in row["expression"].items())
        error = max(0., lb-lhs if lb is not None else 0., lhs-ub if ub is not None else 0.)
        max_row = max(max_row, error)
        kind = next((k for k in ("GIBBS", "TD_FEAS", "CC_", "stoich", "NET_FLUX", "USE_SUM")
                     if row["name"].startswith(k)), "other")
        by_kind[kind] = max(by_kind.get(kind,0.), error)
        if error > tolerance:
            worst_rows.append({"name":row["name"], "kind":kind, "violation":error})
    if max_bound > tolerance: failures.append("base variable bounds")
    if max_integer > integrality_tolerance: failures.append("base integrality")
    if max_row > tolerance: failures.append("base linear or indicator constraints")
    return {"valid": not failures, "failures":failures, "n_variables":len(names),
            "n_linear_rows":len(data["constraints"]), "n_active_indicators":active_indicators,
            "max_bound_violation":max_bound, "max_integrality_error":max_integer,
            "max_row_violation":max_row, "max_violation_by_row_kind":by_kind,
            "worst_violations":sorted(worst_rows,key=lambda r:r["violation"],reverse=True)[:12],
            "absolute_tolerance":tolerance}


class FrozenUnionBackend:
    def __init__(self, data, *, arm):
        self.data = data
        self.arm = arm
        if digest({k:v for k,v in data.items() if k != "sha256"}) != data["sha256"]:
            raise ValueError("frozen problem digest mismatch")
        self.certificate_scope = f"fixed {arm.upper()} family; full frozen-primal audit; numerical solver certificates"

    def build(self, case, policy, env, *, k_star=None, slack=0):
        m = gp.Model(self.data["name"], env=env)
        types = {"continuous":GRB.CONTINUOUS,"binary":GRB.BINARY,"integer":GRB.INTEGER}
        x = {v["name"]:m.addVar(name=v["name"],lb=v["lb"] if v["lb"] is not None else -GRB.INFINITY,
                                ub=v["ub"] if v["ub"] is not None else GRB.INFINITY,vtype=types[v["type"]])
             for v in self.data["variables"]}
        m.update()
        def expression(row):
            return gp.LinExpr(list(row["expression"].values()), [x[j] for j in row["expression"]])
        for c in self.data["constraints"]:
            e = expression(c)
            if c["lb"] is not None and c["lb"] == c["ub"]:
                m.addConstr(e == c["lb"],name=c["name"])
            else:
                if c["lb"] is not None: m.addConstr(e >= c["lb"],name=c["name"]+"__lb")
                if c["ub"] is not None: m.addConstr(e <= c["ub"],name=c["name"]+"__ub")
        senses = {"<=":GRB.LESS_EQUAL,">=":GRB.GREATER_EQUAL,"==":GRB.EQUAL}
        for c in self.data["indicators"]:
            m.addGenConstrIndicator(x[c["binary_variable"]],c["active_value"],expression(c),
                                    senses[c["sense"]],c["rhs"],name=c["name"])
        v = {j:x[j] for j in case.reactions}
        return add_activity_layer(case,policy,m,v,k_star=k_star,slack=slack)

    def audit(self, case, policy, witness, *, k_star=None, slack=0):
        audit = audit_witness(case,policy,witness["flux"],witness["activity"],k_star=k_star,slack=slack)
        base = audit_frozen_problem(self.data,witness.get("base_primals",{}),
                                    tolerance=10*policy.feasibility_tol,
                                    integrality_tolerance=10*policy.integrality_tol)
        audit["full_problem"] = base
        if witness.get("base_problem_sha256") != self.data["sha256"]:
            audit["failures"].append("witness belongs to a different frozen problem")
        if not base["valid"]: audit["failures"].extend(base["failures"])
        if any(witness.get("base_primals",{}).get(j) != v for j,v in witness["flux"].items()):
            audit["failures"].append("flux projection does not match base primals")
        audit["valid"] = not audit["failures"]
        return audit

    def harvest(self, case, policy, m, v, z, *, k_star=None, slack=0):
        w = harvest(case,policy,v,z,k_star=k_star,slack=slack)
        w["base_primals"] = {v["name"]:float(m.getVarByName(v["name"]).X) for v in self.data["variables"]}
        w["base_problem_sha256"] = self.data["sha256"]
        w["audit"] = self.audit(case,policy,w,k_star=k_star,slack=slack)
        return w

    def warm_start(self, m, witness):
        for j,value in witness["base_primals"].items():
            m.getVarByName(j).Start = value


def build_metabolic_problem(model_id, carbon, *, arm, growth_floor=.05, flux_cap=100.):
    """No FVA, optimization or thermodynamic relaxation is hidden in preparation."""
    from stoika.io import load_model
    from stoika.model_setup.thermo_setup import setup_thermo_model, ThermoSetupConfig
    from stoika.optim.problem_builder import ProblemBuilder
    from stoika.utils.model_bounds import clamp_loaded_bounds
    paths = {"core":"models/e_coli/e_coli_core/model.json", "iML1515":"models/e_coli/iML1515/model.json"}
    biomass = "BIOMASS_Ecoli_core_w_GAM" if model_id=="core" else "BIOMASS_Ec_iML1515_core_75p37M"
    inputs = [paths[model_id],"data/media/e_coli/m9_glucose.json"]
    t0 = time.perf_counter()
    model = load_model(str(REPO/paths[model_id]))
    clamp_loaded_bounds(model,lower_clamp=-flux_cap,upper_clamp=flux_cap)
    # A literal exchange-bound policy, identical on both arms. Use only the
    # inorganic exchanges present in each model; never silently open organics.
    cofactors = {"EX_btn_e", "EX_cbl1_e", "EX_thm_e"}
    available = {r.id for r in model.reactions}
    medium = json.loads((REPO/inputs[1]).read_text())["exchange_constraints"]
    entries = {x["reaction_id"]:x for x in medium} if isinstance(medium,list) else medium
    for r in model.reactions:
        if getattr(r,"is_exchange",False) or r.id.startswith("EX_"):
            r.lower_bound = 0.
            r.upper_bound = min(flux_cap,max(0.,r.upper_bound))
            if r.id in entries and r.id != "EX_glc__D_e":
                e = entries[r.id]
                r.lower_bound = max(-flux_cap,float(e["lower_bound"]))
                r.upper_bound = min(flux_cap,float(e["upper_bound"]))
                if r.id in cofactors:
                    r.lower_bound = -1e-4
    uptake = "EX_glc__D_e" if carbon=="glucose" else "EX_ac_e"
    if uptake not in available: raise ValueError("carbon source absent")
    model.reactions.get_by_id(uptake).lower_bound = -10. if carbon=="glucose" else -30.
    model.reactions.get_by_id(biomass).lower_bound = growth_floor
    if arm == "tfa":
        inputs += ["models/e_coli/iML1515/thermo.json","models/e_coli/e_coli_core/compartments.json","models/e_coli/iML1515/lexicon.csv"]
        setup = setup_thermo_model(model,config=ThermoSetupConfig(
            thermo_data_filepath=REPO/inputs[2],compartment_data_filepath=REPO/inputs[3],
            lexicon_filepath=REPO/inputs[4],strict_compartment_coverage=True))
        tm = setup.thermo_model
        info = dict(setup.thermo_instance)
        if info["instance_class"] != "tfba": raise ValueError("not a thermodynamic instance")
        problem = ProblemBuilder().build_tfba_problem(tm,formulation="indicator")
        model = tm
    elif arm == "fba":
        problem = ProblemBuilder().build_fba_problem(model,representation="signed_net")
        info = {"instance_class":"fba","n_reactions_with_dg":0}
    else:
        raise ValueError(arm)
    frozen = freeze_problem(problem)
    n_gibbs = sum(c["name"].startswith("GIBBS_") for c in frozen["constraints"])
    if arm == "tfa" and n_gibbs <= 0: raise ValueError("TFA without Gibbs rows")
    reactions = {r.id:({m.id:float(c) for m,c in r.metabolites.items()},float(r.lower_bound),float(r.upper_bound))
                 for r in model.reactions}
    annotations = {r.id:{"name":r.name,"subsystem":getattr(r,"subsystem","") or "",
                         "boundary":bool(getattr(r,"is_exchange",False) or r.id.startswith("EX_")),
                         "has_dg":bool((getattr(r,"thermo",{}) or {}).get("is_thermo_calculated",False))}
                   for r in model.reactions}
    return frozen, reactions, (biomass,growth_floor), annotations, {
        **info,"model_id":model_id,"carbon":carbon,"arm":arm,"growth_floor":growth_floor,
        "flux_cap":flux_cap,"organic_cofactor_uptake_cap":1e-4,"build_sec":time.perf_counter()-t0,"n_gibbs_rows":n_gibbs,
        "n_variables":len(frozen["variables"]),"n_constraints":len(frozen["constraints"]),
        "n_indicators":len(frozen["indicators"]),
        "source_sha256":{p:hashlib.sha256((REPO/p).read_bytes()).hexdigest() for p in inputs},
        "dg_direction_margin":0.,"formulation":"native_indicators" if arm=="tfa" else "signed_net"}
