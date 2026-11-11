"""Declared robustness variants and nongrowing task models; no optimisation."""
from __future__ import annotations
import copy
import hashlib
import json
import time
from dataclasses import replace
from pathlib import Path
from census_reference import Case
from census_union_thermo import FrozenUnionBackend, digest, freeze_problem

REPO = Path(__file__).resolve().parents[2]


def redigest(data):
    data.pop("sha256",None)
    data["sha256"] = digest(data)
    return data


def strict_dg(data, margin):
    if margin <= 0:raise ValueError("strict direction margin must be positive")
    out = copy.deepcopy(data)
    n = 0
    for c in out["indicators"]:
        if c["name"].startswith("TD_FEAS_F_"):
            c["rhs"] = -margin;n += 1
        elif c["name"].startswith("TD_FEAS_B_"):
            c["rhs"] = margin;n += 1
    if not n:raise ValueError("no thermodynamic direction indicators")
    out["name"] += "_strict_dg"
    return redigest(out)


def add_loopless(data, case, annotations, margin=1.):
    """Unbounded row-space energies prohibit directed internal circulation.

    No activity floor on background reactions. Boundary and task reactions are
    excluded; potentials and energies are separating certificates, not data.
    """
    if margin <= 0:raise ValueError("loopless margin must be positive")
    out = copy.deepcopy(data)
    internal = [j for j in case.reactions if not annotations[j]["boundary"] and j != case.requirement[0]]
    mets = sorted({met for j in internal for met in case.reactions[j][0]})
    out["variables"].extend({"name":"LL_mu_"+met,"lb":None,"ub":None,"type":"continuous"} for met in mets)
    for j in internal:
        sto,lb,ub = case.reactions[j]
        f,b,g = "LL_f_"+j,"LL_b_"+j,"LL_g_"+j
        out["variables"].extend([
            {"name":f,"lb":0.,"ub":float(ub>0),"type":"binary"},
            {"name":b,"lb":0.,"ub":float(lb<0),"type":"binary"},
            {"name":g,"lb":None,"ub":None,"type":"continuous"}])
        out["constraints"].extend([
            {"name":"LL_exclusive_"+j,"expression":{f:1.,b:1.},"lb":None,"ub":1.},
            {"name":"LL_positive_"+j,"expression":{j:1.,f:-max(0.,ub)},"lb":None,"ub":0.},
            {"name":"LL_negative_"+j,"expression":{j:1.,b:-min(0.,lb)},"lb":0.,"ub":None},
            {"name":"LL_rowspace_"+j,"expression":{g:1.,**{"LL_mu_"+met:-c for met,c in sto.items()}},"lb":0.,"ub":0.}])
        out["indicators"].extend([
            {"name":"LL_energy_forward_"+j,"binary_variable":f,"active_value":1,"expression":{g:1.},"sense":"<=","rhs":-margin},
            {"name":"LL_energy_backward_"+j,"binary_variable":b,"active_value":1,"expression":{g:1.},"sense":">=","rhs":margin}])
    out["name"] += "_loopless"
    return redigest(out)


def scale_flux_coordinates(data, case, factor):
    if not factor>0:raise ValueError("positive coordinate scale required")
    out = copy.deepcopy(data)
    for v in out["variables"]:
        if v["name"] in case.reactions:
            for k in ("lb","ub"):
                if v[k] is not None:v[k] *= factor
    for c in (*out["constraints"],*out["indicators"]):
        for j in c["expression"]:
            if j in case.reactions:c["expression"][j] /= factor
    scaled = replace(case,reactions={j:({met:c/factor for met,c in sto.items()},lb*factor,ub*factor)
                                     for j,(sto,lb,ub) in case.reactions.items()},
                     requirement=(case.requirement[0],case.requirement[1]*factor))
    out["name"] += "_scaled"
    return redigest(out),scaled


class PhysicalAuditBackend(FrozenUnionBackend):
    """Audit a coordinate change in solver coordinates and physical units."""
    def __init__(self,data,*,arm,physical_data,physical_case,physical_policy,factor):
        super().__init__(data,arm=arm)
        self.original = FrozenUnionBackend(physical_data,arm=arm)
        self.physical_case,self.physical_policy,self.factor = physical_case,physical_policy,factor

    def audit(self,case,policy,witness,*,k_star=None,slack=0):
        result = super().audit(case,policy,witness,k_star=k_star,slack=slack)
        w = copy.deepcopy(witness)
        w["flux"] = {j:value/self.factor for j,value in w["flux"].items()}
        w["base_primals"] = {j:value/self.factor if j in self.physical_case.reactions else value
                             for j,value in w.get("base_primals",{}).items()}
        w["base_problem_sha256"] = self.original.data["sha256"]
        physical = self.original.audit(self.physical_case,self.physical_policy,w,k_star=k_star,slack=slack)
        result["physical_units"] = physical
        if not physical["valid"]:
            result["failures"].append("original physical-unit audit failed")
            result["valid"] = False
        return result


def task_problem(model_id,carbon,task,arm,cfg):
    """Entire reconstruction retained; biomass zero; task demand declared."""
    from stoika.io import load_model
    from stoika.core.reaction import StoikaReaction
    from stoika.optim.problem_builder import ProblemBuilder
    from stoika.model_setup.thermo_setup import setup_thermo_model,ThermoSetupConfig
    from stoika.utils.model_bounds import clamp_loaded_bounds
    t0 = time.perf_counter();cap = 100.
    model_path = "models/e_coli/iML1515/model.json" if model_id=="iML1515" else "models/pseudomonas/iJN1462/model.xml"
    medium_path = "data/media/e_coli/m9_glucose.json" if model_id=="iML1515" else "data/media/pseudomonas/minimal.json"
    inputs = [model_path,medium_path]
    model = load_model(str(REPO/model_path))
    clamp_loaded_bounds(model,lower_clamp=-cap,upper_clamp=cap)
    entries = json.loads((REPO/medium_path).read_text())["exchange_constraints"]
    if isinstance(entries,list):entries = {x["reaction_id"]:x for x in entries}
    for r in model.reactions:
        if getattr(r,"is_exchange",False) or r.id.startswith("EX_"):
            r.bounds = (0.,min(cap,max(0.,r.upper_bound)))
            if r.id in entries and r.id != "EX_glc__D_e":
                e = entries[r.id];r.bounds = (max(-cap,e["lower_bound"]),min(cap,e["upper_bound"]))
                if model_id=="iML1515" and r.id in {"EX_btn_e","EX_cbl1_e","EX_thm_e"}:r.lower_bound = -1e-4
    model.reactions.get_by_id("EX_glc__D_e" if carbon=="glucose" else "EX_ac_e").lower_bound = -10. if carbon=="glucose" else -30.
    biomass_ids = [r.id for r in model.reactions if "biomass" in r.id.lower()]
    if not biomass_ids:raise ValueError("no biomass reactions to switch off")
    for j in biomass_ids:model.reactions.get_by_id(j).bounds = (0.,0.)
    artificial = [];native_atpm = list(model.reactions.get_by_id("ATPM").bounds)
    if task=="atp":
        rate = cfg["atp_requirement"];rid="ATPM"
        model.reactions.get_by_id(rid).bounds = (max(native_atpm[0],rate),cap)
    elif task=="lysine":
        rate = cfg["lysine_requirement"];rid="CENSUS_DM_lys__L_c"
        demand = StoikaReaction(rid,name="CENSUS lysine task",lower_bound=rate,upper_bound=cap)
        demand.add_metabolites({model.metabolites.get_by_id("lys__L_c"):-1.})
        model.add_reactions([demand]);artificial.append(rid)
    else:raise ValueError(task)
    model.objective = rid
    if arm=="tfa":
        if model_id!="iML1515":raise ValueError("no predeclared P. putida TFA task")
        inputs += ["models/e_coli/iML1515/thermo.json","models/e_coli/e_coli_core/compartments.json","models/e_coli/iML1515/lexicon.csv"]
        setup = setup_thermo_model(model,config=ThermoSetupConfig(
            thermo_data_filepath=REPO/inputs[2],compartment_data_filepath=REPO/inputs[3],
            lexicon_filepath=REPO/inputs[4],strict_compartment_coverage=True))
        model = setup.thermo_model;info = dict(setup.thermo_instance)
        problem = ProblemBuilder().build_tfba_problem(model,formulation="indicator")
    else:
        info = {"instance_class":"fba"}
        problem = ProblemBuilder().build_fba_problem(model,representation="signed_net")
    data = freeze_problem(problem)
    reactions = {r.id:({m.id:float(c) for m,c in r.metabolites.items()},float(r.lower_bound),float(r.upper_bound)) for r in model.reactions}
    annotations = {r.id:{"name":r.name,"subsystem":getattr(r,"subsystem","") or "",
                         "boundary":bool(getattr(r,"is_exchange",False) or r.id.startswith("EX_")),
                         "has_dg":bool((getattr(r,"thermo",{}) or {}).get("is_thermo_calculated",False))} for r in model.reactions}
    counted = tuple(j for j in reactions if not annotations[j]["boundary"] and j not in biomass_ids+artificial)
    case = Case(f"{model_id}_{carbon}_{task}_{arm}",reactions,counted,(rid,rate))
    return data,case,annotations,{**info,"model_id":model_id,"carbon":carbon,"task":task,"arm":arm,
        "biomass_fixed_zero":biomass_ids,"artificial_task_excluded":artificial,"native_atpm_bounds":native_atpm,
        "task_atpm_bounds":list(model.reactions.get_by_id("ATPM").bounds),"flux_cap":cap,
        "build_sec":time.perf_counter()-t0,"source_sha256":{p:hashlib.sha256((REPO/p).read_bytes()).hexdigest() for p in inputs},
        "medium_bounds":{r.id:list(r.bounds) for r in model.reactions if annotations[r.id]["boundary"]}}
