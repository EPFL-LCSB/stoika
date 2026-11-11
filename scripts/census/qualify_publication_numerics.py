#!/usr/bin/env python
"""Bounded LP/root-method qualification of the archived feasible counterexample."""
from __future__ import annotations

from dataclasses import asdict, dataclass
import hashlib
from pathlib import Path

import gurobipy as gp

from census_ledger import CensusLedger
from census_linear_activity import LinearNumericalPolicy
from census_linear_certificate import audit_linear_point, native_linear_data, verify_farkas
from census_reference import STATUS
from run_publication_study import REPO, stamp
from run_union_thermo_qualification import load, save

OUT = REPO / "results/census/numerical_qualification"
CONFIG = REPO / "configs/census/numerical_qualification.json"


@dataclass(frozen=True)
class RootPolicy(LinearNumericalPolicy):
    method: int = 0
    scale_flag: int = -1

    def apply(self, model, time_limit):
        super().apply(model, time_limit)
        model.Params.Method = self.method
        model.Params.ScaleFlag = self.scale_flag
        model.Params.DualReductions = 0
        model.Params.InfUnbdInfo = 1
        if self.method == 2:
            model.Params.BarHomogeneous = 1
            model.Params.Crossover = 0 if not model.IsMIP else 1

    def read_back(self, model):
        return {**super().read_back(model), **{name: getattr(model.Params, name) for name in
                ["Method", "ScaleFlag", "InfUnbdInfo", "DualReductions", "BarHomogeneous", "Crossover"]}}


def main():
    plan = load(CONFIG)
    sources = [Path(__file__).resolve(), CONFIG,
               REPO / "scripts/census/census_linear_certificate.py",
               REPO / "scripts/census/census_linear_activity.py",
               REPO / "scripts/census/census_reference.py",
               REPO / "scripts/census/census_ledger.py",
               REPO / plan["model"], REPO / plan["point"]]
    hashes = {str(path.relative_to(REPO)): hashlib.sha256(path.read_bytes()).hexdigest() for path in sources}
    OUT.mkdir(parents=True, exist_ok=True)
    manifest = OUT / "protocol.json"
    if manifest.exists():
        if load(manifest)["source_sha256"] != hashes:
            raise RuntimeError("frozen numerical qualification sources changed")
    else:
        save(manifest, {"plan": plan, "source_sha256": hashes, "frozen_utc": stamp(),
                        "gurobi_version": gp.gurobi.version()})
    point = {line.split()[0]: float(line.split()[1]) for line in (REPO / plan["point"]).read_text().splitlines()
             if line.strip() and not line.startswith("#")}
    ledger = CensusLedger.open(OUT / "native_calls.jsonl", phase_id=plan["phase_id"],
                              call_cap=plan["call_cap"], wall_cap_sec=plan["wall_cap_sec"])
    try:
        for profile in plan["profiles"]:
            done = OUT / (profile["id"] + ".json")
            if done.exists():
                continue
            policy = RootPolicy(numeric_focus=3, output_flag=1, method=profile["method"],
                                scale_flag=profile["scale_flag"])
            with gp.Env(empty=True) as env:
                env.setParam("OutputFlag", 0)
                env.start()
                original = gp.read(str(REPO / plan["model"]), env=env)
                model = original.relax() if profile["relax"] else original
                model.update()
                rows, variables = native_linear_data(model)
                known_audit = audit_linear_point(rows, variables, point, integer=not profile["relax"])
                if not known_audit["valid"]:
                    raise RuntimeError("known point failed pre-solve audit")
                model.Params.LogToConsole = 0
                model.Params.LogFile = str(OUT / (profile["id"] + ".log"))
                with ledger.call(stage="root_lp_qualification", kind="lp" if profile["relax"] else "milp",
                                 detail=profile) as record:
                    policy.apply(model, plan["query_sec"])
                    model.optimize()
                    status = STATUS.get(model.Status, str(model.Status))
                    record.done(status=status, runtime_sec=model.Runtime,
                                objective=model.ObjVal if model.SolCount else None,
                                native_settings=policy.read_back(model))
                primal = {v.VarName: v.X for v in model.getVars()} if model.SolCount else None
                audit = audit_linear_point(rows, variables, primal, integer=not profile["relax"]) if primal else None
                certificate = None
                if profile["relax"] and status == "infeasible":
                    try:
                        multipliers = model.getAttr("FarkasDual", model.getConstrs())
                        certificate = {**verify_farkas(rows, variables, multipliers),
                                       "native_farkas_proof": model.FarkasProof}
                        save(OUT / "raw" / (profile["id"] + "_farkas.json.gz"),
                             {"rows": rows, "variables": variables, "multipliers": multipliers})
                    except (AttributeError, gp.GurobiError) as error:
                        certificate = {"valid": False, "unavailable": str(error)}
                save(OUT / "raw" / (profile["id"] + ".json.gz"), {"point": primal})
                result = {"profile": profile, "policy": asdict(policy), "status": status,
                          "native_sec": model.Runtime, "known_point_audit": known_audit,
                          "primal_audit": audit, "farkas_audit": certificate,
                          "contradicted_infeasibility": status == "infeasible",
                          "native_settings": policy.read_back(model), "source_sha256": hashes}
                if not profile["relax"] and primal:
                    result["support"] = sorted(j[len("active["):-1] for j, value in primal.items()
                                               if j.startswith("active[") and value > .5)
                save(done, result)
                print(f"{profile['id']}: {status} primal={None if audit is None else audit['valid']} "
                      f"farkas={None if certificate is None else certificate['valid']}", flush=True)
                if model is not original:
                    model.dispose()
                original.dispose()
    finally:
        ledger.close()


if __name__ == "__main__":
    main()
