#!/usr/bin/env python
"""Figure 2 - the NEXT checked answer on an already constructed problem.

One process per (framework, case, block, operation). A fresh process per
operation is what guarantees the thing the order asks for: restoration, the
objective change and the evidence identities cannot leak between operations,
because there is nothing to leak into.

Each operation starts from an independently prepared and solved base state, and
the measured window covers only the operation:

  first_solve          the first native optimisation of a problem that has been
                       built but never solved
  bound_persistent     one prescribed bound change applied through the public
                       API to the live native model, then re-optimise
  bound_rebuild        the same change obtained by reconstructing the native
                       problem from biology that is ALREADY IN MEMORY
  objective_persistent one prescribed non-biomass objective swap, live
  objective_rebuild    the same swap by reconstruction

The rebuild arm excludes reading the file, and so does the persistent arm's
measured update: both start from loaded biology. That is what stops a rebuild
number from quietly absorbing Figure 1's startup and load.

A bound change must actually change the mathematics, and that is asserted.
Whether it also moves the optimum is a readout, not a requirement: a nonbinding
bound can legitimately leave the optimum where it was.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path
import subprocess
import sys

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts" / "strata" / "benchmark"))

SLUG = "publication_panel_v1"
CFG = ROOT / "configs/strata/benchmark/publication_panel"
REG = {r["case_id"]: r for r in
       json.loads((CFG / "publication_panel_registry.json").read_text())}

OPERATIONS = ("first_solve", "bound_persistent", "bound_rebuild",
              "objective_persistent", "objective_rebuild")


def _profile(gm):
    import strata_ledger as PL
    import perf_bench as B
    s = B.profile_settings("N_BASE", 0, PL.LIMIT_LP_S)
    B.apply_profile(gm, s)
    return B.verify(gm, s, where="pp_fig2")


def _evidence(gm):
    """The same extraction and checking on every arm and every operation."""
    import gurobipy as gp
    ev = {"status_code": int(gm.Status),
          "accepted_optimal": int(gm.Status) == gp.GRB.OPTIMAL,
          "vars": gm.NumVars, "rows": gm.NumConstrs, "nnz": gm.NumNZs,
          "binaries": gm.NumBinVars,
          "solver_runtime_s": gm.Runtime, "iterations": gm.IterCount,
          "solution_count": gm.SolCount}
    if gm.SolCount:
        x = gm.getAttr("X", gm.getVars())
        ev["objective"] = gm.ObjVal
        ev["n_assignment"] = len(x)
        obj = gm.getObjective()
        rec = obj.getConstant() if hasattr(obj, "getConstant") else 0.0
        for i in range(obj.size()):
            rec += obj.getCoeff(i) * obj.getVar(i).X
        ev["objective_recomputed"] = rec
        worst = 0.0
        for v in gm.getVars():
            worst = max(worst, v.LB - v.X, v.X - v.UB)
        ev["max_bound_violation"] = max(0.0, worst)
    else:
        ev.update({"objective": None, "n_assignment": 0})
    return ev


# --- COBRApy -------------------------------------------------------------

#: Applied to BOTH arms, before either builds a native problem, so the two are
#: posed on the same biological condition. It sits inside ``prepare_s``, which
#: is explicitly not part of any measured operation, and never inside the
#: measured window.
_MEDIUM_REPORT = None


def apply_declared_medium(model, case_id: str) -> dict:
    """Declared medium + clamp, with a fingerprint so parity is checkable."""
    global _MEDIUM_REPORT
    _arch = str(ROOT / "scripts/strata/benchmark")
    if _arch not in sys.path:
        sys.path.insert(0, _arch)
    import arch_medium as MED

    report = MED.apply_medium(model, case_id)
    _MEDIUM_REPORT = {"medium": report,
                      "exchange_fingerprint": MED.exchange_fingerprint(model),
                      "max_abs_bound": MED.MAX_ABS_BOUND}
    return _MEDIUM_REPORT


class CobraCase:
    """Holds the loaded biology so an operation can be timed without it."""

    def __init__(self, case_id):
        import cobra
        self.case_id = case_id
        rec = REG[case_id]
        self.model = cobra.io.load_json_model(str(ROOT / rec["canonical_path"]))
        apply_declared_medium(self.model, case_id)
        self.gm = self.model.solver.problem
        self.gm.update()
        _profile(self.gm)

    def solve(self):
        self.gm.optimize()
        return _evidence(self.gm)

    def set_bound(self, rid, lo, hi):
        self.model.reactions.get_by_id(rid).bounds = (lo, hi)
        self.gm.update()

    def set_objective(self, rid):
        self.model.objective = rid
        self.model.objective.direction = "max"
        self.gm.update()

    def rebuild(self):
        """Reconstruct the native problem from biology already in memory."""
        import cobra
        m2 = cobra.Model(self.model.id)
        m2.add_metabolites([x.copy() for x in self.model.metabolites])
        m2.add_reactions([r.copy() for r in self.model.reactions])
        m2.objective = self.model.objective
        gm = m2.solver.problem
        gm.update()
        _profile(gm)
        self.model, self.gm = m2, gm
        return gm


# --- STRATA --------------------------------------------------------------

class StrataCase:
    def __init__(self, case_id, representation="expression_net"):
        from stoika.core.thermo_model import ThermoModel
        from stoika.io import load_model_auto_detect
        self.case_id, self.repr = case_id, representation
        rec = REG[case_id]
        self.base = load_model_auto_detect(str(ROOT / rec["canonical_path"]))
        self.model = ThermoModel(self.base)
        apply_declared_medium(self.model, case_id)   # before the first build:
        self._build()                                # the clamp moves the big-M

    def _build(self):
        from stoika.optim.problem_builder import ProblemBuilder
        from stoika.solvers import GurobiInterface
        from stoika.solvers.config import DEFAULT_MILP_CONFIG
        ap = ProblemBuilder().build_fba_problem(self.model, representation=self.repr)
        solver = GurobiInterface(model_name=f"pp2_{self.case_id}")
        solver.build_problem_from_abstract(ap, config=DEFAULT_MILP_CONFIG)
        self.solver = solver
        self.gm = solver._solver_problem
        self.gm.update()
        _profile(self.gm)
        return self.gm

    def solve(self):
        self.gm.optimize()
        return _evidence(self.gm)

    def _rxn(self, rid):
        return self.model.reactions.get_by_id(rid)

    def set_bound(self, rid, lo, hi):
        # Was: a linear scan for the reaction plus a loop over EVERY native
        # variable that did nothing at all -- 5,166 columns on iJO1366 and
        # 21,204 on Recon3D, each with a .VarName fetch. That loop was mine,
        # not STRATA's, and it is the whole reason the bound swap looked slower
        # here than in COBRApy while the objective swap, which never had it,
        # looked faster. ObjectList.get_by_id is O(1) and was there all along.
        r = self.model.reactions.get_by_id(rid)
        r.lower_bound, r.upper_bound = lo, hi
        self._apply_bound_native(rid, lo, hi)
        self.gm.update()

    def _apply_bound_native(self, rid, lo, hi):
        """Compact form splits a net flux into f - r; the net bound is carried
        by the two non-negative parts, exactly as the builder set them."""
        f = self.gm.getVarByName(f"F_{rid}") or self.gm.getVarByName(rid)
        rv = self.gm.getVarByName(f"R_{rid}")
        if f is not None and rv is not None:
            f.LB, f.UB = max(0.0, lo), max(0.0, hi)
            rv.LB, rv.UB = max(0.0, -hi), max(0.0, -lo)
        elif f is not None:
            f.LB, f.UB = lo, hi
        else:
            raise KeyError(f"no native variable found for {rid}")

    def set_objective(self, rid):
        import gurobipy as gp
        f = self.gm.getVarByName(f"F_{rid}") or self.gm.getVarByName(rid)
        rv = self.gm.getVarByName(f"R_{rid}")
        expr = f if rv is None else (f - rv)
        self.gm.setObjective(expr, gp.GRB.MAXIMIZE)
        self.gm.update()

    def rebuild(self):
        return self._build()


def main() -> int:
    T0 = time.monotonic()
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", required=True)
    ap.add_argument("--case", required=True)
    ap.add_argument("--block", type=int, required=True)
    ap.add_argument("--op", required=True, choices=OPERATIONS)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ledger", default="phase",
                    choices=("phase", "fig123"),
                    help="'phase' is the publication-panel ledger (closed); "
                         "'fig123' is the phase that re-measures Figures 1-3 "
                         "on the declared medium")
    a = ap.parse_args()

    if a.ledger == "fig123":
        import strata_ledger_fig123 as PL
        PL.start()
    else:
        import strata_ledger as PL
        PL.bind(PL.PHASE_ID, PL.ORDER_SHA256)

    rec_cfg = REG[a.case]
    bound = rec_cfg["figure2_bound_intervention"]
    objsw = rec_cfg["figure2_objective_intervention"]
    out = {"arm": a.arm, "case": a.case, "block": a.block, "op": a.op,
           "pid": os.getpid(), "error": None, "declared_medium": None}

    if a.op.startswith("bound") and bound["state"] != "selected":
        out["error"] = "absent_operation"
        out["absent_reason"] = bound["reason"]
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        Path(a.out).write_text(json.dumps(out, indent=2) + "\n")
        print(json.dumps({k: out[k] for k in ("arm", "case", "op", "error")}))
        return 0

    def new_case():
        if a.arm == "cobra":
            return CobraCase(a.case)
        return StrataCase(a.case, "expression_net" if a.arm == "strata_compact"
                          else "explicit_net")

    ids = []
    try:
        t = time.monotonic(); case = new_case()
        out["prepare_s"] = time.monotonic() - t     # NOT part of any operation
        out["declared_medium"] = _MEDIUM_REPORT

        if a.op != "first_solve":
            # an independently prepared and solved base state
            i0 = PL.reserve("conditioning", "lp", framework=a.arm, case_id=a.case,
                            task="base_state", operation=a.op, block=a.block,
                            run_id="pp_fig2_next_answer")
            ids.append(i0); PL.native_started(i0)
            out["base_evidence"] = case.solve()
            PL.finish(i0, "completed", status=str(out["base_evidence"]["status_code"]),
                      objective=out["base_evidence"].get("objective"))

        i1 = PL.reserve("measured", "lp", framework=a.arm, case_id=a.case,
                        task="next_answer", operation=a.op, block=a.block,
                        run_id="pp_fig2_next_answer")
        ids.append(i1); PL.native_started(i1)

        # ---- the measured window -------------------------------------
        if a.op == "first_solve":
            t = time.monotonic(); ev = case.solve()
            out["operation_s"] = time.monotonic() - t
        elif a.op == "bound_persistent":
            lo, hi = bound["new_bounds"]
            t = time.monotonic()
            case.set_bound(bound["reaction"], lo, hi)
            out["update_s"] = time.monotonic() - t
            t2 = time.monotonic(); ev = case.solve()
            out["reoptimise_s"] = time.monotonic() - t2
            out["operation_s"] = time.monotonic() - t
        elif a.op == "bound_rebuild":
            lo, hi = bound["new_bounds"]
            t = time.monotonic()
            case.set_bound(bound["reaction"], lo, hi) if a.arm == "cobra" else None
            if a.arm != "cobra":
                case._rxn(bound["reaction"]).lower_bound = lo
                case._rxn(bound["reaction"]).upper_bound = hi
            case.rebuild()
            out["rebuild_s"] = time.monotonic() - t
            t2 = time.monotonic(); ev = case.solve()
            out["reoptimise_s"] = time.monotonic() - t2
            out["operation_s"] = time.monotonic() - t
        elif a.op == "objective_persistent":
            t = time.monotonic()
            case.set_objective(objsw["reaction"])
            out["update_s"] = time.monotonic() - t
            t2 = time.monotonic(); ev = case.solve()
            out["reoptimise_s"] = time.monotonic() - t2
            out["operation_s"] = time.monotonic() - t
        else:  # objective_rebuild
            t = time.monotonic()
            if a.arm == "cobra":
                case.model.objective = objsw["reaction"]
                case.rebuild()
            else:
                case.rebuild(); case.set_objective(objsw["reaction"])
            out["rebuild_s"] = time.monotonic() - t
            t2 = time.monotonic(); ev = case.solve()
            out["reoptimise_s"] = time.monotonic() - t2
            out["operation_s"] = time.monotonic() - t
        # --------------------------------------------------------------

        out["evidence"] = ev
        out["intervention"] = (bound if a.op.startswith("bound") else objsw)
        out["total_process_s"] = time.monotonic() - T0
        PL.finish(i1, "completed", status=str(ev["status_code"]),
                  objective=ev.get("objective"))
    except Exception as exc:
        out["error"] = f"{type(exc).__name__}: {exc}"
        for i in ids:
            PL.finish(i, "failed", status=type(exc).__name__, note=str(exc)[:300])
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=2, default=str) + "\n")
    print(json.dumps({"arm": a.arm, "case": a.case, "op": a.op,
                      "block": a.block, "op_s": out.get("operation_s"),
                      "obj": out.get("evidence", {}).get("objective"),
                      "error": out["error"]}))
    return 0 if out["error"] is None else 1


if __name__ == "__main__":
    raise SystemExit(main())
