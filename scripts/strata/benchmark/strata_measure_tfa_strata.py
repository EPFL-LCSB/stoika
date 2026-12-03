#!/usr/bin/env python
"""TFA qualification for PUB_EC, and the experiment that settles the old
zero-growth boundary.

The delivered report said the iJO1366 TFA problem is "proven optimal at zero
growth". The provenance audit found that statement is reference-dependent: the
same model file, medium, objective and floor grows at 0.982 when the Gibbs rows
are built from the project's eQuilibrator package, and reaches zero when they
are built from DB_AlbertyUpdate. Those two records were never run side by side.

They are run side by side here: one process, one solver profile, one model, one
objective, two reference packages. Both emitted problems are written to disk so
the difference can be read off the mathematics rather than inferred from the
optimum.

This matters to the new panel because the reference package that produced zero
is the SAME FILE the ETFL repository ships as PUB_EC's own thermodynamic data
(sha256 prefix 5cebea39). The old boundary is therefore inherited by the new
case, not left behind with the development one.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts" / "strata" / "benchmark"))

SLUG = "publication_panel_v1"
OUT = ROOT / "results/strata/benchmark/publication_panel/tfa"
CFG = ROOT / "configs/strata/benchmark/publication_panel"
REG = {r["case_id"]: r for r in
       json.loads((CFG / "publication_panel_registry.json").read_text())}

#: Reference packages by case. Each case uses its OWN source package; the
#: eQuilibrator entry exists only for PUB_EC, as the contrast that shows the
#: zero-growth boundary is a property of the reference data.
def data_path(rel: str) -> Path:
    """``ROOT / rel``, or its copy in the unpacked data archive (``data/archive/``).

    iJO1366's eQuilibrator database (7.8 MB) and the ETFL database converted to
    this package's JSON form (``DB_AlbertyUpdate.json``, 15.5 MB) are not in the
    repository; the STRATA data archive (``strata_supporting_records``) holds
    them at the same relative paths, so ``fetch_data_archive.py --extract`` puts
    them under ``data/archive/``.
    """
    here = ROOT / rel
    archived = ROOT / "data/archive" / rel
    return here if here.exists() or not archived.exists() else archived


REFERENCES_BY_CASE = {
    "PUB_SC": {
        "source_yetfl": {
            "thermo_json": ROOT / "models/yeast/yeast8.3.4/thermo/thermo.json",
            "compartments": ROOT / "models/yeast/yeast8.3.4/compartments.json",
            "lexicon": ROOT / "models/yeast/yeast8.3.4/thermo/lexicon.csv",
            "provenance": ("the yETFL deposit's own thermo_data.thermodb and "
                           "yeast_lexicon.csv, converted by this package's "
                           "shipped converter; kcal/mol as the source declares. "
                           "The compartment table is the deposit's own numbers "
                           "with its potential field resolved -- see "
                           "strata_acquire_yeast_thermo.py, which records why "
                           "the published matrix cannot be read as a field and "
                           "cross-checks the result against this repository's "
                           "independent yeast curation"),
        },
    },
    "PUB_HS": {
        "source_recon3": {
            "thermo_json": ROOT / "models/human/recon3d/thermo.json",
            "compartments": ROOT / "models/human/recon3d/compartments.json",
            "lexicon": ROOT / "models/human/recon3d/lexicon.csv",
            "provenance": ("thermoData_Recon3.mat and the model's own "
                           "CompartmentData, converted by strata_acquire_recon3_thermo.py "
                           "with a checked transformation; kcal/mol as the "
                           "source declares"),
        },
    },
}

REFERENCES = {
    "source_etfl_alberty": {
        "thermo_json": data_path("results/strata/compact_fba_and_native_tfa/DB_AlbertyUpdate.json"),
        "compartments": ROOT / "models/e_coli/iJO1366/compartments.json",
        "lexicon": ROOT / "models/e_coli/iJO1366/lexicon.csv",
        "provenance": ("the ETFL repository's own thermo_data.thermodb "
                       "(sha256 5cebea39...), converted to STRATA's JSON form, "
                       "with the ETFL repository's own lexicon and compartment "
                       "file; this is PUB_EC's SOURCE reference package. The "
                       "lexicon is required because the ETFL model file carries "
                       "no metabolite annotations at all (0 of 1805), unlike "
                       "this repository's development iJO1366 which carries "
                       "SEED annotations for 1611 of them"),
    },
    "source_etfl_alberty_matched": {
        "thermo_json": data_path("results/strata/compact_fba_and_native_tfa/DB_AlbertyUpdate.json"),
        "compartments": ROOT / "models/e_coli/e_coli_core/compartments.json",
        "lexicon": ROOT / "models/e_coli/iJO1366/lexicon.csv",
        "provenance": ("the ETFL database and lexicon, with THIS PROJECT's "
                       "compartment curation. The ETFL compartment file cannot "
                       "be used: read as a potential field it is contradictory "
                       "(it states V_c - V_p = 150 while also making c, p and e "
                       "equal through its zero entries), and since the "
                       "membranePot repair it is refused rather than silently "
                       "flattened to a uniform potential. The physics here is "
                       "psi_c = -150 mV, psi_p = psi_e = 0."),
    },
    "equilibrator": {
        "thermo_json": data_path("data/equilibrator_thermo/iJO1366.json"),
        "compartments": ROOT / "models/e_coli/e_coli_core/compartments.json",
        "lexicon": None,
        "provenance": ("the project's eQuilibrator-derived package; NOT the "
                       "publication's own reference data"),
    },
}


def build(case_id: str, ref: str, write_lp: Path | None):
    from stoika.io import load_model_auto_detect
    from stoika.model_setup.thermo_setup import (ThermoSetupConfig,
                                                     setup_thermo_model)
    from stoika.optim.problem_builder import ProblemBuilder
    from stoika.solvers import GurobiInterface
    from stoika.solvers.config import DEFAULT_MILP_CONFIG

    spec = REFERENCES_BY_CASE.get(case_id, REFERENCES)[ref]
    rec = REG[case_id]
    ph = {}
    t = time.monotonic()
    base = load_model_auto_detect(str(ROOT / rec["canonical_path"]))
    ph["load"] = time.monotonic() - t

    t = time.monotonic()
    cfg = ThermoSetupConfig(thermo_data_filepath=spec["thermo_json"],
                            compartment_data_filepath=spec["compartments"],
                            lexicon_filepath=spec.get("lexicon"))
    tm = setup_thermo_model(base, cfg, model_name_suffix=f"pp_{ref}").thermo_model
    tm.prepare_thermo_data(assume_input_dgf_units=tm.thermo_db_units)
    tm._preserve_thermo_during_build = True
    ph["prepare"] = time.monotonic() - t

    apply_declared_medium(tm, case_id)

    t = time.monotonic()
    ap = ProblemBuilder().build_tfba_problem(tm)
    ph["formulate"] = time.monotonic() - t

    t = time.monotonic()
    s_ = GurobiInterface(model_name=f"pp_tfa_{ref}")
    s_.build_problem_from_abstract(ap, config=DEFAULT_MILP_CONFIG)
    gm = s_._solver_problem
    gm.update()
    ph["translate"] = time.monotonic() - t

    rows = [c.ConstrName for c in gm.getConstrs()]
    structure = {
        "thermo_db_units_as_read": str(getattr(tm, "thermo_db_units", None)),
        "vars": gm.NumVars, "rows": gm.NumConstrs, "nnz": gm.NumNZs,
        "binaries": gm.NumBinVars, "integers": gm.NumIntVars,
        "gibbs_rows": sum(1 for n in rows if n.startswith(("G_", "GIBBS", "DGoRerr"))),
        "td_feasibility_rows": sum(1 for n in rows if "TD_FEAS" in n or n.startswith("FU_") or n.startswith("BU_")),
        "abstract_variables": len(ap.variables),
        "abstract_constraints": len(ap.constraints),
        "reference": ref, "reference_provenance": spec["provenance"],
        "thermo_json": str(spec["thermo_json"].relative_to(ROOT)),
        "compartments": str(spec["compartments"].relative_to(ROOT)),
        "lexicon": (str(spec["lexicon"].relative_to(ROOT))
                    if spec.get("lexicon") else None),
    }
    if write_lp:
        write_lp.parent.mkdir(parents=True, exist_ok=True)
        gm.write(str(write_lp))
        structure["emitted_problem"] = str(write_lp.relative_to(ROOT))
    return gm, ph, structure, tm


#: The declared medium is a property of the biological condition, so it is
#: applied OUTSIDE every timed phase, at the point in each pipeline that
#: corresponds to "thermodynamic data read, nothing built yet": after
#: prepare_thermo_data on the STRATA side and after prepare() on pyTFA's.
#: Without it these arms sat on the +/-1000 placeholder bounds, which is a
#: different problem from the one Figures 4-8 measure.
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


def main() -> int:
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--case", default="PUB_EC")
    ap_.add_argument("--rep", type=int, default=0)
    ap_.add_argument("--ledger", default="fig123",
                     choices=("phase", "followup", "fig123"),
                     help="'fig123' (default) is the ledger the drivers use; "
                          "'phase' is the closed publication-panel ledger")
    ap_.add_argument("--out", default=str(OUT / "tfa_qualification.json"))
    a = ap_.parse_args()

    import gurobipy as gp
    import perf_bench as B
    if getattr(a, "ledger", "phase") == "fig123":
        import strata_ledger_fig123 as PL
        PL.start()
    elif getattr(a, "ledger", "phase") == "followup":
        import strata_ledger_followup as PL
        PL.start()
    else:
        import strata_ledger as PL
        PL.bind(PL.PHASE_ID, PL.ORDER_SHA256)

    OUT.mkdir(parents=True, exist_ok=True)
    report = {"case": a.case, "arms": {}, "declared_medium": None,
              "design": ("one process, one solver profile, one model file, one "
                         "objective, two reference packages"),
              "objective": REG[a.case]["objective_reactions"]}

    for ref in REFERENCES_BY_CASE.get(a.case, REFERENCES):
        arm = {"reference": ref}
        try:
            gm, ph, structure, tm = build(a.case, ref,
                                          OUT / f"{a.case}__{ref}.lp")
            arm["phases"] = ph
            arm["structure"] = structure
            report["declared_medium"] = _MEDIUM_REPORT
            s = B.profile_settings("N_BASE_CERTIFIED", 0,
                                   PL.time_limit_for("milp"))
            B.apply_profile(gm, s)
            snap = B.verify(gm, s, where="pp_tfa")
            arm["profile_digest"] = snap["profile_digest"]

            aid = PL.reserve("qualification", "milp", framework="strata",
                             case_id=a.case, task="tfa_biomass_max",
                             operation=ref, run_id="pp_tfa_qualification",
                             repetition=a.rep)
            arm["attempt_id"] = aid
            PL.native_started(aid)
            t = time.monotonic(); gm.optimize()
            arm["solve_s"] = time.monotonic() - t

            ev = {"status_code": int(gm.Status),
                  "accepted_optimal": int(gm.Status) == gp.GRB.OPTIMAL,
                  "solution_count": gm.SolCount,
                  "solver_runtime_s": gm.Runtime, "nodes": gm.NodeCount,
                  "iterations": gm.IterCount}
            if gm.SolCount:
                ev["objective"] = gm.ObjVal
                ev["best_bound"] = gm.ObjBound
                ev["mip_gap"] = gm.MIPGap
                ev["zero_growth_boundary"] = abs(gm.ObjVal) < 1e-6
            arm["evidence"] = ev
            PL.finish(aid, "completed", status=str(ev["status_code"]),
                      objective=ev.get("objective"))
        except Exception as exc:
            arm["error"] = f"{type(exc).__name__}: {exc}"
            import traceback; arm["traceback"] = traceback.format_exc()[-1200:]
        report["arms"][ref] = arm
        print(json.dumps({"ref": ref, "obj": arm.get("evidence", {}).get("objective"),
                          "status": arm.get("evidence", {}).get("status_code"),
                          "gibbs": arm.get("structure", {}).get("gibbs_rows"),
                          "bin": arm.get("structure", {}).get("binaries"),
                          "err": arm.get("error")}), flush=True)

    a_, b_ = report["arms"].get("source_etfl_alberty", {}), report["arms"].get("equilibrator", {})
    report["comparison"] = {
        "same_model_file": True, "same_objective": True, "same_profile":
            a_.get("profile_digest") == b_.get("profile_digest"),
        "objective_source_reference": a_.get("evidence", {}).get("objective"),
        "objective_equilibrator": b_.get("evidence", {}).get("objective"),
        "gibbs_rows_source": a_.get("structure", {}).get("gibbs_rows"),
        "gibbs_rows_equilibrator": b_.get("structure", {}).get("gibbs_rows"),
    }
    Path(a.out).write_text(json.dumps(report, indent=2, default=str) + "\n")
    print(json.dumps(report["comparison"], indent=2, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
