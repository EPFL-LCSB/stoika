#!/usr/bin/env python
"""The pyTFA half of the PUB_EC TFA qualification, on the SOURCE package.

STRATA proves the ETFL-package problem optimal at zero growth. Before that can
be reported as a property of the reference data, upstream pyTFA has to be given
the same three files -- the same thermodynamic database, the same lexicon and
the same compartment table -- and asked the same question.

The delivered report already claimed a pyTFA zero-growth result. The provenance
audit found that claim has no producing script and records no model hash,
reference database, medium, objective or parameters. This script is that
producing script, and it writes all of them down.

The ETFL model file carries no metabolite annotations at all, so the seed ids
come from the ETFL repository's own lexicon rather than from the model -- which
is exactly why the source ships one.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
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

# Every data path is written out in full, so that a release that moves these
# files (stoika keeps them under models/) can rewrite each one.
DB_NATIVE = ROOT / "models/e_coli/iJO1366/thermo.thermodb"
LEXICON = ROOT / "models/e_coli/iJO1366/lexicon.csv"
COMP = ROOT / "models/e_coli/iJO1366/compartments.json"

#: Per case: the reference package pyTFA is given. Both cases get the SOURCE
#: package, never eQuilibrator -- pyTFA cannot load that one, so using it would
#: make the pair unmatched.
CASE_PACKAGE = {
    "PUB_EC": {"thermo": DB_NATIVE, "lexicon": LEXICON,
               "compartments": ROOT / "models/e_coli/e_coli_core/compartments.json",
               "transpose": True},
    "PUB_SC": {"thermo": ROOT / "models/yeast/yeast8.3.4/thermo/thermo.json",
               "lexicon": ROOT / "models/yeast/yeast8.3.4/thermo/lexicon.csv",
               "compartments": ROOT / "models/yeast/yeast8.3.4/compartments.json",
               "transpose": True},
    "PUB_HS": {"thermo": ROOT / "models/human/recon3d/thermo.json",
               "lexicon": ROOT / "models/human/recon3d/lexicon.csv",
               "compartments": ROOT / "models/human/recon3d/compartments.json",
               "transpose": True},
}


def read_thermo_db(path: Path) -> dict:
    """pyTFA's own loader reads its pickled container; the Recon3D package was
    converted to JSON for STRATA and carries the identical schema (metabolites
    keyed by compound id with deltaGf_std / deltaGf_err / struct_cues / pKa /
    nH_std / charge_std, plus cues and units). Hand pyTFA the dict either way --
    `ThermoModel` takes a mapping, not a file."""
    if path.suffix == ".json":
        return json.loads(path.read_text())
    from pytfa.io import load_thermoDB
    return load_thermoDB(str(path))


def compartments_in_pytfa_convention(path: Path) -> dict:
    """Transpose a compartment table written in this package's convention.

    `membranePot[src][dest]` means V_src - V_dest here and V_dest - V_src in
    pyTFA, so the same physics is the same table with every entry negated.
    Handing pyTFA an untransposed file would give it the mirrored field, which
    is a different experiment, not a matched one.
    """
    data = json.loads(path.read_text())
    out = {}
    for comp, d in data.items():
        d = dict(d)
        mp = d.get("membranePot")
        if isinstance(mp, dict):
            d["membranePot"] = {k: -float(v) for k, v in mp.items()}
        out[comp] = d
    return out


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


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
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="PUB_EC")
    ap.add_argument("--rep", type=int, default=0)
    ap.add_argument("--ledger", default="phase",
                     choices=("phase", "followup", "fig123"))
    ap.add_argument("--out", default=str(OUT / "tfa_pytfa_source_package.json"))
    ap.add_argument("--compartments", default=None,
                    help="compartment curation; transposed into pyTFA's sign "
                         "convention when --transpose is given")
    ap.add_argument("--transpose", action="store_true",
                    help="negate membranePot so a file written in this "
                         "package's convention states the same physics to pyTFA")
    a = ap.parse_args()

    import cobra
    import gurobipy as gp
    import pytfa
    from pytfa.io import load_thermoDB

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

    pkg = CASE_PACKAGE[a.case]
    if a.compartments is None:
        a.compartments = str(pkg["compartments"])
        a.transpose = a.transpose or pkg["transpose"]
    rec = REG[a.case]
    model_path = ROOT / rec["canonical_path"]
    biomass = rec["objective_reactions"][0]

    report = {
        "case": a.case, "framework": "pytfa",
        "identities": {
            "model": str(model_path.relative_to(ROOT)), "model_sha256": sha(model_path),
            "thermo_db": str(pkg["thermo"].relative_to(ROOT)),
            "thermo_db_sha256": sha(pkg["thermo"]),
            "lexicon": str(pkg["lexicon"].relative_to(ROOT)),
            "lexicon_sha256": sha(pkg["lexicon"]),
            "compartments": str(COMP.relative_to(ROOT)), "compartments_sha256": sha(COMP),
            "objective": biomass, "objective_direction": "max",
        },
        "phases": {},
    }
    try:
        t = time.monotonic()
        m = cobra.io.load_json_model(str(model_path))
        report["phases"]["load"] = time.monotonic() - t

        t = time.monotonic()
        db = read_thermo_db(pkg["thermo"])
        report["identities"]["thermo_db_units_as_read"] = str(db.get("units"))

        # the source's own lexicon, because the source's own model has no
        # annotations to resolve against
        lex = {}
        with open(pkg["lexicon"], newline="") as fh:
            for row in csv.reader(fh):
                if len(row) >= 2 and row[1] and row[1] != "seed_id":
                    lex[row[0]] = row[1]
        mapped = 0
        for met in m.metabolites:
            sid = lex.get(met.id)
            if sid and sid in db["metabolites"]:
                met.annotation["seed_id"] = sid
                mapped += 1
        report["lexicon_entries"] = len(lex)
        report["metabolites_mapped"] = mapped
        report["metabolites_total"] = len(m.metabolites)

        m.reactions.get_by_id(biomass).lower_bound = 0.0
        m.objective = biomass
        tm = pytfa.ThermoModel(db, m)
        comp_path = Path(a.compartments).resolve()
        tm.compartments = (compartments_in_pytfa_convention(comp_path)
                           if a.transpose else json.loads(comp_path.read_text()))
        report["identities"]["compartments"] = str(comp_path.relative_to(ROOT.resolve()))
        report["identities"]["compartments_sha256"] = sha(comp_path)
        report["identities"]["compartments_transposed_for_pytfa"] = bool(a.transpose)
        report["identities"]["membrane_potentials_used"] = {
            c: d.get("membranePot") for c, d in tm.compartments.items()}
        report["phases"]["thermo_init"] = time.monotonic() - t

        t = time.monotonic(); tm.prepare(); report["phases"]["prepare"] = time.monotonic() - t

        # matched to the STRATA arm's placement: thermodynamic data read,
        # nothing built yet. convert() is what reads the bounds into the big-M.
        report["declared_medium"] = apply_declared_medium(tm, a.case)

        t = time.monotonic(); tm.convert(); report["phases"]["convert"] = time.monotonic() - t

        gm = tm.solver.problem
        gm.update()
        g_rows = [c.ConstrName for c in gm.getConstrs()
                  if c.ConstrName.startswith("G_")]
        computed = [r.id for r in tm.reactions
                    if (getattr(r, "thermo", None) or {}).get("computed")]
        errs = [r.thermo.get("deltaGRerr") for r in tm.reactions
                if (getattr(r, "thermo", None) or {}).get("computed")]
        report["structure"] = {
            "vars": gm.NumVars, "rows": gm.NumConstrs, "nnz": gm.NumNZs,
            "binaries": gm.NumBinVars, "gibbs_rows": len(g_rows),
            "reactions_with_computed_dG": len(computed),
            "deltaGRerr": ({"n": len(errs), "min": min(errs), "max": max(errs),
                            "median": sorted(errs)[len(errs) // 2],
                            "n_ge_1e6": sum(1 for e in errs if e >= 1e6)}
                           if errs else None),
        }

        s = B.profile_settings("N_BASE_CERTIFIED", 0, PL.LIMIT_TFA_S)
        B.apply_profile(gm, s)
        report["profile_digest"] = B.verify(gm, s, where="strata_measure_tfa_pytfa")["profile_digest"]

        aid = PL.reserve("qualification", "milp", framework="pytfa",
                         case_id=a.case, task="tfa_biomass_max",
                         operation="source_etfl_alberty",
                         run_id="pp_tfa_qualification", repetition=a.rep)
        report["attempt_id"] = aid
        PL.native_started(aid)
        t = time.monotonic(); gm.optimize(); report["solve_s"] = time.monotonic() - t

        ev = {"status_code": int(gm.Status),
              "accepted_optimal": int(gm.Status) == gp.GRB.OPTIMAL,
              "solution_count": gm.SolCount, "nodes": gm.NodeCount,
              "solver_runtime_s": gm.Runtime}
        if gm.SolCount:
            ev.update({"objective": gm.ObjVal, "best_bound": gm.ObjBound,
                       "mip_gap": gm.MIPGap,
                       "zero_growth_boundary": abs(gm.ObjVal) < 1e-6})
        report["evidence"] = ev
        PL.finish(aid, "completed", status=str(ev["status_code"]),
                  objective=ev.get("objective"))
    except Exception as exc:
        import traceback
        report["error"] = f"{type(exc).__name__}: {exc}"
        report["traceback"] = traceback.format_exc()[-1500:]

    Path(a.out).write_text(json.dumps(report, indent=2, default=str) + "\n")
    print(json.dumps({"framework": "pytfa",
                      "mapped": report.get("metabolites_mapped"),
                      "gibbs": report.get("structure", {}).get("gibbs_rows"),
                      "obj": report.get("evidence", {}).get("objective"),
                      "status": report.get("evidence", {}).get("status_code"),
                      "err": report.get("error")}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
