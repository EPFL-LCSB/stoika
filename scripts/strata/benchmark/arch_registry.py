#!/usr/bin/env python
"""Freeze ONE complete emitted numerical problem, losslessly.

The benchmark object is the optimisation problem pyTFA's pipeline emits for
iJO1366 -- not a claim that its biology is right. Its charge policy, means,
uncertainty intervals, unit convention and reaction coverage are recorded as
found and are NOT altered to resemble STRATA's. Reconstructing it through the
generic mathematical layer endorses none of it.

Everything decision-relevant is exported in emitted order: variable ids,
domains and bounds; ordered sparse rows with senses and right-hand sides; the
objective with its constant and direction; and every general/indicator/SOS
construct if any exist. Floats are stored losslessly via float.hex(), because a
rounded human-readable table cannot regenerate an input and an MPS round-trip
proves only that Gurobi can reload its own file -- not that two independent
reconstructions match.
"""

from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

from stoika.repo_root import repository_root, source_revision  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts" / "strata"))
#: ARCH_OUT redirects a whole campaign (registries read, artefacts written) to
#: another directory; unset, every path is the published v1 one.
OUT = ROOT / os.environ.get("ARCH_OUT", "results/strata/benchmark/run")

#: lossless float round trip
fx = float.hex
unfx = float.fromhex


def _sense_and_rhs(c):
    """Gurobi rows carry one sense and one RHS; record both verbatim."""
    return c.Sense, fx(float(c.RHS))


#: LP and MILP are separate declared problem classes, not one benchmark with a
#: knob. They differ in what the solver does, in what the interface must return
#: (an LP has duals and reduced costs; a MILP has a bound, a gap and a tree), in
#: which solver parameters are even meaningful, and -- decisively for any
#: conclusion drawn here -- by one to two orders of magnitude in solve time, so
#: the same absolute interface cost is a different FRACTION in each.
PROBLEM_CLASSES = {
    "milp": "pyTFA big-M TFA, as emitted by its own pipeline",
    "lp": "COBRApy FBA, as emitted by its own pipeline",
    #: the directionality MILP with thermodynamics REMOVED. Both pipelines can
    #: emit it, which is what makes a fair pyTFA-vs-STRATA comparison possible
    #: at all: no thermodynamic database, so no coverage difference, no dG mean
    #: or uncertainty difference, and no unit convention to reconcile. What is
    #: left is the directionality encoding and the implementation.
    "milp_nothermo": "directionality MILP, no thermodynamics",
}

#: which pipeline emitted a milp_nothermo registry
NOTHERMO_SOURCES = {
    "pytfa": ("pyTFA, its own pipeline, with no metabolite resolved to the "
              "thermodynamic database -- so every reaction comes out "
              "thermo['computed'] == False and no Gibbs row is emitted"),
    "strata": ("STRATA, its own pipeline, a bare ThermoModel through "
               "build_tfba_problem(representation='compact')"),
}


def _build_nothermo(case_id: str, source: str, strip_thermo: bool = True):
    """Emit the no-thermodynamics directionality MILP from one pipeline.

    Neither tool has a "no thermo" switch, so each is driven down the path it
    already takes when the data is absent -- nothing is monkeypatched and no
    private branch is forced.

    pyTFA: its own builder, with the seed_id annotation step omitted. With no
    metabolite resolved, MetaboliteThermo leaves deltaGf_std at its 1e3 no-data
    sentinel, which trips the `> 0.9 * BIGM_DG` test, so `_prepare_reaction`
    marks every reaction `computed = False` and `_convert_reaction` takes the
    else-branch: FU/BU binaries and SU_/UF_/UR_ rows, no Gibbs block.

    STRATA: a bare ThermoModel, which has no thermodynamic data to prepare, in
    the `compact` representation -- the one whose docstring states it exists so
    a comparison against pyTFA can hold the FORMULATION fixed.
    """
    import arch_medium as MED
    import arch_nothermo as NT
    import strata_measure_variability as V

    if source == "pytfa":
        import csv as _csv
        import cobra
        import pytfa
        import strata_measure_tfa_pytfa as P

        pkg = P.CASE_PACKAGE[case_id]
        m = cobra.io.load_json_model(str(ROOT / V.REG[case_id]["canonical_path"]))
        medium_report = MED.apply_medium(m, case_id)   # before prepare/convert
        db = P.read_thermo_db(Path(pkg["thermo"]))
        # the annotation loop of V._build_pytfa_model is deliberately NOT run
        comp = (P.compartments_in_pytfa_convention(Path(pkg["compartments"]))
                if pkg.get("transpose")
                else json.loads(Path(pkg["compartments"]).read_text()))
        tm = pytfa.ThermoModel(db, m)
        tm.compartments = comp
        tm.prepare()
        tm.convert()
        computed = sum(1 for r in tm.reactions
                       if getattr(r, "thermo", {}).get("computed"))
        if computed:
            raise RuntimeError(
                f"{computed} reactions still carry thermodynamics; this is "
                "meant to be the NO-thermo problem")
        tm._arch_medium = medium_report
        # the Gibbs block is absent, so every LogConcentration column is an
        # orphan; with Presolve=0 they would survive into every solve. The
        # framework arm opts out here so it can TIME the strip separately --
        # it is our operation, not pyTFA's, and belongs in its own column.
        if strip_thermo:
            tm._arch_stripped = NT.strip_from_optlang(tm)
        return tm, tm

    if source == "strata":
        from stoika.io import load_model_auto_detect
        from stoika.core.thermo_model import ThermoModel
        from stoika.optim.problem_builder import ProblemBuilder
        from stoika.solvers import GurobiInterface
        from stoika.solvers.config import DEFAULT_MILP_CONFIG

        base = load_model_auto_detect(str(ROOT / V.REG[case_id]["canonical_path"]))
        tm = ThermoModel(id_or_model=base, name=f"nothermo_{case_id}")
        medium_report = MED.apply_medium(tm, case_id)   # before the build
        ap = ProblemBuilder().build_tfba_problem(tm, representation="compact")
        stripped = NT.strip_from_abstract(ap)
        si = GurobiInterface(model_name=f"nothermo_{case_id}")
        si.build_problem_from_abstract(ap, config=DEFAULT_MILP_CONFIG)
        si._solver_problem.setParam("OutputFlag", 0)
        si._arch_medium = medium_report
        si._arch_stripped = stripped
        #: (owner of the native model, owner of the reaction list)
        return si, tm

    raise ValueError(f"unknown no-thermo source {source!r}")


def export(case_id: str, dest: Path, problem_class: str = "milp",
           source: str = "") -> dict:
    import arch_medium as MED
    import strata_measure_variability as V

    if problem_class not in PROBLEM_CLASSES:
        raise ValueError(f"unknown problem class {problem_class!r}")

    t0 = time.monotonic()
    model = None
    stripped_report = None
    if problem_class == "milp_nothermo":
        handle, reaction_source = _build_nothermo(case_id, source)
        medium_report = getattr(handle, "_arch_medium", None)
        stripped_report = getattr(handle, "_arch_stripped", None)
        if source == "strata":
            gm = handle._solver_problem          # native, no optlang queue
        else:
            model = handle
            gm = model.solver.problem
    elif problem_class == "milp":
        model = V._build_pytfa_model(case_id, apply_medium=True)
        medium_report = getattr(model, "_arch_medium", None)
        gm = model.solver.problem
        reaction_source = model
    else:
        import cobra
        model = cobra.io.load_json_model(
            str(ROOT / V.REG[case_id]["canonical_path"]))
        # the medium is applied BEFORE the solver is attached, so the emitted
        # problem carries it rather than being patched afterwards
        medium_report = MED.apply_medium(model, case_id)
        model.solver = "gurobi"
        gm = model.solver.problem
        reaction_source = model

    # BOTH updates, in this order, and neither is optional -- for any model
    # that goes through optlang.
    #
    # optlang keeps its own queue of pending modifications and flushes it to
    # the native model only in ITS update(). Calling the native update() alone
    # flushes what gurobipy has already been told about and silently leaves the
    # LAST constraint behind: on iJO1366 that is 9,553 rows against optlang's
    # authoritative 9,554. The short model loads, solves and reports optimal,
    # so nothing announces the missing row.
    #
    # This exporter previously did the native update only, and every
    # pyTFA-derived MILP registry it wrote was one row short. It also produced
    # a header/array count mismatch that was misdiagnosed as stale
    # lazy-variable materialisation: the header was right, and the arrays were
    # the ones missing a row. The assertion below is why that cannot recur.
    if model is not None:
        model.solver.update()
    gm.update()
    if model is not None:
        native_rows, optlang_rows = gm.NumConstrs, len(model.solver.constraints)
        if native_rows != optlang_rows:
            raise RuntimeError(
                f"native model has {native_rows} rows but optlang holds "
                f"{optlang_rows}; a pending modification was not flushed")
    acquisition_s = time.monotonic() - t0

    variables, rows = [], []
    vindex = {}
    for i, v in enumerate(gm.getVars()):
        vindex[v.VarName] = i
        variables.append({"i": i, "name": v.VarName, "lb": fx(float(v.LB)),
                          "ub": fx(float(v.UB)), "vtype": v.VType,
                          "obj": fx(float(v.Obj))})
    A = gm.getA().tocsr()
    for j, c in enumerate(gm.getConstrs()):
        sense, rhs = _sense_and_rhs(c)
        lo, hi = A.indptr[j], A.indptr[j + 1]
        terms = [[int(A.indices[k]), fx(float(A.data[k]))] for k in range(lo, hi)]
        rows.append({"j": j, "name": c.ConstrName, "sense": sense, "rhs": rhs,
                     "terms": terms})

    gen = []
    if gm.NumGenConstrs:
        gen = [{"name": g.GenConstrName, "type": int(g.GenConstrType)}
               for g in gm.getGenConstrs()]
    sos = [{"type": int(s.SOSType)} for s in gm.getSOSs()] if gm.NumSOS else []

    # The flux map is built AFTER the arrays, and the counts are derived from
    # the arrays that were actually written rather than re-read off the live
    # model afterwards.
    #
    # The reason is worth recording, because the first version of this exporter
    # drew the WRONG conclusion from it. Touching ``reaction.forward_variable``
    # on an optlang-backed model reaches through to the solver and flushes
    # optlang's pending-modification queue, which moved NumConstrs from 13,768
    # to 13,769 between the header and the arrays. That was read as the header
    # being stale from lazy variable materialisation, and the header was
    # "corrected" down to 13,768. It was the opposite: the flush revealed the
    # TRUE count, and the arrays were the ones missing a row. Both updates are
    # now taken explicitly above, before anything is read, and asserted against
    # optlang's own count -- so this ordering no longer changes any number, and
    # the note survives only as a warning about the inference.
    #
    # The two pipelines name the flux columns through different APIs: cobra and
    # pyTFA expose Variable objects, STRATA exposes the names directly.
    flux_map = {}
    for r in reaction_source.reactions:
        if hasattr(r, "forward_variable_name"):
            f, b = r.forward_variable_name, r.reverse_variable_name
        else:
            f = getattr(r.forward_variable, "name", None)
            b = getattr(r.reverse_variable, "name", None)
        if f in vindex and b in vindex:
            flux_map[r.id] = {"forward": f, "reverse": b}

    payload = {
        "registry_version": 1,
        "case_id": case_id,
        "problem_class": problem_class,
        "emitted_by": source or ("pytfa" if problem_class == "milp" else "cobrapy"),
        "source": (f"{PROBLEM_CLASSES[problem_class]} -- "
                   f"{NOTHERMO_SOURCES[source]}"
                   if problem_class == "milp_nothermo"
                   else PROBLEM_CLASSES[problem_class]),
        "model_sense": int(gm.ModelSense),
        "objective_constant": fx(float(gm.ObjCon)),
        "counts": {
            "variables": len(variables), "rows": len(rows),
            "binaries": sum(1 for v in variables if v["vtype"] == "B"),
            "integers": sum(1 for v in variables if v["vtype"] in ("B", "I")),
            "nonzeros": sum(len(r["terms"]) for r in rows),
            "gen_constrs": len(gen), "sos": len(sos),
            "quadratic_rows": gm.NumQConstrs,
        },
        "counts_source": ("derived from the exported arrays, not re-read off "
                          "the live model after the flux map was built"),
        "variables": variables, "rows": rows,
        "general_constraints": gen, "sos": sos,
        "flux_map": flux_map,
        "medium": medium_report,
        "thermo_columns_stripped": stripped_report,
        "units_metadata": {
            "gibbs": ("kcal/mol as the reference pipeline records it; NOT "
                      "rescaled here. Coefficients are replayed verbatim."
                      if problem_class == "milp" else
                      "no Gibbs rows in this class; fluxes in mmol/gDW/h as "
                      "the source model records them"),
        },
        "provenance": {
            "exported_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            # None in a copy without .git (release archive, ZIP download).
            "git_head": source_revision(ROOT),
            "acquisition_seconds": acquisition_s,
            "note": ("acquisition/preparation time is recorded here and is NOT "
                     "charged to any comparative route"),
        },
    }
    body = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    payload["hashes"] = {
        "content_sha256": hashlib.sha256(body.encode()).hexdigest(),
        "ordered_variables_sha256": hashlib.sha256(
            "\n".join(f"{v['name']}|{v['lb']}|{v['ub']}|{v['vtype']}|{v['obj']}"
                      for v in variables).encode()).hexdigest(),
        "ordered_rows_sha256": hashlib.sha256(
            "\n".join(f"{r['name']}|{r['sense']}|{r['rhs']}|"
                      + ";".join(f"{i}:{c}" for i, c in r["terms"])
                      for r in rows).encode()).hexdigest(),
    }
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(payload, sort_keys=True) + "\n")
    return payload


def load(path: Path) -> dict:
    return json.loads(Path(path).read_text())


def registry_path(case: str, problem_class: str, source: str = "") -> Path:
    """One file per (case, class, emitting pipeline).

    The plain MILP file keeps its original name so every artefact already
    written against it stays addressable. A no-thermo registry is named for the
    pipeline that emitted it, because the whole point is that there are TWO of
    them and they are not the same file.
    """
    if problem_class == "milp":
        return OUT / f"registry_{case}.json"
    if problem_class == "milp_nothermo":
        if source not in NOTHERMO_SOURCES:
            raise ValueError(f"milp_nothermo needs a source, got {source!r}")
        return OUT / f"registry_{case}_nothermo_{source}.json"
    return OUT / f"registry_{case}_lp.json"


if __name__ == "__main__":
    if any(a in ("-h", "--help") for a in sys.argv[1:]):
        print("usage: arch_registry.py [CASE [lp|milp [SOURCE]]]  "
              "(CASE: PUB_EC, PUB_SC or PUB_HS; default PUB_EC milp)\n\n" + (__doc__ or ""))
        sys.exit(0)
    case = sys.argv[1] if len(sys.argv) > 1 else "PUB_EC"
    pc = sys.argv[2] if len(sys.argv) > 2 else "milp"
    src = sys.argv[3] if len(sys.argv) > 3 else ""
    dest = registry_path(case, pc, src)
    p = export(case, dest, pc, src)
    print(json.dumps({"case": case, "problem_class": pc, "emitted_by": src or "-",
                      "counts": p["counts"], "hashes": p["hashes"],
                      "acquisition_seconds": p["provenance"]["acquisition_seconds"],
                      "bytes": dest.stat().st_size}, indent=2))
