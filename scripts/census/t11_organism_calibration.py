#!/usr/bin/env python
"""Stage C2 — the other two organisms, and the presolve parity check.

Stage C (``t10_scale_calibration.py``) measured one organism and found that
cost tracks ``k*`` rather than pool size.  That finding is exactly why it
cannot budget the other two: ``k*`` is a property of an organism, its medium
and its growth requirement, so *P. putida* and *S. oneidensis* have to be
measured rather than projected.

Two questions are answered on the same instances, because building them is the
expensive part:

1. **Does the chapter replicate across organisms?**  Three models, each with a
   curated thermodynamic database, curated compartment data and a NAMED,
   documented medium -- not the hand-frozen background the first biological
   cases used.
2. **Is ``Presolve = 2`` safe?**  Every cell that completes is re-run at
   ``Presolve = 0`` and every reported integer compared.  The repository has
   twice recorded presolve returning a wrong optimum *with a matching bound*,
   which no single-route run can detect.

WHY NOT THE SUBSYSTEM TIERS.  Neither ``iJN1462`` nor ``iSO783`` carries
subsystem annotations -- both report one empty subsystem for every reaction,
and neither SBML file contains groups.  Stage C's tier ladder therefore cannot
be replicated, and a stoichiometric substitute invented here would make the
three organisms incomparable in a way no reader could check.  Two
organism-agnostic pools replace it: **A**, the uptake exchanges the named
medium leaves open; **B**, every non-exchange reaction.  ``iML1515``'s tiers
stay in ``t10`` as what they are, an E.-coli-only instrument.

EVERY INSTANCE IS REBUILT PER CELL.  Stage C reused one model across its tiers.
A parity check may not: the two routes must differ in ``Presolve`` and in
nothing else, and a model that has already been through
``build_superset_context`` is not the same object it was.  The extra build cost
is the price of the claim.

    python scripts/census/t11_organism_calibration.py --plan
    python scripts/census/t11_organism_calibration.py --run
    python scripts/census/t11_organism_calibration.py --run --organisms iSO783
    python scripts/census/t11_organism_calibration.py --run --no-parity
"""

from __future__ import annotations

import argparse
import json
import logging
import os
from pathlib import Path
import sys
import time

REPO = Path(__file__).resolve().parents[2]


def census_folder(name):
    """The folder under results/census/ of a phase named as the records name it
    (recorded_names.json); any other name is returned unchanged."""
    import json
    import os
    spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'recorded_names.json')
    with open(spec, encoding="utf-8") as handle:
        return json.load(handle)["folders"].get(name, name)

sys.path.insert(0, str(REPO / "scripts" / "census"))

from census_engine_adapter import make_solver_config  # noqa: E402
from census_ledger import CensusLedger  # noqa: E402
from t10_scale_calibration import InstanceRefused  # noqa: E402

PHASE_ID = "census_organisms_20260927"
RES = REPO / "results" / "census" / census_folder(PHASE_ID)
DOC = REPO / "results" / "census" / census_folder(PHASE_ID)
LEDGER = RES / "phase_ledger.jsonl"

CALL_CAP = 900
WALL_CAP = 4 * 3600
PER_SOLVE_SEC = 300.0
PER_CELL_WALL_SEC = 600.0
MARGINAL_ATTEMPTS = 3
CONDITIONING_BLOCK = 24
BUILD_BLOCK = 2

#: Carried unchanged from Stage C so the E. coli cells stay comparable with the
#: tier ladder already measured.
GROWTH_FRACTION = 0.1

#: The two presolve routes.  2 is what CENSUS requests everywhere and is a
#: recorded deviation from the contract's 0; 0 is the contract.  Discovery first,
#: then the same cell again under the certificate setting.
PRESOLVE_ROUTES = [2, 0]

ORGANISM = {
    "iML1515": {
        "species": "Escherichia coli K-12 MG1655",
        "path": "models/e_coli/iML1515/model.json",
        "medium": "data/media/e_coli/m9_glucose.json",
        "thermo": "models/e_coli/iML1515/thermo.json",
        "compartments": "models/e_coli/e_coli_core/compartments.json",
        "lexicon": "models/e_coli/iML1515/lexicon.csv",
        "biomass": "BIOMASS_Ec_iML1515_core_75p37M",
        # 1 295 of 1 877 metabolites carry a non-zero charge
        "allow_uninformative_charge_vector": False,
        "restore_note": None,
    },
    "iJN1462": {
        "species": "Pseudomonas putida KT2440",
        # NOT models/pseudomonas/iJN1462.xml.  The annotated file is the one the
        # 2026-08-09 curation was built against, and it already carries the
        # compartment remap of freeze assertion 2 (Cytosol/Periplasm/
        # Extra_organism -> c/p/e; see logs/census/curate_iJN1462.timing.json,
        # "remapped_compartments": true).  Without the remap the curated
        # conditions attach to phantom compartments and the real ones silently
        # run at pH 7.0 and 0 mV.
        "path": "models/pseudomonas/iJN1462/model_curated.xml",
        "medium": "data/media/pseudomonas/minimal.json",
        "thermo": "models/pseudomonas/iJN1462/thermo.json",
        "compartments": "models/pseudomonas/iJN1462/compartments.json",
        # No lexicon exists for this organism; the curation matched through BiGG
        # annotations, and 62.13 % of non-exchange reactions carry a dG as a
        # result.  Verified at build time, not trusted -- see FREEZE 5.
        "lexicon": None,
        "biomass": "BiomassKT2440_WT3",
        # 1 470 of 2 155 metabolites carry a non-zero charge
        "allow_uninformative_charge_vector": False,
        "restore_note": (
            "gitignored (.gitignore:263); regenerate with "
            "`python scripts/census/_curate_ijn1462.py --remap-compartments` or "
            "copy from the main checkout"
        ),
    },
    "iSO783": {
        "species": "Shewanella oneidensis MR-1",
        "path": "models/shewanella/iSO783/model.xml",
        "medium": "data/media/shewanella/minimal.json",
        "thermo": "models/shewanella/iSO783/thermo.json",
        "compartments": "models/shewanella/iSO783/compartments.json",
        "lexicon": None,
        "biomass": "Biomass",
        # 0 of 713 metabolites carry a non-zero charge.  prepare_thermo_data
        # RAISES on such a model unless this is declared, and it is right to:
        # every F*Sum(nu z psi) membrane term in it is identically 0.0, which is
        # indistinguishable from a correct answer for an uncharged
        # translocation.  Declaring it is the only way to run the organism, and
        # the declaration is a CLAIM BOUNDARY the chapter must state: this
        # model's transport thermodynamics carries no electrochemical term.
        "allow_uninformative_charge_vector": True,
        "restore_note": None,
    },
}
ORGANISM_ORDER = ["iSO783", "iML1515", "iJN1462"]  # smallest model first
POOL_ORDER = ["A", "B"]
ARMS = ["fba", "tfba"]

POOL_DOC = {
    "A": "uptake exchanges the named medium leaves open",
    "B": "every non-exchange reaction",
}

log = logging.getLogger("census.t11")


# ---------------------------------------------------------------------------
def medium_entries(organism: str) -> list[dict]:
    raw = json.loads((REPO / ORGANISM[organism]["medium"]).read_text())
    return list(raw.get("exchange_constraints", raw))


def counted_for(model, organism: str, pool: str) -> list[str]:
    """The counted universe of one pool.

    The three balancing species the media leave bidirectional -- H2O, CO2 and
    H+ -- are excluded from BOTH pools in every organism.  They are not uptake
    decisions, and counting them would make ``k*`` depend on a bound convention
    rather than on the biology.
    """
    rids = {r.id for r in model.reactions}
    if pool == "A":
        return sorted(
            e["reaction_id"]
            for e in medium_entries(organism)
            if e["lower_bound"] < 0 and e["upper_bound"] <= 0
            and e["reaction_id"] in rids
        )
    if pool == "B":
        return sorted(
            r.id
            for r in model.reactions
            if not (getattr(r, "is_exchange", False) or r.id.startswith("EX_"))
        )
    raise ValueError(f"unknown pool {pool!r}")


def build_instance(organism: str, arm: str, *,
                   growth_fraction: float = GROWTH_FRACTION):
    """Load, clamp, apply the named medium, attach thermo, pin growth.

    Eight freeze assertions, every one of which REFUSES.  Stage C learned that
    lesson the expensive way: its first run carried an assertion that recorded
    ``medium_applied: 0 of 27`` and ran anyway.  An assertion that does not stop
    the run is a log line.
    """
    from stoika.analysis.variability_analysis import flux_variability_analysis
    from stoika.io import load_model
    from stoika.model_setup.medium_setup import MediumSetupConfig, apply_medium
    from stoika.model_setup.thermo_setup import (
        ThermoSetupConfig,
        setup_thermo_model,
    )
    from stoika.solvers import GurobiInterface
    from stoika.utils.model_bounds import clamp_loaded_bounds

    spec = ORGANISM[organism]
    t0 = time.time()

    # -- FREEZE 1: the artefacts this cell needs are actually on disk -------
    # data/equilibrator_thermo/ and iJN1462_annotated.xml are both gitignored.
    # A fresh worktree has neither, and every downstream symptom of their
    # absence is a warning rather than an error.
    for label in ("path", "thermo", "compartments"):
        target = REPO / spec[label]
        if not target.exists():
            note = spec.get("restore_note") or "restore it before running"
            raise InstanceRefused(
                f"{organism}: {spec[label]} is missing -- {note}")

    model = load_model(str(REPO / spec["path"]))
    clamp_loaded_bounds(model, lower_clamp=-100.0, upper_clamp=100.0)

    # -- FREEZE 2: the two arms are deliberately different objects ----------
    # Omitting the thermo file does NOT give an FBA model: setup_thermo_model
    # never raises, and the result carries every directionality binary and the
    # whole log-concentration layer with zero dG rows -- same LP optimum, a
    # different matrix.  Calling that "the FBA arm" would compare a TFBA matrix
    # against a TFBA matrix and report the difference as thermodynamics.
    if arm == "tfba":
        tcfg = ThermoSetupConfig(
            thermo_data_filepath=REPO / spec["thermo"],
            compartment_data_filepath=REPO / spec["compartments"],
            lexicon_filepath=(REPO / spec["lexicon"]) if spec["lexicon"] else None,
            allow_uninformative_charge_vector=bool(
                spec["allow_uninformative_charge_vector"]),
        )
    else:
        tcfg = ThermoSetupConfig(allow_fba_as_tfba=True)
    res = setup_thermo_model(model, config=tcfg)
    tm = res.thermo_model
    instance = dict(getattr(res, "thermo_instance", {}) or {})

    # -- FREEZE 3: the thermodynamic arm must BE thermodynamic --------------
    # There is no lexicon for P. putida or S. oneidensis.  A database that fails
    # to resolve is a warning; the model it returns is FBA wearing a TFBA
    # matrix.  The engine already grades this on the outcome, so read its
    # verdict rather than reimplementing the predicate.
    want = "tfba" if arm == "tfba" else "fba_as_tfba"
    got = instance.get("instance_class")
    if got != want:
        raise InstanceRefused(
            f"{organism}/{arm}: the engine graded this instance {got!r}, not "
            f"{want!r}; {instance.get('n_reactions_with_dg')} of "
            f"{instance.get('n_reactions_non_exchange')} non-exchange reactions "
            f"carry a dG")

    # -- FREEZE 4: the curated compartment conditions must actually apply ---
    # _load_compartment_data matches strictly by id with no name fallback.  A
    # model whose compartments are named Cytosol/Periplasm/Extra_organism keeps
    # the engine defaults (pH 7.0, 0 mV) while the curated file attaches to
    # three phantoms, and nothing errors.  This is what proves a restored
    # iJN1462_annotated.xml is the remapped one.
    curated = set(json.loads((REPO / spec["compartments"]).read_text()))
    per_compartment: dict[str, int] = {}
    for m in tm.metabolites:
        c = getattr(m, "compartment", None)
        per_compartment[str(c)] = per_compartment.get(str(c), 0) + 1
    uncurated = sorted(c for c in per_compartment if c not in curated)
    if arm == "tfba" and uncurated:
        raise InstanceRefused(
            f"{organism}: model compartment(s) {uncurated} hold metabolites but "
            f"are absent from {spec['compartments']} (which is keyed "
            f"{sorted(curated)}); the curated conditions are attached to "
            f"phantoms and these run at the engine defaults")

    # -- FREEZE 5: the medium must apply, through the right entry point -----
    # io.load_medium_from_file returns {}; BaseMetabolicModel.apply_medium
    # CLOSES exchanges on our schema and reports success.
    entries = medium_entries(organism)
    med = apply_medium(
        model=tm,
        medium_identifier=str(REPO / spec["medium"]),
        config=MediumSetupConfig(
            default_uptake_bound=-100.0, default_secretion_bound=100.0,
            close_initial_exchanges="all_exchanges",
            open_initial_exchanges="secretions_only",
            validate_carbon_source=False, validate_essential_nutrients=False),
    )
    if not med.success:
        raise InstanceRefused(f"{organism}: medium application failed: {med.errors}")
    n_applied = int(getattr(med, "constraints_applied", 0))
    if n_applied == 0:
        raise InstanceRefused(
            f"{organism}: the medium applied 0 of {len(entries)} constraints "
            f"while reporting success; this is the wrong-entry-point failure "
            f"mode")
    tm._thermo_data_loaded = True
    tm._thermo_problem_dirty = False

    # -- FREEZE 6: the biomass reaction named must exist --------------------
    try:
        bm = tm.reactions.get_by_id(spec["biomass"])
    except Exception as exc:  # noqa: BLE001
        raise InstanceRefused(
            f"{organism}: biomass reaction {spec['biomass']!r} not in the "
            f"model ({type(exc).__name__})") from exc

    # -- FREEZE 7: the instance must be able to grow ------------------------
    # Without a growth requirement k* is 0 and every support is empty: the task
    # is satisfiable by background alone and "proof-complete" is true and
    # vacuous.  Stage C's first run shipped exactly that.
    cfg = make_solver_config(PER_SOLVE_SEC, seed=0)
    fva = flux_variability_analysis(
        tm, reaction_list=[spec["biomass"]], fraction_of_optimum=0.0,
        lp_relaxation_only=(arm == "fba"), auto_discover_variables=False,
        use_fva_preprocessing=False, processes=1,
        solver_interface_prototype=GurobiInterface(), solver_config=cfg)
    row = fva.loc[spec["biomass"]]
    mu_max = float(row.get("maximum", row.get("max", float("nan"))))
    if not (mu_max > 0):
        raise InstanceRefused(
            f"{organism}/{arm}: mu_max = {mu_max} on {Path(spec['medium']).stem}; "
            f"the instance cannot grow, so a growth requirement would make it "
            f"infeasible rather than harder")
    requirement = growth_fraction * mu_max
    bm.lower_bound = requirement
    tm._thermo_problem_dirty = True

    return tm, {
        "organism": organism,
        "species": spec["species"],
        "arm": arm,
        "model_file": spec["path"],
        "medium": Path(spec["medium"]).stem,
        "build_wall_sec": round(time.time() - t0, 3),
        "n_reactions": len(tm.reactions),
        "n_metabolites": len(tm.metabolites),
        "medium_applied": n_applied,
        "medium_entries": len(entries),
        "metabolites_per_compartment": per_compartment,
        "curated_compartments": sorted(curated),
        "lexicon": spec["lexicon"],
        "instance_class": got,
        "n_reactions_with_dg": instance.get("n_reactions_with_dg"),
        "n_reactions_non_exchange": instance.get("n_reactions_non_exchange"),
        "thermo_reaction_coverage": instance.get("thermo_reaction_coverage"),
        "declared_uninformative_charge_vector": bool(
            spec["allow_uninformative_charge_vector"]),
        "biomass_reaction": spec["biomass"],
        "mu_max": round(mu_max, 6),
        "growth_fraction": growth_fraction,
        "growth_requirement": round(requirement, 6),
    }


# ---------------------------------------------------------------------------
#: The integers a parity pair must agree on.  Wall-clock and solve counts are
#: expected to differ -- that is what presolve is for.  These are the reported
#: quantities, and a disagreement in any of them is a soundness finding.
PARITY_KEYS = ("z_star", "k_star_implied", "n_supports_found", "support_sizes",
               "completeness_state")


def compare_parity(a: dict, b: dict) -> dict:
    """Compare the two presolve routes of one cell, key by key.

    A ROUTE THAT DID NOT RUN IS NOT A ROUTE THAT DISAGREED.  The first
    version of this function compared the rows unconditionally, so a cell
    whose ``Presolve = 0`` route died in conditioning -- no ``z*`` recorded at
    all -- came back as a disagreement on every key and was reported as
    "PARITY FAILED ... this is a soundness finding".  It is not one: it is
    the third outcome section 3b already anticipates, where the contract
    setting cannot answer inside the budget and the deviation can.  Measured
    on iML1515 pool B, 2026-09-27: ``Presolve = 2`` certified z* in 244.9 s
    and ``Presolve = 0`` did not certify it in 300 s.

    So the comparison is only made when BOTH routes ran, and the three
    outcomes are distinct: ``agree``, ``differs_on`` (a real soundness
    finding), and ``not_comparable`` (one route never produced the numbers).
    """
    states = {a.get("presolve"): a.get("state"), b.get("presolve"): b.get("state")}
    if not all(v == "ran" for v in states.values()):
        return {
            "compared": [a.get("presolve"), b.get("presolve")],
            "comparable": False,
            "agree": None,
            "differs_on": {},
            "route_states": states,
            "why": ("one route never produced the reported integers, so there "
                    "is nothing to compare; this bounds where the deviation "
                    "has been checked, it is not a disagreement"),
        }
    diffs = {k: [a.get(k), b.get(k)] for k in PARITY_KEYS
             if a.get(k) != b.get(k)}
    return {
        "compared": [a.get("presolve"), b.get("presolve")],
        "comparable": True,
        "agree": not diffs,
        "differs_on": diffs,
        "route_states": states,
    }


def plan(organisms, arms, pools, parity: bool) -> dict:
    cells = []
    for org in ORGANISM_ORDER:
        if org not in organisms:
            continue
        for arm in ARMS:
            if arm not in arms:
                continue
            for pool in POOL_ORDER:
                if pool not in pools:
                    continue
                for ps in (PRESOLVE_ROUTES if parity else PRESOLVE_ROUTES[:1]):
                    cells.append({
                        "organism": org, "arm": arm, "pool": pool,
                        "presolve": ps,
                        "counted": POOL_DOC[pool],
                        "call_block": (BUILD_BLOCK + CONDITIONING_BLOCK
                                       + MARGINAL_ATTEMPTS + 2),
                    })
    return {
        "phase_id": PHASE_ID,
        "stage": "C2",
        "n_cells": len(cells),
        "max_calls": sum(c["call_block"] for c in cells),
        "call_cap": CALL_CAP,
        "per_solve_sec": PER_SOLVE_SEC,
        "cell_wall_cap_sec": PER_CELL_WALL_SEC,
        "marginal_attempts": MARGINAL_ATTEMPTS,
        "growth_fraction": GROWTH_FRACTION,
        "presolve_routes": PRESOLVE_ROUTES if parity else PRESOLVE_ROUTES[:1],
        "cells": cells,
        "self_terminating": (
            "pool B is attempted only where pool A stayed inside its caps; the "
            "Presolve = 0 route is attempted only where Presolve = 2 completed"),
        "parity_keys": list(PARITY_KEYS),
    }


# ---------------------------------------------------------------------------
def run_cell(tm, counted, *, organism, arm, pool, presolve, led, root):
    """Condition, then take the marginal alternative.  One cell, one route."""
    from census_engine_adapter import SolveTrace, build_shared_context
    from census_family_enumerator import enumerate_family
    from census_resources import read_trace

    n_j = len(counted)
    row = {"organism": organism, "arm": arm, "pool": pool,
           "presolve": presolve, "n_counted": n_j,
           "seeder_block_2J_plus_8": 2 * n_j + 8}
    t_cell = time.time()

    blk = led.reserve_block(CONDITIONING_BLOCK,
                            stage=f"t11_condition:{organism}:{arm}:{pool}:p{presolve}",
                            kind="milp", detail={"n_counted": n_j})
    t0 = time.time()
    try:
        ctx, cond_wall, _tr = build_shared_context(
            tm, counted, time_limit_sec=PER_SOLVE_SEC, gap=float("inf"),
            trace_root=root, seed=0, presolve=presolve)
        cond_trace = read_trace(root / "shared_context")
        led.settle_block(blk, event_ids=cond_trace["event_ids"])
    except Exception as exc:  # noqa: BLE001
        led.settle_block(blk, event_ids=[])
        row.update(state="error_conditioning",
                   why=f"{type(exc).__name__}: {exc}",
                   conditioning_wall_sec=round(time.time() - t0, 2))
        log.error("    conditioning raised after %.1f s: %s: %s",
                  time.time() - t0, type(exc).__name__, exc)
        return row

    z_star = getattr(ctx, "z_star", None)
    k_implied = (int(round(n_j - float(z_star)))
                 if z_star is not None and float(z_star) >= 0 else None)
    row.update(conditioning_wall_sec=round(cond_wall, 2),
               conditioning_solves=cond_trace["n_solves"],
               conditioning_solver_sec=cond_trace["solver_seconds"],
               z_star=z_star, k_star_implied=k_implied,
               p_floor=getattr(ctx, "p_floor", None))
    log.info("    conditioned in %.1f s, %s solves | z* = %s, implied k* = %s",
             cond_wall, cond_trace["n_solves"], z_star, k_implied)

    if cond_wall > PER_CELL_WALL_SEC:
        row["state"] = "cap_exceeded_conditioning"
        return row

    cfg = make_solver_config(PER_SOLVE_SEC, seed=0, presolve=presolve)
    blk = led.reserve_block(MARGINAL_ATTEMPTS + 2,
                            stage=f"t11_marginal:{organism}:{arm}:{pool}:p{presolve}",
                            kind="milp", detail={"attempts": MARGINAL_ATTEMPTS})
    with SolveTrace(root, "marginal"):
        fam = enumerate_family(
            tm, counted, case_id=f"{organism}:{arm}:{pool}:p{presolve}",
            solver_config=cfg, max_attempts=MARGINAL_ATTEMPTS,
            proof_resolve=False)
    mtr = read_trace(root / "marginal")
    led.settle_block(blk, event_ids=mtr["event_ids"])
    n_solves = mtr["n_solves"] or 0
    row.update(
        marginal_state=fam.state,
        marginal_wall_sec=round(fam.wall_sec, 2),
        marginal_solves=n_solves,
        marginal_solver_sec=mtr["solver_seconds"],
        per_solve_sec=(round(mtr["solver_seconds"] / n_solves, 3)
                       if n_solves else None),
        n_supports_found=len(fam.supports),
        support_sizes=sorted({s.size for s in fam.supports}),
        completeness_state=fam.completeness_state,
        terminal_state=fam.terminal_state,
        engine_last_status=fam.engine_last_status,
        defects=fam.defects,
        cell_wall_sec=round(time.time() - t_cell, 2),
        state="ran",
    )
    if row["per_solve_sec"]:
        row["projected_seeder_wall_sec"] = round(
            row["per_solve_sec"] * (2 * n_j + 8), 1)
    log.info("    marginal: %d solves in %.1f s (%s s/solve) | %d supports of "
             "size %s | %s", n_solves, fam.wall_sec, row["per_solve_sec"],
             len(fam.supports), row["support_sizes"], fam.completeness_state)
    return row


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--plan", action="store_true")
    g.add_argument("--run", action="store_true")
    ap.add_argument("--organisms", nargs="*", default=ORGANISM_ORDER)
    ap.add_argument("--arms", nargs="*", default=ARMS)
    ap.add_argument("--pools", nargs="*", default=POOL_ORDER)
    ap.add_argument("--no-parity", action="store_true",
                    help="skip the Presolve = 0 route; the stage then answers "
                         "the organism question only")
    ap.add_argument("--growth-fraction", type=float, default=GROWTH_FRACTION)
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)-7s %(message)s")
    parity = not a.no_parity

    p = plan(set(a.organisms), set(a.arms), set(a.pools), parity)
    DOC.mkdir(parents=True, exist_ok=True)
    (DOC / "t11_plan.json").write_text(json.dumps(p, indent=2) + "\n")
    print(f"phase {PHASE_ID} | stage C2 | {p['n_cells']} cells | "
          f"<= {p['max_calls']} native calls (cap {CALL_CAP}) | per-solve "
          f"{PER_SOLVE_SEC:.0f} s, per-cell wall {PER_CELL_WALL_SEC:.0f} s")
    for c in p["cells"]:
        print(f"   {c['organism']:9s} {c['arm']:5s} pool {c['pool']} "
              f"Presolve={c['presolve']}  {c['counted']}")
    print("\nwrote", (DOC / "t11_plan.json").relative_to(REPO))
    if a.plan:
        print("\nPLAN ONLY. No solver was started.")
        return 0

    # ----------------------------------------------------------- execution
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[var] = "1"

    RES.mkdir(parents=True, exist_ok=True)
    led = CensusLedger.open(LEDGER, phase_id=PHASE_ID, call_cap=CALL_CAP,
                            wall_cap_sec=WALL_CAP)
    rows: list[dict] = []
    parities: list[dict] = []
    stopped: dict[str, str] = {}
    t_phase = time.time()
    try:
        for organism in [o for o in ORGANISM_ORDER if o in set(a.organisms)]:
            for arm in [x for x in ARMS if x in set(a.arms)]:
                key = f"{organism}:{arm}"
                for pool in [q for q in POOL_ORDER if q in set(a.pools)]:
                    if key in stopped:
                        log.warning("%s stopped at %s; skipping pool %s",
                                    key, stopped[key], pool)
                        break
                    by_route: dict[int, dict] = {}
                    for presolve in (PRESOLVE_ROUTES if parity
                                     else PRESOLVE_ROUTES[:1]):
                        # the Presolve = 0 route runs only where 2 completed
                        if presolve != PRESOLVE_ROUTES[0]:
                            first = by_route.get(PRESOLVE_ROUTES[0], {})
                            if first.get("state") != "ran":
                                log.warning("  %s pool %s: Presolve=%d route "
                                            "skipped (%s at Presolve=%d)",
                                            key, pool, presolve,
                                            first.get("state"),
                                            PRESOLVE_ROUTES[0])
                                break
                        block = (BUILD_BLOCK + CONDITIONING_BLOCK
                                 + MARGINAL_ATTEMPTS + 2)
                        if not led.block_headroom(block):
                            log.error("budget headroom exhausted before "
                                      "%s pool %s p%d", key, pool, presolve)
                            stopped[key] = f"pool {pool} (budget)"
                            break

                        log.info("[%s pool %s Presolve=%d] building",
                                 key, pool, presolve)
                        bblk = led.reserve_block(
                            BUILD_BLOCK,
                            stage=f"t11_build:{organism}:{arm}:{pool}:p{presolve}",
                            kind="lp", detail={})
                        try:
                            tm, info = build_instance(
                                organism, arm,
                                growth_fraction=a.growth_fraction)
                        except InstanceRefused as exc:
                            led.settle_block(bblk, event_ids=[])
                            log.error("  REFUSED: %s", exc)
                            rows.append({"organism": organism, "arm": arm,
                                         "pool": pool, "presolve": presolve,
                                         "state": "refused", "why": str(exc)})
                            stopped[key] = f"pool {pool} (instance refused)"
                            break
                        except Exception as exc:  # noqa: BLE001
                            led.settle_block(bblk, event_ids=[])
                            log.exception("  BUILD RAISED")
                            rows.append({"organism": organism, "arm": arm,
                                         "pool": pool, "presolve": presolve,
                                         "state": "error_build",
                                         "why": f"{type(exc).__name__}: {exc}"})
                            stopped[key] = f"pool {pool} (build raised)"
                            break
                        # the mu_max FVA is one native call; book it flatly
                        led.settle_block(bblk, event_ids=[
                            f"t11-build-{organism}-{arm}-{pool}-p{presolve}"])
                        log.info("  %s: %d reactions, %.1f s | medium %d/%d | "
                                 "instance %s (%s/%s dG) | mu_max %.4f",
                                 arm, info["n_reactions"],
                                 info["build_wall_sec"], info["medium_applied"],
                                 info["medium_entries"], info["instance_class"],
                                 info["n_reactions_with_dg"],
                                 info["n_reactions_non_exchange"],
                                 info["mu_max"])

                        counted = counted_for(tm, organism, pool)
                        if not counted:
                            rows.append({**info, "pool": pool,
                                         "presolve": presolve,
                                         "state": "refused",
                                         "why": "the pool is empty"})
                            stopped[key] = f"pool {pool} (empty)"
                            break
                        log.info("  pool %s: |J| = %d (%s)", pool, len(counted),
                                 POOL_DOC[pool])
                        root = (RES / "_solve_traces"
                                / f"t11_{organism}_{arm}_{pool}_p{presolve}")
                        row = run_cell(tm, counted, organism=organism, arm=arm,
                                       pool=pool, presolve=presolve, led=led,
                                       root=root)
                        row = {**info, **row}
                        rows.append(row)
                        by_route[presolve] = row
                        del tm

                    if len(by_route) == 2:
                        pr = compare_parity(by_route[PRESOLVE_ROUTES[0]],
                                            by_route[PRESOLVE_ROUTES[1]])
                        pr.update(organism=organism, arm=arm, pool=pool)
                        parities.append(pr)
                        if not pr["comparable"]:
                            log.warning("  PARITY NOT COMPARABLE: %s -- %s",
                                        pr["route_states"], pr["why"])
                        elif pr["agree"]:
                            log.info("  PARITY OK: the two presolve routes "
                                     "report identical integers")
                        else:
                            log.error("  PARITY FAILED on %s -- this is a "
                                      "soundness finding, not a timing one",
                                      list(pr["differs_on"]))

                    last = by_route.get(PRESOLVE_ROUTES[0], {})
                    if last.get("state") != "ran" and key not in stopped:
                        stopped[key] = f"pool {pool} ({last.get('state')})"
    finally:
        summary = led.summary()
        led.close(note="t11_organism_calibration")

    comparable = [x for x in parities if x.get("comparable")]
    n_fail = sum(1 for x in comparable if not x["agree"])
    n_uncomparable = len(parities) - len(comparable)
    payload = {
        "phase_id": PHASE_ID, "stage": "C2", "plan": p, "rows": rows,
        "parity": parities,
        "parity_verdict": (
            "no pair completed" if not parities
            else "FAILED" if n_fail
            else f"identical on {len(comparable)} comparable pair(s)"
            + (f"; {n_uncomparable} pair(s) not comparable because the "
               f"Presolve = 0 route did not produce the integers"
               if n_uncomparable else "")),
        "n_parity_comparable": len(comparable),
        "n_parity_not_comparable": n_uncomparable,
        "stopped_at": stopped,
        "wall_sec": round(time.time() - t_phase, 2),
        "ledger_summary": summary,
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    # POOL-SCOPED, DELIBERATELY.  The stage is self-terminating and is meant
    # to be run in passes -- pool A first, pool B when its budget is known --
    # and an unscoped filename means the second pass DESTROYS the first.  It
    # did, on 2026-09-27: the pool-B invocation overwrote pool A's evidence,
    # which survived only because it had been committed.  Merge with
    # an unpublished measurement script rather than by overwriting.
    tag = "".join(sorted(set(a.pools) & set(POOL_ORDER))) or "none"
    out = DOC / f"t11_organism_calibration_pool{tag}.json"
    out.write_text(json.dumps(payload, indent=2, default=str) + "\n")
    log.info("wrote %s", out.relative_to(REPO))
    log.info("parity: %s", payload["parity_verdict"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
