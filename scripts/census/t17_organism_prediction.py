#!/usr/bin/env python
"""Stage O — the pre-registered organism prediction, tested.

``experimental_plan.md`` E3, registered in August and unchanged since:

    iJN1462 is harder to enumerate than iML1515 at equal size.

**The counted universe is matched by IDENTITY, not merely by size.**  The
prediction says "at equal size", and equal size would have left open which
reactions were counted -- a confound, since two organisms' pools of the same
cardinality need not be comparable objects at all.  They do not have to be:
19 of ``pputida_minimal``'s 20 uptake exchanges are also in
``ecoli_m9_glucose``, **including the carbon source and the electron
acceptor**.  So the counted universe here is the same 19 reaction identities
in both organisms, on the same medium class, at the same growth fraction.
That is a strictly stronger test than the one registered, and it removes the
only free variable the registration left.

**Judged on the FBA arm**, as the plan requires, and for a reason that has
grown stronger since: the thermodynamic coverage differs (73.1 % vs 62.4 %) in
the direction the prediction predicts, so a TFBA comparison would flatter it;
and since 2026-09-27 we also know ``iJN1462``'s thermodynamic instance cannot
grow at all, so there is no TFBA arm to compare.

``Presolve = 0``, because every number here is reported.

**Two instruments, because the first one turned out to have no room in
it.**  On the uptake universe both organisms return a SINGLETON family, proved
complete in three solves -- so "harder to enumerate" had almost nothing to be
harder at, and a refutation there says as much about the instrument as about
the organisms.  ``--universe internal`` therefore offers the stronger matched
object: the **1 252 non-exchange reactions the two models share by BiGG id**.
Same matching principle, same arm, same medium class; a counted universe two
orders of magnitude larger, where an enumeration can actually differ.

**Failure is a result.**  The plan says so, and this script reports
stated-and-refuted as plainly as it reports stated-and-upheld -- and reports
which instrument the verdict came from, because that is part of the claim.

    python scripts/census/t17_organism_prediction.py --plan
    python scripts/census/t17_organism_prediction.py --run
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
from t15_scale_ladder import bracket_from_trace  # noqa: E402


def _bracket(records, n_counted: int) -> dict:
    """``bracket_from_trace`` with its ``state`` key renamed.

    Both this script's rows and the bracket carry a ``state``, and spreading
    the bracket into a row silently overwrote the row's own -- so every
    bracketed row read ``state="bracket"`` and the verdict, which looked for
    ``"bracket_only"``, reported "not determined" over two perfectly good
    measurements.  A dict merge is a silent overwrite by design; the keys have
    to be disjoint on purpose.
    """
    br = bracket_from_trace(records, n_counted)
    br["bracket_state"] = br.pop("state")
    return br
from t11_organism_calibration import ORGANISM, medium_entries  # noqa: E402

PHASE_ID = "census_organism_o_20260928"
RES = REPO / "results" / "census" / census_folder(PHASE_ID)
DOC = REPO / "results" / "census" / census_folder(PHASE_ID)
LEDGER = RES / "phase_ledger.jsonl"

PRESOLVE = 0
CALL_CAP = 400
WALL_CAP = 4 * 3600
PER_SOLVE_SEC = 300.0
MAX_ATTEMPTS = 30

#: The prediction's two organisms, in the order the prediction names them.
PAIR = ["iML1515", "iJN1462"]
ARM = "fba"

log = logging.getLogger("census.t17")


def shared_universe(organisms: list[str], kind: str = "uptake") -> list[str]:
    """The counted universe, intersected by reaction id across organisms.

    ``uptake``   the exchanges every organism's named medium leaves open.
                 Small, and on these two organisms it yields a singleton
                 family in both -- a matched object with no room in it.
    ``internal`` every non-exchange reaction the models share by BiGG id.
                 The object the prediction needs: large enough that an
                 enumeration can differ between organisms.

    Either way the match is by IDENTITY, so the counted object is the same in
    both models rather than merely the same size.
    """
    sets: list[set[str]] = []
    if kind == "uptake":
        for o in organisms:
            sets.append({e["reaction_id"] for e in medium_entries(o)
                         if e["lower_bound"] < 0 and e["upper_bound"] <= 0})
    elif kind == "internal":
        from stoika.io import load_model
        for o in organisms:
            m = load_model(str(REPO / ORGANISM[o]["path"]))
            sets.append({r.id for r in m.reactions
                         if not (getattr(r, "is_exchange", False)
                                 or r.id.startswith("EX_"))})
    else:
        raise ValueError(f"unknown universe {kind!r}")
    return sorted(set.intersection(*sets))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--plan", action="store_true")
    g.add_argument("--run", action="store_true")
    ap.add_argument("--organisms", nargs="*", default=PAIR)
    ap.add_argument("--universe", default="uptake",
                    choices=["uptake", "internal"],
                    help="uptake: the media's shared open uptake exchanges "
                         "(small; singleton families on this pair). "
                         "internal: the non-exchange reactions the models "
                         "share by BiGG id (the instrument with room in it).")
    ap.add_argument("--attempts", type=int, default=MAX_ATTEMPTS)
    ap.add_argument("--growth-fraction", type=float, default=0.1)
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)-7s %(message)s")

    universe = shared_universe(list(a.organisms), a.universe)
    p = {
        "phase_id": PHASE_ID, "stage": "O", "presolve": PRESOLVE,
        "arm": ARM, "organisms": list(a.organisms),
        "prediction": ("iJN1462 is harder to enumerate than iML1515 at equal "
                       "size (experimental_plan.md E3, registered August "
                       "2026)"),
        "universe_kind": a.universe,
        "counted_universe": (universe if a.universe == "uptake"
                             else f"{len(universe)} shared reaction ids"),
        "n_counted": len(universe),
        "matching": (
            "by reaction IDENTITY, not merely by size: the intersection of "
            "the two minimal media's uptake exchanges, which includes the "
            "carbon source and the electron acceptor"
            if a.universe == "uptake" else
            "by reaction IDENTITY: every non-exchange reaction the two "
            "models share by BiGG id"),
        "max_attempts_declared": a.attempts,
        "call_cap": CALL_CAP,
        "max_calls": len(a.organisms) * (a.attempts + 28),
        "judged_on": ("conditioning cost and per-solve enumeration cost; "
                      "the FBA arm only"),
    }
    DOC.mkdir(parents=True, exist_ok=True)
    (DOC / f"t17_plan_{a.universe}.json").write_text(
        json.dumps(p, indent=2) + "\n")
    print(f"phase {PHASE_ID} | Stage O at Presolve = {PRESOLVE} | arm {ARM} | "
          f"|J| = {len(universe)} shared {a.universe} reactions | "
          f"{' vs '.join(a.organisms)} | <= {p['max_calls']} calls "
          f"(cap {CALL_CAP})")
    if a.universe == "uptake":
        print(f"  counted: {', '.join(universe)}")
    print("\nwrote", (DOC / f"t17_plan_{a.universe}.json").relative_to(REPO))
    if a.plan:
        print("\nPLAN ONLY. No solver was started.")
        return 0

    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[var] = "1"
    from census_engine_adapter import SolveTrace, build_shared_context
    from census_family_enumerator import attempts_needed_for_proof
    from census_family_enumerator import enumerate_family
    from census_resources import read_trace
    from t11_organism_calibration import InstanceRefused, build_instance

    RES.mkdir(parents=True, exist_ok=True)
    led = CensusLedger.open(LEDGER, phase_id=PHASE_ID, call_cap=CALL_CAP,
                            wall_cap_sec=WALL_CAP)
    rows: list[dict] = []
    t_phase = time.time()
    try:
        for org in a.organisms:
            log.info("[%s] building the %s instance", org, ARM)
            try:
                tm, info = build_instance(org, ARM,
                                          growth_fraction=a.growth_fraction)
            except InstanceRefused as exc:
                log.error("  REFUSED: %s", exc)
                rows.append({"organism": org, "state": "refused",
                             "why": str(exc)})
                continue
            present = [r for r in universe
                       if r in {x.id for x in tm.reactions}]
            if len(present) != len(universe):
                missing = sorted(set(universe) - set(present))
                log.error("  %s lacks %d of the shared universe: %s",
                          org, len(missing), missing)
                rows.append({"organism": org, "state": "universe_mismatch",
                             "missing": missing})
                continue
            root = RES / "_solve_traces" / f"{org}_{ARM}_{a.universe}"
            cfg = make_solver_config(PER_SOLVE_SEC, seed=0, presolve=PRESOLVE)

            # -- conditioning ------------------------------------------
            # A REFUSAL IS A DATUM, NOT AN ERROR.  The engine will not build
            # on an uncertified z*, and at |J| = 1252 it does not certify one
            # inside 300 s -- measured 2026-09-28, where the first version of
            # this script simply crashed.  The incumbent and bound are still
            # a true statement about k*, and where each organism stops is
            # still a comparison, so both are recorded.
            blk = led.reserve_block(24, stage=f"t17_condition:{org}",
                                    kind="milp", detail={"n": len(present)})
            t0 = time.time()
            ctx, cond_why = None, None
            try:
                ctx, cond_wall, _t = build_shared_context(
                    tm, present, time_limit_sec=PER_SOLVE_SEC,
                    gap=float("inf"), trace_root=root, seed=0,
                    presolve=PRESOLVE)
            except Exception as exc:  # noqa: BLE001
                cond_wall = time.time() - t0
                cond_why = f"{type(exc).__name__}: {exc}"
                log.warning("  did not certify in %.1f s: %s",
                            cond_wall, cond_why)
            ctr = read_trace(root / "shared_context")
            led.settle_block(blk, event_ids=ctr["event_ids"])
            br = _bracket(ctr.get("records") or [], len(present))
            z_star = getattr(ctx, "z_star", None) if ctx is not None else None
            k_star = (int(round(len(present) - float(z_star)))
                      if z_star is not None else None)
            log.info("  conditioning %.2f s, %d solves | %s | z* in [%s, %s] "
                     "-> k* in [%s, %s]", cond_wall, ctr["n_solves"],
                     br["bracket_state"], br["z_star_lo"], br["z_star_hi"],
                     br["k_star_lo"], br["k_star_hi"])
            if ctx is None:
                rows.append({
                    "organism": org, "species": info["species"], "arm": ARM,
                    "universe_kind": a.universe, "medium": info["medium"],
                    "n_counted": len(present), "state": "bracket_only",
                    "why": cond_why,
                    "conditioning_wall_sec": round(cond_wall, 3),
                    "conditioning_solves": ctr["n_solves"],
                    "conditioning_solver_sec": ctr["solver_seconds"],
                    **br,
                })
                del tm
                continue

            # -- enumeration -------------------------------------------
            blk = led.reserve_block(a.attempts + 4,
                                    stage=f"t17_family:{org}", kind="milp",
                                    detail={"attempts": a.attempts})
            with SolveTrace(root, "family"):
                fam = enumerate_family(
                    tm, present, case_id=f"{org}:{ARM}:{a.universe}",
                    solver_config=cfg, max_attempts=a.attempts,
                    proof_resolve=True)
            ftr = read_trace(root / "family")
            led.settle_block(blk, event_ids=ftr["event_ids"])
            n_solves = ftr["n_solves"] or 0
            row = {
                "organism": org, "species": info["species"], "arm": ARM,
                "universe_kind": a.universe,
                "medium": info["medium"], "mu_max": info["mu_max"],
                "n_counted": len(present), "state": "ran",
                "conditioning_wall_sec": round(cond_wall, 3),
                "conditioning_solves": ctr["n_solves"],
                "conditioning_solver_sec": ctr["solver_seconds"],
                "z_star": z_star, "k_star": k_star, **br,
                "family_n_supports": len(fam.supports),
                "family_sizes": sorted({s.size for s in fam.supports}),
                "family_state": fam.state,
                "completeness_state": fam.completeness_state,
                "terminal_state": fam.terminal_state,
                "family_solves": n_solves,
                "family_wall_sec": round(fam.wall_sec, 2),
                "family_per_solve_sec": (
                    round(ftr["solver_seconds"] / n_solves, 4)
                    if n_solves else None),
                "attempts_declared": a.attempts,
                "attempts_needed_for_proof": attempts_needed_for_proof(
                    len(fam.supports)),
                "defects": fam.defects,
            }
            rows.append(row)
            log.info("  family: %d supports of sizes %s | %s | %d solves, "
                     "%.2f s (%s s/solve)", len(fam.supports),
                     row["family_sizes"], fam.completeness_state, n_solves,
                     fam.wall_sec, row["family_per_solve_sec"])
            del tm
    finally:
        summary = led.summary()
        led.close(note="t17_organism_prediction")

    # ------------------------------------------------------------ verdict
    ran = {r["organism"]: r for r in rows if r.get("state") == "ran"}
    brk = {r["organism"]: r for r in rows
           if r.get("state") == "bracket_only"}
    verdict = "not determined: both organisms did not run"
    if len(brk) == 2:
        e, p_ = brk["iML1515"], brk["iJN1462"]
        head = (
            f"NOT TESTABLE AS REGISTERED on this instrument: neither organism "
            f"certifies z* on the {e['n_counted']}-reaction {a.universe} "
            f"universe inside {PER_SOLVE_SEC:.0f} s, so there is no "
            f"enumeration whose difficulty could be compared. ")
        # Disjoint brackets are a RESULT, not a failure to measure.
        disjoint = (e["k_star_hi"] is not None and p_["k_star_lo"] is not None
                    and p_["k_star_lo"] > e["k_star_hi"])
        body = (f"iML1515 k* in [{e['k_star_lo']}, {e['k_star_hi']}], "
                f"iJN1462 k* in [{p_['k_star_lo']}, {p_['k_star_hi']}], both "
                f"after {e['conditioning_wall_sec']:.0f} s. ")
        tail = (
            f"BUT THE BRACKETS ARE DISJOINT: iJN1462's minimum network on the "
            f"shared metabolism is strictly larger than iML1515's, by at "
            f"least {p_['k_star_lo'] - e['k_star_hi']} reactions. That is a "
            f"biological result the instrument CAN deliver -- a bracket "
            f"comparison needs no certified optimum -- and it is the sense in "
            f"which iJN1462 is the heavier organism, though not the sense the "
            f"prediction registered."
            if disjoint else
            "The brackets overlap, so they do not order the two organisms.")
        verdict = head + body + tail
    if len(ran) == 2 and all(o in ran for o in PAIR):
        e, p_ = ran["iML1515"], ran["iJN1462"]
        harder = []
        easier = []
        for label, key in (("conditioning wall", "conditioning_wall_sec"),
                           ("per-solve enumeration",
                            "family_per_solve_sec"),
                           ("enumeration wall", "family_wall_sec")):
            ev, pv = e.get(key), p_.get(key)
            if ev is None or pv is None or ev == 0:
                continue
            (harder if pv > ev else easier).append(
                f"{label} {pv}/{ev} = {pv / ev:.2f}x")
        upheld = len(harder) > len(easier)
        verdict = (
            ("UPHELD" if upheld else "REFUTED")
            + f": on the identical {e['n_counted']}-reaction "
            f"{a.universe} universe, iJN1462 is "
            + ("harder" if upheld else "NOT harder")
            + " than iML1515. "
            + (f"iJN1462 slower on: {'; '.join(harder)}. " if harder else "")
            + (f"iJN1462 faster on: {'; '.join(easier)}. " if easier else "")
            + f"k* = {e['k_star']} (iML1515) vs {p_['k_star']} (iJN1462).")

    payload = {"phase_id": PHASE_ID, "stage": "O", "presolve": PRESOLVE,
               "plan": p, "rows": rows, "verdict": verdict,
               "wall_sec": round(time.time() - t_phase, 2),
               "ledger_summary": summary,
               "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ",
                                              time.gmtime())}
    payload["universe_kind"] = a.universe
    out = DOC / f"t17_organism_prediction_{a.universe}.json"
    out.write_text(json.dumps(payload, indent=2, default=str) + "\n")
    log.info("wrote %s", out.relative_to(REPO))
    log.info("VERDICT: %s", verdict)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
