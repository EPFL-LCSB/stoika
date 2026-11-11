#!/usr/bin/env python
"""The matched-family comparison: does cost follow the union or the family?

Three widths of a MATCHED PAIR (``matched_family_pair``).  Each pair holds the
counted universe, ``k*`` and the participation union identical -- by name, not
merely by size -- and varies only ``|F_min|``, which is 2 in the coupled half
and ``2**q`` in the independent half.  A method whose cost moves between the
halves is paying for the family; one whose cost does not is paying for the
union.

This replaces the 2026-09-22 ladder, which did not isolate that.  Two
complementary supports already covered its whole union, so union discovery
there was degenerate and a cap on the enumeration said nothing about coverage.

Each fixture also carries two DIFFERENT kinds of non-member, which the ladder
ran together: ``d*`` decoys that are structurally blocked, and a ``c`` route
that is feasible but ABOVE MINIMUM -- it carries the task in ``k*+1``
components and appears in no support of size ``k*``.  Listing a decoy is a
soundness failure; listing the c route is confusing "feasible" with "in
F_min".

Five roles, one representative each, per the 2026-09-22 review.  These are
roles to QUALIFY, not production winners.  The fifth -- genuine no-good-cut
family enumeration -- had NO IMPLEMENTATION when this plan was first written:
every registry strategy stops on a union criterion.  It has one as of
2026-09-25 (``census_family_enumerator.enumerate_family``), and the grid now
includes it.

Each SEEDER role runs with the residual certification pass OFF and ON.  Off is
what CENSUS has always run; on is what the model-reduction workflow ships and CENSUS has never run.
The family enumerator runs once per cell: ``certified`` is a parameter of the
superset pipeline's residual pass and has no meaning for a no-good-cut loop,
so recording it as False there would be a fabricated control.

TWO BUDGETS, BECAUSE TWO KINDS OF ARM.  A seeder's real bound is
``K_EFFECTIVE = min(K, 2*|J|, k_hard_cap)``, so a fixed block below ``2*|J|``
would truncate the algorithm and confound the measurement with the budget: a
seeder cell reserves ``2*|J| + 8``.  A family enumerator's bound is the ANSWER,
not the universe -- proving exhaustion costs one solve per member plus the one
that comes back infeasible -- so its cell reserves ``|F_min| + 1 + 8``.  The
two diverge by an order of magnitude on the independent half and not at all on
the coupled one, and that divergence IS the result, so the design must not
flatten it by giving both arms the same block.

The planner REFUSES a design that does not fit the ledger cap rather than
planning one that cannot run.  With the family enumerator included, the
recommended design needs more than the 1 200 calls the probe-transport phase
reserved, which is why ``--phase``/``--cap`` exist: a new phase carries its own
ledger and its own budget instead of borrowing a closed one.

    python3 scripts/census/t3_calibration.py --plan --widths 4 8
    python scripts/census/t3_calibration.py --run --widths 4 8 \\
        --phase census_pilot_20260925 --cap 3000

Nothing is launched without ``--run``; ``--plan`` prints the arithmetic and the
analytic truth of each fixture and starts no solver.
"""
from __future__ import annotations

import argparse
import json
import logging
import os
import sys
import time
from pathlib import Path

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

from census_fixtures import MATCHED_PAIRS  # noqa: E402
from census_ledger import CensusLedger  # noqa: E402

NEW = REPO / "results" / "census" / "probe_transport"
DOC = REPO / "results" / "census" / "probe_transport"
PHASE_ID = "census_probe_transport_20260914"
LEDGER = NEW / "phase_ledger.jsonl"
CALL_CAP, WALL_CAP = 1_200, 4 * 3600

#: ``census.family_enumeration`` is neither a family-A superset strategy nor a
#: family-B backbone runner: it is the audited wrapper on
#: ``find_alternative_activity_states`` built on 2026-09-25.  Dispatched on this
#: id rather than on membership of ``FAMILY_A``.
FAMILY_ENUMERATOR = "census.family_enumeration"

#: The five roles the 2026-09-22 review settled on, one representative each.
#: These are roles to QUALIFY, not production winners.
ROLES = {
    "direct_probing": "backbone.probing.two_pass",
    "maxflip": "backbone.maxflip",
    "expansion": "superset.expansion",
    "max_coverage": "superset.max_coverage",
    # Built 2026-09-25.  Until then this entry was None and the plan printed
    # the gap rather than silently substituting a union discoverer for it: every
    # registry strategy stops on a UNION criterion (strategy_runners.py:3155).
    "family_enumeration": FAMILY_ENUMERATOR,
}

#: Roles for which ``certified`` is a real control.
#:
#: It parameterises the SUPERSET pipeline's residual certification pass, so it
#: reaches ``superset.*`` and nothing else.  ``backbone.*`` runners derive
#: ``negative_backbone`` from their own probing and take no such flag; a
#: no-good-cut enumeration has no residual pass either.  The original 24-cell
#: plan ran ``direct_probing`` at both settings, which was eight duplicate
#: cells recorded as a control -- an on/off pair that was off both times.
CERTIFIABLE_ROLES = frozenset({"expansion", "max_coverage"})

#: Run each role twice, with the residual certification pass off and on.  The
#: off arm is what CENSUS has always run; the on arm is what the model-reduction workflow ships and
#: what CENSUS has never run.  Certification is budgeted computation -- it may
#: discover participants, prove exclusions, or leave components unresolved --
#: so both bounds AND both costs are recorded.
CERTIFIED = (False, True)

#: One seed by default.  Two seeds are a smoke check, not an estimate of
#: order-sensitive performance, and the review's advice was to add seeds only
#: where a conclusion depends on ordering -- so extra seeds are opt-in.
SEEDS = (0,)
CELL_SEC = 60.0
PER_SOLVE_SEC = 30.0
#: conditioning solves per (fixture, seed), on top of each cell's own block
CONDITIONING = 8


def cell_block(n_counted: int, *, role: str = "", family_size: int = 0) -> int:
    """Native calls to reserve for one cell, from the arm's OWN bound.

    A seeder's bound is ``K_EFFECTIVE = min(K, 2*|J|, k_hard_cap)``, so a block
    below ``2*|J|`` would stop the arm before its algorithm does and the
    measurement would be of the budget rather than of the method.

    A family enumerator's bound is the answer: one solve per member of
    ``F_min`` plus the one that must come back infeasible after the last
    no-good cut.  Giving it ``2*|J|`` instead would cap it at 30 on a fixture
    whose family has 256 members -- which is exactly the confusion between the
    union's size and the family's that this comparison exists to separate.
    """
    if role == "family_enumeration":
        return int(family_size) + 1 + CONDITIONING
    return 2 * n_counted + CONDITIONING

log = logging.getLogger("census.t3")


def plan() -> dict:
    fixtures = [fx for pair in MATCHED_PAIRS for fx in pair]
    cells = [
        {"width": fx.k_star, "fixture": fx.name,
         "half": "coupled" if len(fx.family) == 2 else "independent",
         "role": role, "method_id": mid, "certified": cert, "seed": seed,
         "family_size": len(fx.family), "union_size": len(fx.union),
         "n_counted": len(fx.counted),
         "n_blocked_decoys": sum(1 for r in fx.never if r.startswith("d")),
         "n_above_minimum": sum(1 for r in fx.never if r.startswith("c")),
         "effective_cap_2J": 2 * len(fx.counted),
         "attempts_for_a_proof": len(fx.family) + 1,
         "budget_rule": ("|F_min| + 1 + 8" if role == "family_enumeration"
                         else "2*|J| + 8"),
         "call_block": cell_block(len(fx.counted), role=role,
                                  family_size=len(fx.family)),
         "cell_budget_sec": CELL_SEC}
        for fx in fixtures
        for role, mid in ROLES.items() if mid is not None
        # `certified` is a control only where a residual certification pass
        # exists; the family enumerator runs once, with certified=None.
        for cert in (CERTIFIED if role in CERTIFIABLE_ROLES else (None,))
        for seed in SEEDS
    ]
    max_calls = sum(c["call_block"] for c in cells)
    return {
        "phase_id": PHASE_ID,
        "n_cells": len(cells),
        "calls_per_cell": "2*|J| + 8, derived from the seeder's own cap",
        "max_calls": max_calls,
        "call_cap": CALL_CAP,
        "fits_the_cap": max_calls <= CALL_CAP,
        "cell_budget_sec": CELL_SEC,
        "per_solve_time_limit_sec": PER_SOLVE_SEC,
        "max_wall_sec_if_every_cell_saturates": len(cells) * CELL_SEC,
        "resources": "one productive worker, one native solver thread",
        "excluded_methods": {
            "superset.per_reaction_scan":
                "quarantined: falsely excludes EX_2dhglcn_e on the carbon "
                "control at 2 of 8 seeds; not part of the eligible subset",
        },
        "roles_without_an_implementation": {},
        "family_enumeration_note": (
            "No REGISTRY strategy enumerates F_min: all four k-best and "
            "coverage arms stop on a UNION criterion "
            "(strategy_runners.py:3155), and exhaustive_enumeration shares "
            "both that exit and the effective cap.  census.family_enumeration "
            "is the audited adapter around find_alternative_activity_states, "
            "built 2026-09-25; it reserves |F_min| + 1 + 8 rather than "
            "2*|J| + 8 because a proof costs one solve per member plus the one "
            "that comes back infeasible, and it runs once per cell because "
            "`certified` parameterises a residual pass it does not have."),
        "budget_rules": {
            "seeder": "2*|J| + 8 -- K_EFFECTIVE = min(K, 2*|J|, k_hard_cap)",
            "family_enumerator": "|F_min| + 1 + 8 -- one solve per member plus "
                                 "the proof of exhaustion",
        },
        "effective_cap_warning": (
            "K_EFFECTIVE = min(K, 2*|J|, k_hard_cap), so a requested K is not "
            "the cap that binds.  Record requested AND effective limits per "
            "cell; converged_by='cap' licenses a lower bound, never "
            "completeness."),
        "fixtures": [
            {"fixture": fx.name, "k_star": fx.k_star,
             "family_size": len(fx.family), "union_size": len(fx.union),
             "n_counted": len(fx.counted),
             "truth_argument": fx.truth_argument}
            for fx in fixtures
        ],
        "cells": cells,
        "what_it_can_show": (
            "cost against |F_min| with J, k* and A* HELD FIXED.  The two "
            "halves of each pair share a counted universe by name and differ "
            "only in how many ways q components can be chosen: 2 versus 2**q. "
            "A method whose cost moves between the halves is paying for the "
            "family; one whose cost does not is paying for the union.  A "
            "method that lists a blocked decoy has established a component the "
            "reference proves absent -- a soundness failure, not a cost "
            "result; one that lists the above-minimum c route has confused "
            "'feasible' with 'in F_min'."
        ),
        "what_it_cannot_show": (
            "anything about genome-scale difficulty: these are analytic "
            "fixtures with no thermodynamics, no mass-balance depth and an "
            "exactly known answer.  They calibrate the SHAPE of the cost, not "
            "its magnitude."
        ),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--plan", action="store_true",
                   help="print the plan and the budget; start no solver")
    g.add_argument("--run", action="store_true",
                   help="execute the ladder (needs a declared quiet window)")
    ap.add_argument("--widths", nargs="*", type=int, default=None)
    ap.add_argument("--roles", nargs="*", default=None)
    ap.add_argument("--seeds", nargs="*", type=int, default=None,
                    help="extra seeds; the default is one, because two are a "
                         "smoke check rather than an estimate")
    ap.add_argument("--phase", default=PHASE_ID,
                    help="phase id; a NEW id opens its own ledger under "
                         "results/census/<phase>/ instead of borrowing a "
                         "closed phase's budget")
    ap.add_argument("--cap", type=int, default=CALL_CAP,
                    help="native-call cap for this phase's ledger")
    a = ap.parse_args(argv)
    phase_id = a.phase
    call_cap = int(a.cap)
    res_dir = (NEW if phase_id == PHASE_ID
               else REPO / "results" / "census" / census_folder(phase_id))
    ledger_path = res_dir / "phase_ledger.jsonl"
    # A new phase gets its own TRACKED evidence directory; results/ is
    # gitignored, so anything that must survive the worktree goes here.
    doc_dir = (DOC if phase_id == PHASE_ID
               else REPO / "results" / "census" / census_folder(phase_id))
    doc_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)-7s %(message)s")

    p = plan()
    p["phase_id"] = phase_id
    p["call_cap"] = call_cap
    p["ledger"] = str(ledger_path.relative_to(REPO))
    if a.widths:
        p["cells"] = [c for c in p["cells"] if c["width"] in a.widths]
    if a.roles:
        p["cells"] = [c for c in p["cells"] if c["role"] in a.roles]
    if a.seeds:
        p["cells"] = [c for c in p["cells"] if c["seed"] in a.seeds]
    p["n_cells"] = len(p["cells"])
    p["max_calls"] = sum(c["call_block"] for c in p["cells"])
    p["fits_the_cap"] = p["max_calls"] <= call_cap
    p["max_wall_sec_if_every_cell_saturates"] = p["n_cells"] * CELL_SEC

    plan_name = "t3_calibration_plan.json"
    (doc_dir / plan_name).write_text(
        json.dumps(p, indent=2, default=str) + "\n")

    print(f"phase {phase_id} | ledger {p['ledger']}")
    print(f"cells {p['n_cells']} | seeder blocks 2*|J|+{CONDITIONING}, "
          f"family-enumerator blocks |F_min|+1+{CONDITIONING} -> "
          f"{p['max_calls']} native calls maximum (phase cap {call_cap})")
    print(f"wall if every cell saturates: "
          f"{p['max_wall_sec_if_every_cell_saturates']:.0f} s")
    print()
    hdr = (f"{'fixture':30s} {'q':>3s} {'|J|':>4s} {'|A*|':>5s} {'|F|':>6s} "
           f"{'role':16s} {'cert':>5s} {'seed':>4s} {'block':>6s}")
    print(hdr)
    print("-" * len(hdr))
    for c in p["cells"]:
        print(f"{c['fixture']:30s} {c['width']:>3d} {c['n_counted']:>4d} "
              f"{c['union_size']:>5d} {c['family_size']:>6d} {c['role']:16s} "
              f"{str(c['certified']):>5s} {c['seed']:>4d} {c['call_block']:>6d}")
    print()
    print("wrote", (doc_dir / plan_name).relative_to(REPO))

    missing = [r for r, mid in ROLES.items() if mid is None]
    if missing:
        print()
        print(f"NOT PLANNED — no implementation: {', '.join(missing)}")

    if not p["fits_the_cap"]:
        print()
        print(f"REFUSED: this design needs {p['max_calls']} native calls "
              f"against a ledger cap of {call_cap}.")
        print("  Narrow it with --widths / --roles / --seeds, or open a phase "
              "with its own budget.  A block smaller than 2*|J| is not an "
              "option: it would stop the arm before its own cap does and the "
              "measurement would be of the budget, not the method.")
        return 2

    if a.plan:
        print()
        print("PLAN ONLY. No solver was started. --run needs a declared quiet "
              "window: another project measures on this workstation and the "
              "coordination note of 2026-09-14 14:37 forbids overlapping "
              "timed work.")
        return 0

    # ---------------- execution ----------------------------------------
    from census_engine_adapter import (
        FAMILY_A, SolveTrace, build_shared_context, fixture_to_thermo_model,
        make_solver_config, run_family_a, run_family_b,
    )
    from census_family_enumerator import attempts_needed_for_proof, enumerate_family
    from census_reference import check_bounds
    from census_resources import classify, parse_arm_log, read_trace

    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[var] = "1"

    by_name = {fx.name: fx for pair in MATCHED_PAIRS for fx in pair}
    res_dir.mkdir(parents=True, exist_ok=True)
    led = CensusLedger.open(ledger_path, phase_id=phase_id, call_cap=call_cap,
                            wall_cap_sec=WALL_CAP)
    rows: list[dict] = []
    t0 = time.time()
    try:
        for c in p["cells"]:
            fx = by_name[c["fixture"]]
            mid, seed = c["method_id"], c["seed"]
            block = cell_block(len(fx.counted), role=c["role"],
                               family_size=len(fx.family))
            if not led.block_headroom(block + CONDITIONING):
                log.error("budget headroom exhausted before %s/%s seed %d",
                          fx.name, mid, seed)
                break
            cert_tag = "certNA" if c["certified"] is None else (
                "certON" if c["certified"] else "certOFF")
            root = (res_dir / "_solve_traces"
                    / f"t3_{fx.name}__{mid}__{cert_tag}__seed{seed}")
            tm = fixture_to_thermo_model(fx)
            counted = list(fx.counted)

            # ---- the family enumerator: its own dispatch and its own budget
            if mid == FAMILY_ENUMERATOR:
                need = attempts_needed_for_proof(len(fx.family))
                blk = led.reserve_block(block, stage=f"t3_cell:{fx.name}",
                                        kind="milp",
                                        detail={"seed": seed, "method": mid,
                                                "role": c["role"],
                                                "width": c["width"],
                                                "attempts_requested": need})
                cfg = make_solver_config(PER_SOLVE_SEC, seed=seed)
                with SolveTrace(root, mid) as tr_ctx:
                    fam = enumerate_family(
                        tm, counted, case_id=fx.name, solver_config=cfg,
                        max_attempts=need, expected_family_size=len(fx.family))
                tr = read_trace(root / mid)
                fam.native_solves = tr["n_solves"]
                led.settle_block(blk, event_ids=tr["event_ids"])
                v = check_bounds(fam.a_minus, fam.a_plus, fx.union).to_json()
                established_decoys = sorted(set(fam.a_minus) & set(fx.never))
                rows.append({
                    **c,
                    "state": fam.state,
                    "n_a_minus": len(fam.a_minus), "n_a_plus": len(fam.a_plus),
                    "n_d_union": len(fam.unresolved),
                    "n_supports": len(fam.supports),
                    "family_closed": fam.family_complete,
                    "terminal_state": fam.terminal_state,
                    "completeness_state": fam.completeness_state,
                    "completeness_reason": fam.completeness_reason,
                    "attempts_requested": fam.attempts_requested,
                    "attempts_needed_for_proof": fam.attempts_needed_for_proof,
                    "budget_was_proof_eligible": fam.budget_was_proof_eligible,
                    "engine_last_status": fam.engine_last_status,
                    "engine_claimed_exhaustion": fam.engine_claimed_exhaustion,
                    "proof_resolve": fam.proof_resolve,
                    "defects": fam.defects,
                    "k_star": fam.k_star, "k_star_reference": fx.k_star,
                    "established_decoys": established_decoys,
                    "sound_inner_bound": not established_decoys,
                    "family_exact": (
                        {frozenset(sp.members) for sp in fam.supports}
                        == {frozenset(x) for x in fx.family}),
                    "verdict": v,
                    "n_solves": tr["n_solves"],
                    "solver_seconds": tr["solver_seconds"],
                    "wall_sec": round(fam.wall_sec, 3),
                    "resource_evidence": classify(
                        tr, parse_arm_log(root / f"{mid}.log"),
                        "serial_one_thread", requested_threads=1),
                    "publication_eligible": fam.state == "ran",
                })
                log.info("%-26s q=%-3d %-18s: %d solves, %.1fs, supports "
                         "%d/%d, engine said %s, verdict %s",
                         fx.name, c["width"], c["role"], tr["n_solves"],
                         fam.wall_sec, len(fam.supports), len(fx.family),
                         fam.engine_last_status, fam.completeness_state)
                continue

            ctx = None
            if mid in FAMILY_A:
                blk = led.reserve_block(8, stage=f"t3_conditioning:{fx.name}",
                                        kind="milp",
                                        detail={"seed": seed, "method": mid})
                ctx, _cond, _ = build_shared_context(
                    tm, counted, time_limit_sec=PER_SOLVE_SEC,
                    gap=float("inf"), trace_root=root, seed=seed)
                led.settle_block(
                    blk,
                    event_ids=read_trace(root / "shared_context")["event_ids"])

            blk = led.reserve_block(block, stage=f"t3_cell:{fx.name}",
                                    kind="milp",
                                    detail={"seed": seed, "method": mid,
                                            "role": c["role"],
                                            "width": c["width"]})
            if ctx is not None:
                res = run_family_a(mid, tm, ctx, counted, fx.name,
                                   budget_sec=PER_SOLVE_SEC, trace_root=root,
                                   seed=seed, certified=bool(c["certified"]))
            else:
                # run_family_b takes no `certified`: the backbone runners
                # derive negative_backbone from their own probing.  The cell's
                # certified is None for these roles, and CERTIFIABLE_ROLES
                # keeps them to one cell rather than two identical ones.
                res = run_family_b(mid, tm, counted, fx.name,
                                   budget_sec=PER_SOLVE_SEC, trace_root=root,
                                   seed=seed)
            tr = read_trace(root / mid)
            led.settle_block(blk, event_ids=tr["event_ids"])

            v = check_bounds(res.a_minus, res.a_plus, fx.union).to_json()
            established_decoys = sorted(set(res.a_minus) & set(fx.never))
            rows.append({
                **c,
                "state": res.state,
                "n_a_minus": len(res.a_minus), "n_a_plus": len(res.a_plus),
                "n_d_union": len(set(res.a_plus) - set(res.a_minus)),
                "n_supports": len(res.supports),
                "family_closed": res.family_closed,
                "terminal_state": res.terminal_state,
                "k_star": res.k_star, "k_star_reference": fx.k_star,
                "established_decoys": established_decoys,
                "sound_inner_bound": not established_decoys,
                "verdict": v,
                "n_solves": tr["n_solves"],
                "solver_seconds": tr["solver_seconds"],
                "wall_sec": round(res.wall_sec, 3),
                "resource_evidence": classify(
                    tr, parse_arm_log(root / f"{mid}.log"),
                    "serial_one_thread", requested_threads=1),
                "publication_eligible":
                    (res.native_stats or {}).get("publication_eligible"),
            })
            log.info("%-22s q=%-3d %-18s seed %d: %d solves, %.1fs, "
                     "supports %d, A-=%d A+=%d%s",
                     fx.name, c["width"], c["role"], seed, tr["n_solves"],
                     res.wall_sec, len(res.supports), len(res.a_minus),
                     len(res.a_plus),
                     "  DECOY ESTABLISHED" if established_decoys else "")
    finally:
        summary = led.summary()
        led.close(note="t3_calibration")

    payload = {"phase_id": phase_id, "plan": p, "rows": rows,
               "wall_sec": round(time.time() - t0, 2),
               "ledger_summary": summary,
               "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ",
                                              time.gmtime())}
    dst = doc_dir / "t3_calibration.json"
    dst.write_text(json.dumps(payload, indent=2, default=str) + "\n")
    log.info("wrote %s", dst.relative_to(REPO))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
