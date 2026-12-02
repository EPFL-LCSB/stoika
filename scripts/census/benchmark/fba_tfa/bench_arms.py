"""Arms A-E of the controlled FBA/TFA benchmark (PI spec sections 4, 7, 8).

All state of a run is an append-only event file (``events.jsonl``, fsynced line by
line). The runner and, if the runner was killed, the driver build the run summary
from that file with the same function, :func:`summarize`.

A  FBA support enumeration with exact-pattern no-good cuts, then the exhaustion query.
B  standalone: its own FBA enumeration (the code of A, inside B's own deadline), then
   the existential TFA question for each FBA support with every counted indicator
   fixed (1 inside, 0 outside) and everything else free; then qualification.
C  direct TFA support enumeration, as A on the TFA family.
D  CENSUS direct reaction-union expansion under TFA (the archived
   ``census_expansion_bool_uncapped`` loop of run_soundness_followup, with
   no query cap), then the residual participation query.
E  as D on the FBA family (additional control).
"""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
import os
from pathlib import Path
import time

import bench_common as bc
from bench_engine import MIN_QUERY_SEC, Z3Session, link_proof_tools, qualify, run_worker, _self_cpu
from bench_family import Family, build_spec, _active_term
from bench_validate import validate_point
from census_rational_smt_reduced import fold

ARMS = ("A", "B", "C", "D", "E")
ARM_FAMILY = {"A": "fba", "B": "fba+tfa", "C": "tfa", "D": "tfa", "E": "fba"}
ARM_METHOD = {"A": "support_enumeration", "B": "fba_enumeration_then_tfa_filter", "C": "support_enumeration",
              "D": "census_union_expansion", "E": "census_union_expansion"}


END_MARGIN_SEC = 3.0  # the runner stops starting work this long before the group deadline, to write its summary


class RunContext:
    def __init__(self, folder, *, arm, ceiling, seed, budget_s, start_epoch=None):
        self.folder = Path(folder).resolve()
        link_proof_tools(self.folder)
        self.arm, self.ceiling, self.seed, self.budget_s = arm, int(ceiling), int(seed), float(budget_s)
        self.t0 = time.monotonic()
        lag = 0.0 if start_epoch is None else max(0.0, time.time() - float(start_epoch))
        self.deadline = self.t0 + self.budget_s - lag - END_MARGIN_SEC
        self.start_lag_sec = lag
        self.events = self.folder / "events.jsonl"
        self.ledger = bc.CallLedger(self.folder / "calls.jsonl")
        self.cost = defaultdict(float)
        self.counts = defaultdict(int)

    def remaining(self) -> float:
        return self.deadline - time.monotonic()

    def elapsed(self) -> float:
        return time.monotonic() - self.t0

    def event(self, kind: str, **fields) -> None:
        bc.append_jsonl(self.events, {"event": kind, "t": round(self.elapsed(), 6), "utc": bc.utc(), **fields})

    def charge(self, component: str, wall: float, cpu: float | None = None) -> None:
        self.cost[component + "_wall_sec"] += wall
        if cpu is not None:
            self.cost[component + "_cpu_sec"] += cpu

    def charge_qualification(self, q: dict) -> None:
        c = q.get("cost", {})
        self.charge("qualification_solving", c.get("qualification_z3_wall_sec", 0.0), c.get("qualification_z3_cpu_sec", 0.0))
        self.charge("proof_production_export", c.get("proof_production_wall_sec", 0.0), c.get("proof_production_cpu_sec", 0.0))
        self.charge("independent_checking", c.get("checking_wall_sec") or 0.0, c.get("checking_cpu_sec", 0.0))
        self.counts["qualification_queries"] += 1
        self.counts["solver_processes"] += c.get("solver_processes", 0)
        self.counts["checker_processes"] += c.get("checker_processes", 0)
        self.counts["proof_bytes_total"] += c.get("proof_bytes", 0)
        if q.get("positive") is not None:
            self.charge("witness_validation", q["positive"]["wall_sec"])

    def save_witness(self, members, point, *, role) -> None:
        bc.append_jsonl(self.folder / "witnesses.jsonl",
                        {"support_id": bc.support_id(members), "members": sorted(members), "role": role, "point": point})


def _validator(ctx, family, *, pattern=None, unseen=None, blocked=None, nesting=None):
    def run(point):
        return validate_point(family, point, ceiling=ctx.ceiling, pattern=pattern, unseen=unseen,
                              blocked=blocked, nesting_family=nesting)
    return run


def _session(ctx, family, *, stage):
    t0, c0 = time.perf_counter(), _self_cpu()
    spec = build_spec(family, ctx.ceiling)
    session = Z3Session(spec, seed=ctx.seed)
    wall = time.perf_counter() - t0
    ctx.charge("construction", wall, _self_cpu() - c0)
    ctx.event("compiled", stage=stage, family=family.label, base_query_sha256=spec["sha256"],
              compile_sec=wall, z3_version=session.version, assertions=len(spec["assertions"]))
    return session


def _spec(ctx, family, **kw):
    """build_spec charged as construction. Every query spec outside ``_session`` (exhaustion,
    residual, B's fixed patterns) goes through here, so no spec build is left uncharged.
    Returns (spec, wall seconds); events carry the seconds as ``spec_build_sec``."""
    t0, c0 = time.perf_counter(), _self_cpu()
    spec = build_spec(family, ctx.ceiling, **kw)
    wall = time.perf_counter() - t0
    ctx.charge("construction", wall, _self_cpu() - c0)
    ctx.counts["spec_builds"] += 1
    return spec, wall


def enumerate_supports(ctx: RunContext, family: Family, *, stage: str, nesting=None) -> dict:
    """All distinct counted supports with |S| <= C, blocked by exact-pattern cuts (arms A, C, B-stage 1)."""
    session = _session(ctx, family, stage=stage)
    found: list[frozenset] = []
    points: dict = {}
    seen: set[frozenset] = set()
    status = None
    while True:
        rem = ctx.remaining()
        if rem < MIN_QUERY_SEC:
            status = "deadline"
            break
        r = session.check(timeout_sec=rem)
        ctx.counts["discovery_queries"] += 1
        ctx.charge("discovery_solving", r.get("wall_sec", r["native_sec"]), r["cpu_sec"])
        ctx.event("discovery_query", stage=stage, n=ctx.counts["discovery_queries"], status=r["status"],
                  native_sec=r["native_sec"], reason_unknown=r["reason_unknown"])
        if r["status"] == "sat":
            report = _validator(ctx, family, nesting=nesting)(r["point"])
            ctx.charge("witness_validation", report["wall_sec"])
            members = frozenset(report["support"])
            if not report["valid"]:
                ctx.counts["rejected_witnesses"] += 1
                ctx.event("rejected_witness", stage=stage, members=sorted(members), failures=report["failures"])
                status = "rejected_witness"
                break
            if members in seen:
                ctx.event("duplicate_support", stage=stage, members=sorted(members))
                status = "duplicate_support"
                break
            seen.add(members)
            found.append(members)
            points[members] = r["point"]
            ctx.save_witness(members, r["point"], role=stage)
            ctx.event("support", stage=stage, family=family.label, support_id=bc.support_id(members),
                      members=sorted(members), size=len(members), index=len(found),
                      min_abs_active=report["min_abs_active"],
                      active_in_decimal_band=report["active_in_decimal_band"], evidence="W")
            session.add(build_cut(session.spec, family, members))
        elif r["status"] == "unsat":
            status = "proposed_exhausted"
            break
        else:
            status = "deadline" if ctx.remaining() < MIN_QUERY_SEC or "timeout" in str(r["reason_unknown"]) \
                or "canceled" in str(r["reason_unknown"]) else "unknown"
            break
    ctx.event("enumeration_end", stage=stage, family=family.label, status=status, n_supports=len(found))
    result = {"status": status, "supports": found, "points": points, "exhaustion": None}
    if status == "proposed_exhausted":
        spec, spec_sec = _spec(ctx, family, cuts=[sorted(s) for s in found])
        key = f"{stage}_exhaustion"
        q = qualify(spec, family, seed=ctx.seed, folder=ctx.folder, key=key, remaining=ctx.remaining,
                    ledger=ctx.ledger, validate=_validator(ctx, family, blocked=seen))
        ctx.charge_qualification(q)
        result["exhaustion"] = q
        ctx.event("qualification", stage=stage, role="exhaustion", family=family.label, key=key,
                  query_sha256=spec["sha256"], label=q["label"], reason=q.get("reason"),
                  n_cuts=len(found), spec_build_sec=spec_sec, proof_bytes=q["cost"].get("proof_bytes"),
                  ethos=(q.get("proof_check") or {}).get("status"))
        if q["label"] == "qualified_negative":
            ctx.event("enumeration_complete", stage=stage, family=family.label, n_supports=len(found), evidence="Q")
        elif q["label"] in {"exact_point", "contradiction"}:
            ctx.event("defect", stage=stage, what="exhaustion query has a point after incremental UNSAT",
                      label=q["label"])
    return result


def build_cut(spec, family, members):
    from bench_family import cut_term
    return cut_term(spec, family.counted, sorted(members))


def arm_enumeration(ctx, family, *, nesting=None):
    res = enumerate_supports(ctx, family, stage="enumerate_" + family.label, nesting=nesting)
    if res["exhaustion"] and res["exhaustion"]["label"] == "qualified_negative":
        union = sorted(set().union(*res["supports"])) if res["supports"] else []
        ctx.event("union_complete", family=family.label, union=union, evidence="Q",
                  argument="every support with |S| <= C enumerated; exhaustion query qualified")


def arm_census(ctx, family):
    """Direct reaction-union expansion (archived census_expansion loop, no query cap)."""
    session = _session(ctx, family, stage="census_" + family.label)
    possible = set(family.possible)
    known: set = set()
    status = None
    n = 0
    while True:
        unseen = possible - known
        if not unseen:
            status = "all_witnessed"
            break
        rem = ctx.remaining()
        if rem < MIN_QUERY_SEC:
            status = "deadline"
            break
        term = fold(["or", *[_active_term(session.spec, j) for j in sorted(unseen)]])
        guard = session.guard(term)
        r = session.check([guard], timeout_sec=rem)
        n += 1
        ctx.counts["discovery_queries"] += 1
        ctx.charge("discovery_solving", r.get("wall_sec", r["native_sec"]), r["cpu_sec"])
        ctx.event("discovery_query", stage="census", n=n, status=r["status"], unseen_size=len(unseen),
                  native_sec=r["native_sec"], reason_unknown=r["reason_unknown"])
        if r["status"] == "sat":
            report = _validator(ctx, family, unseen=unseen)(r["point"])
            ctx.charge("witness_validation", report["wall_sec"])
            if not report["valid"]:
                ctx.counts["rejected_witnesses"] += 1
                ctx.event("rejected_witness", stage="census", members=report["support"], failures=report["failures"])
                status = "rejected_witness"
                break
            members = frozenset(report["support"])
            new = sorted(members & unseen)
            known |= members
            ctx.save_witness(members, r["point"], role="census")
            ctx.event("union_expansion", family=family.label, support_id=bc.support_id(members),
                      members=sorted(members), new=new, known_size=len(known), evidence="W",
                      active_in_decimal_band=report["active_in_decimal_band"])
        elif r["status"] == "unsat":
            status = "proposed_unsat"
            break
        else:
            status = "deadline" if ctx.remaining() < MIN_QUERY_SEC or "timeout" in str(r["reason_unknown"]) \
                or "canceled" in str(r["reason_unknown"]) else "unknown"
            break
    residual = sorted(possible - known)
    ctx.event("census_end", family=family.label, status=status, known=sorted(known), residual=residual)
    if status == "all_witnessed":
        ctx.event("union_complete", family=family.label, union=sorted(known), evidence="W",
                  argument="every possible counted reaction has an exactly validated witness")
    elif status == "proposed_unsat":
        spec, spec_sec = _spec(ctx, family, unseen=residual)
        q = qualify(spec, family, seed=ctx.seed, folder=ctx.folder, key="census_residual",
                    remaining=ctx.remaining, ledger=ctx.ledger, validate=_validator(ctx, family, unseen=residual))
        ctx.charge_qualification(q)
        ctx.event("qualification", stage="census", role="residual", family=family.label, key="census_residual",
                  query_sha256=spec["sha256"], label=q["label"], reason=q.get("reason"), residual=residual,
                  spec_build_sec=spec_sec,
                  proof_bytes=q["cost"].get("proof_bytes"), ethos=(q.get("proof_check") or {}).get("status"))
        if q["label"] == "qualified_negative":
            ctx.event("union_complete", family=family.label, union=sorted(known), evidence="W+Q",
                      argument="witnessed reactions W; no unseen counted reaction can participate (residual query Q)")
        elif q["label"] in {"exact_point", "contradiction"}:
            ctx.event("defect", stage="census", what="residual query has a point after incremental UNSAT",
                      label=q["label"])


def _b_closure(classes: dict, supports: dict, exhaustion_q: bool):
    """Union closure for B (spec section 7). Returns (complete, argument)."""
    if not exhaustion_q:
        return False, None
    confirmed = set().union(*[supports[s] for s, c in classes.items() if c == "feasible"]) if classes else set()
    covered, blocking = [], []
    for sid, cls in classes.items():
        if cls in {"feasible", "infeasible"}:
            continue
        if supports[sid] <= confirmed:
            covered.append(sid)
        else:
            blocking.append(sid)
    if blocking:
        return False, None
    return True, {"fba_enumeration": "certified exhaustive (Q)",
                  "feasible_supports_W": sum(1 for c in classes.values() if c == "feasible"),
                  "infeasible_supports_Q": sum(1 for c in classes.values() if c == "infeasible"),
                  "unresolved_supports_inside_confirmed_union": sorted(covered),
                  "rule": "every FBA support is W-feasible, Q-infeasible, or contains only reactions already "
                          "confirmed in the TFA union; TFA supports are contained in FBA supports (verified nesting)",
                  "union": sorted(confirmed)}


def arm_filter(ctx, fba, tfa):
    """B: own FBA enumeration, then the existential fixed-pattern TFA question for every FBA support."""
    stage1 = enumerate_supports(ctx, fba, stage="B_enumerate_fba")
    supports = {bc.support_id(s): s for s in stage1["supports"]}
    exhaustion_q = bool(stage1["exhaustion"] and stage1["exhaustion"]["label"] == "qualified_negative")
    if not supports:
        if exhaustion_q:
            ctx.event("union_complete", family="tfa", union=[], evidence="Q",
                      argument="certified exhaustive FBA enumeration found no support; nesting")
            ctx.event("tfa_support_count_complete", n_tfa_supports=0, evidence="Q")
        return
    if ctx.remaining() < MIN_QUERY_SEC:
        ctx.event("filter_not_started", reason="deadline after FBA enumeration", n_fba_supports=len(supports))
        return
    classes: dict = {}
    pending: list = []
    existential_z3: dict = {}
    flux_names = [v["name"] for v in fba.data["variables"]]
    for sid, members in supports.items():
        rem = ctx.remaining()
        if rem < MIN_QUERY_SEC:
            classes[sid] = "unresolved"
            ctx.event("filter", support_id=sid, result="unresolved", reason="deadline")
            continue
        # Step 1 (fast path): extend B's own FBA witness of S (every FBA-family flux fixed).
        # Its failure never rejects S. Step 2: the existential question, everything but the
        # counted pattern free. Both are fresh exact z3 sessions on the fixed-pattern spec.
        spec, spec_sec = _spec(ctx, tfa, pattern=sorted(members))
        path = "extension"
        t0, c0 = time.perf_counter(), _self_cpu()
        session = Z3Session(spec, seed=ctx.seed)
        point = stage1["points"][members]
        for j in flux_names:
            if j in session.x:
                value = Fraction(point[j])
                session.add(["eq", ["var", j], ["num", value.numerator, value.denominator]])
            elif Fraction(spec["fixed"][j]) != Fraction(point[j]):
                raise ValueError("FBA witness disagrees with a fixed TFA variable: " + j)
        ctx.charge("construction", time.perf_counter() - t0, _self_cpu() - c0)
        r = session.check(timeout_sec=ctx.remaining())
        ctx.counts["filter_queries"] += 1
        ctx.charge("filter_solving", r.get("wall_sec", r["native_sec"]), r["cpu_sec"])
        ctx.event("filter_query", support_id=sid, path=path, status=r["status"], native_sec=r["native_sec"],
                  query_sha256=spec["sha256"], spec_build_sec=spec_sec)
        if r["status"] != "sat" and ctx.remaining() >= MIN_QUERY_SEC:
            # The existential step is the archived z3 worker on the saved fixed-pattern spec, in this
            # process group and killed at the remaining deadline (z3's own timeout was seen to overshoot
            # by > 100 s on these queries). An unsat answer is reused as the z3 leg of qualification.
            path = "existential"
            key = "B_filter_" + bc.sha256_bytes(sid.encode())[:16]
            z = run_worker(spec, tfa.data, engine="z3", seed=ctx.seed, folder=ctx.folder, key=key + "_z3",
                           limit_sec=ctx.remaining(), ledger=ctx.ledger)
            existential_z3[sid] = z
            ctx.counts["filter_queries"] += 1
            ctx.counts["solver_processes"] += 1
            ctx.charge("filter_solving", z["process_wall_sec"], z["process_cpu_sec"])
            r = {"status": z["status"] if z["status"] in {"sat", "unsat"} else "unknown", "point": z.get("point"),
                 "native_sec": z.get("native_sec"), "reason_unknown": z.get("reason_unknown") or z["status"]}
            ctx.event("filter_query", support_id=sid, path=path, status=z["status"], native_sec=z.get("native_sec"),
                      process_wall_sec=z["process_wall_sec"], query_sha256=spec["sha256"])
        elif r["status"] != "sat":
            r = {"status": "unknown", "reason_unknown": "deadline before the existential query"}
        if r["status"] == "sat":
            report = _validator(ctx, tfa, pattern=members, nesting=fba)(r["point"])
            ctx.charge("witness_validation", report["wall_sec"])
            if report["valid"]:
                classes[sid] = "feasible"
                ctx.save_witness(members, r["point"], role="B_filter")
                ctx.event("filter", support_id=sid, members=sorted(members), result="feasible", evidence="W",
                          active_in_decimal_band=report["active_in_decimal_band"],
                          path=path, native_sec=r["native_sec"])
            else:
                ctx.counts["rejected_witnesses"] += 1
                classes[sid] = "unresolved"
                ctx.event("rejected_witness", stage="B_filter", members=sorted(members), failures=report["failures"])
                ctx.event("filter", support_id=sid, result="unresolved", reason="rejected witness",
                          failures=report["failures"])
        elif r["status"] == "unsat":
            classes[sid] = "pending_negative"
            pending.append(sid)
            ctx.event("filter", support_id=sid, members=sorted(members), result="z3_unsat_single_engine",
                      path=path, native_sec=r["native_sec"])
        else:
            classes[sid] = "unresolved"
            ctx.event("filter", support_id=sid, result="unresolved", reason=str(r["reason_unknown"]))
    # Pending negatives: those that matter for the union first, then the rest (exact counts).
    confirmed = set().union(*[supports[s] for s, c in classes.items() if c == "feasible"]) if classes else set()
    order = sorted(pending, key=lambda s: (supports[s] <= confirmed, len(supports[s]), s))
    union_done = False

    def check_closure():
        nonlocal union_done
        if union_done:
            return
        done, argument = _b_closure({s: ("unresolved" if c == "pending_negative" else c) for s, c in classes.items()},
                                    supports, exhaustion_q)
        if done:
            union_done = True
            ctx.event("union_complete", family="tfa", union=argument["union"], evidence="W+Q", argument=argument)

    check_closure()
    for i, sid in enumerate(order):
        if ctx.remaining() < MIN_QUERY_SEC:
            for rest in order[i:]:
                classes[rest] = "unresolved"
                ctx.event("filter_qualification", support_id=rest, label="unresolved", reason="deadline")
            break
        spec, spec_sec = _spec(ctx, tfa, pattern=sorted(supports[sid]))
        key = "B_filter_" + bc.sha256_bytes(sid.encode())[:16]
        q = qualify(spec, tfa, seed=ctx.seed, folder=ctx.folder, key=key, remaining=ctx.remaining,
                    ledger=ctx.ledger, validate=_validator(ctx, tfa, pattern=supports[sid], nesting=fba),
                    z3_result=existential_z3.get(sid))
        ctx.charge_qualification(q)
        if q["label"] == "qualified_negative":
            classes[sid] = "infeasible"
        elif q["label"] == "exact_point":
            classes[sid] = "feasible"
            ctx.event("defect", stage="B_filter", what="fixed-pattern query has a point after incremental UNSAT",
                      support_id=sid)
        else:
            classes[sid] = "unresolved"
        ctx.event("filter_qualification", support_id=sid, members=sorted(supports[sid]), key=key,
                  query_sha256=spec["sha256"], label=q["label"], reason=q.get("reason"), spec_build_sec=spec_sec,
                  proof_bytes=q["cost"].get("proof_bytes"), ethos=(q.get("proof_check") or {}).get("status"))
        check_closure()
    if ctx.remaining() >= 0:
        check_closure()
    if exhaustion_q and all(c in {"feasible", "infeasible"} for c in classes.values()):
        ctx.event("tfa_support_count_complete", n_tfa_supports=sum(1 for c in classes.values() if c == "feasible"),
                  evidence="W+Q")
    ctx.event("filter_end", classes=classes)


def run_arm(ctx: RunContext, arm: str, fba: Family, tfa: Family) -> None:
    ctx.event("arm_start", arm=arm, ceiling=ctx.ceiling, seed=ctx.seed, budget_s=ctx.budget_s,
              start_lag_sec=ctx.start_lag_sec, end_margin_sec=END_MARGIN_SEC,
              method=ARM_METHOD[arm], family=ARM_FAMILY[arm], pid=os.getpid(), pgid=os.getpgid(0))
    if arm == "A":
        arm_enumeration(ctx, fba)
    elif arm == "C":
        arm_enumeration(ctx, tfa, nesting=fba)
    elif arm == "B":
        arm_filter(ctx, fba, tfa)
    elif arm == "D":
        arm_census(ctx, tfa)
    elif arm == "E":
        arm_census(ctx, fba)
    else:
        raise ValueError(arm)
    # Close the decomposition: what no component covers (cut compilation, event and witness
    # logging, bookkeeping) is reported as its own component, so the components sum to the runner's wall.
    ctx.cost["unattributed_harness_wall_sec"] = max(0.0, ctx.elapsed() - sum(
        v for k, v in ctx.cost.items() if k.endswith("_wall_sec") and k != "unattributed_harness_wall_sec"))
    ctx.event("arm_end", cost=dict(ctx.cost), counts=dict(ctx.counts), remaining_sec=ctx.remaining())


def summarize(folder) -> dict:
    """The run summary, built only from events.jsonl (works for finished and killed runs)."""
    folder = Path(folder)
    ev = bc.read_jsonl(folder / "events.jsonl")
    first = next((e for e in ev if e["event"] == "arm_start"), {})
    arm = first.get("arm")
    end = next((e for e in reversed(ev) if e["event"] == "arm_end"), None)
    out = {"arm": arm, "ceiling": first.get("ceiling"), "seed": first.get("seed"), "budget_s": first.get("budget_s"),
           "method": first.get("method"), "family": first.get("family"), "runner_finished": end is not None,
           "cost": (end or {}).get("cost"), "counts": (end or {}).get("counts")}
    if end is None:
        # Reconstruct cost counters from events (the runner was killed before arm_end).
        cost = defaultdict(float)
        counts = defaultdict(int)
        for e in ev:
            if e["event"] == "discovery_query":
                cost["discovery_solving_wall_sec"] += e.get("native_sec") or 0.0
                counts["discovery_queries"] += 1
            if e["event"] == "compiled":
                cost["construction_wall_sec"] += e.get("compile_sec") or 0.0
            if e["event"] == "family_loaded":
                cost["construction_wall_sec"] += e.get("wall_sec") or 0.0
            if e["event"] in {"qualification", "filter_qualification"}:
                counts["qualification_queries"] += 1
            # spec builds charged by _spec (exhaustion, residual, B's fixed patterns)
            cost["construction_wall_sec"] += e.get("spec_build_sec") or 0.0
            if e["event"] == "filter_query":
                cost["filter_solving_wall_sec"] += e.get("native_sec") or 0.0
                counts["filter_queries"] += 1
        # Worker and checker processes, from the call ledger (each call_end carries its wall and CPU).
        calls = bc.read_jsonl(folder / "calls.jsonl") if (folder / "calls.jsonl").exists() else []
        starts = {c["call"]: c for c in calls if c.get("event") == "call_start"}
        ended = set()
        for c in calls:
            if c.get("event") != "call_end" or c["call"] not in starts:
                continue
            ended.add(c["call"])
            stage, key = starts[c["call"]].get("stage"), (starts[c["call"]].get("detail") or {}).get("key") or ""
            comp = {"worker_cvc5": "proof_production_export", "external_cpc_check": "independent_checking"}.get(
                stage, "filter_solving" if key.startswith("B_filter_") else "qualification_solving")
            cost[comp + "_wall_sec"] += c.get("wall_sec") or 0.0
            cost[comp + "_cpu_sec"] += c.get("cpu_sec") or 0.0
            counts["checker_processes" if stage == "external_cpc_check" else "solver_processes"] += 1
        out["in_flight_calls_at_kill"] = [{"stage": c.get("stage"), "key": (c.get("detail") or {}).get("key"),
                                           "start_utc": c.get("utc")} for k, c in starts.items() if k not in ended]
        out["cost"], out["counts"] = dict(cost), dict(counts)
        out["cost_note"] = ("runner killed before arm_end: costs reconstructed from events.jsonl and calls.jsonl "
                            "(lower bounds; the step in flight at the kill and the harness time are not included)")
    defects = [e for e in ev if e["event"] in {"defect", "rejected_witness", "duplicate_support", "truncated_line"}]
    out["defects"] = defects
    stage_supports = defaultdict(list)
    for e in ev:
        if e["event"] == "support":
            stage_supports[e["stage"]].append(e)
    enum_end = {e["stage"]: e for e in ev if e["event"] == "enumeration_end"}
    enum_complete = {e["stage"]: e for e in ev if e["event"] == "enumeration_complete"}
    quals = [e for e in ev if e["event"] == "qualification"]
    out["enumeration"] = {}
    for stage in sorted(set(stage_supports) | set(enum_end)):
        sup = stage_supports.get(stage, [])
        complete = stage in enum_complete
        out["enumeration"][stage] = {
            "family": (enum_end.get(stage) or (sup[0] if sup else {})).get("family"),
            "status": (enum_end.get(stage) or {}).get("status", "killed_during_enumeration"),
            "complete": complete, "evidence": "Q" if complete else None,
            "t_complete": enum_complete[stage]["t"] if complete else None,
            "n_supports": len(sup), "support_count": len(sup) if complete else None,
            "support_count_lower_bound": len(sup),
            "supports": sorted(e["support_id"] for e in sup),
            "support_sizes": sorted(e["size"] for e in sup),
            "exhaustion_qualification": next(({k: q.get(k) for k in ("label", "reason", "query_sha256", "proof_bytes", "ethos", "t")}
                                              for q in quals if q.get("stage") == stage and q.get("role") == "exhaustion"), None)}
    # Union
    union_ev = next((e for e in ev if e["event"] == "union_complete"), None)
    if arm in {"D", "E"}:
        inner = sorted(set().union(*[set(e["members"]) for e in ev if e["event"] == "union_expansion"]))
        census_end = next((e for e in ev if e["event"] == "census_end"), None)
        out["census"] = {"status": (census_end or {}).get("status", "killed_during_discovery"),
                         "n_expansions": sum(1 for e in ev if e["event"] == "union_expansion"),
                         "residual": (census_end or {}).get("residual"),
                         "residual_qualification": next(({k: q.get(k) for k in ("label", "reason", "query_sha256", "proof_bytes", "ethos", "t")}
                                                         for q in quals if q.get("role") == "residual"), None)}
    elif arm == "B":
        filt = [e for e in ev if e["event"] == "filter"]
        fq = {e["support_id"]: e for e in ev if e["event"] == "filter_qualification"}
        classes = {}
        for e in filt:
            sid = e["support_id"]
            res = e["result"]
            if res == "feasible":
                classes[sid] = "feasible_W"
            elif res == "z3_unsat_single_engine":
                lab = (fq.get(sid) or {}).get("label")
                classes[sid] = "infeasible_Q" if lab == "qualified_negative" else \
                    "feasible_W" if lab == "exact_point" else "unresolved"
            else:
                classes[sid] = "unresolved"
        feas_members = [set(e["members"]) for e in filt if e["result"] == "feasible"]
        feas_members += [set(fq[s]["members"]) for s in fq if fq[s].get("label") == "exact_point"]
        inner = sorted(set().union(*feas_members)) if feas_members else []
        fba_stage = out["enumeration"].get("B_enumerate_fba", {})
        n_fba = fba_stage.get("n_supports", 0)
        tcc = next((e for e in ev if e["event"] == "tfa_support_count_complete"), None)
        out["filter"] = {"n_fba_supports": n_fba, "n_classified": len(classes),
                         "n_not_reached": n_fba - len(classes),
                         "classes": classes,
                         "n_feasible_W": sum(1 for c in classes.values() if c == "feasible_W"),
                         "n_infeasible_Q": sum(1 for c in classes.values() if c == "infeasible_Q"),
                         "n_unresolved": sum(1 for c in classes.values() if c == "unresolved") + n_fba - len(classes),
                         "tfa_support_ids": sorted(s for s, c in classes.items() if c == "feasible_W"),
                         "tfa_support_count": tcc["n_tfa_supports"] if tcc else None,
                         "tfa_support_count_complete": tcc is not None,
                         "t_tfa_support_count_complete": tcc["t"] if tcc else None,
                         "filter_not_started": any(e["event"] == "filter_not_started" for e in ev)}
    else:
        stage = next(iter(out["enumeration"]), None)
        inner = sorted(set().union(*[set(e["members"]) for e in stage_supports.get(stage, [])])) if stage else []
    out["union"] = {"union_family": "tfa" if arm in {"B", "C", "D"} else "fba",
                    "inner": inner, "inner_size": len(inner),
                    "complete": union_ev is not None,
                    "evidence": (union_ev or {}).get("evidence"),
                    "t_complete": (union_ev or {}).get("t"),
                    "complete_union": (union_ev or {}).get("union"),
                    "argument": (union_ev or {}).get("argument"),
                    "outer": (union_ev or {}).get("union"),
                    "outer_note": None if union_ev else "no valid outer set beyond the trivial one (all possible counted reactions)"}
    out["last_event_t"] = ev[-1]["t"] if ev else None
    words = ("deadline", "timeout", "canceled")
    out["deadline_reached"] = any(any(w in str(e.get(k, "")) for w in words for k in ("status", "reason", "label"))
                                  for e in ev if e["event"] not in {"discovery_query"}) or \
        any(e["event"] == "discovery_query" and e.get("status") == "unknown" for e in ev)
    out["runner_error"] = next((e.get("error") for e in ev if e["event"] == "runner_error"), None)
    return out
