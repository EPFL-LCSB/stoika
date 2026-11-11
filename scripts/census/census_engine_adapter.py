#!/usr/bin/env python
"""
Adapter from a CENSUS case to the historical registry entries.

The 14 historical ids named in ``docs/census/experimental_plan.md:154-167`` do
not exist as strings in the code.  This module maps each one to the callable it
actually reaches today (see ``configs/census/first_figures/method_registry.tsv``
for the full mapping and its evidence), normalises the four different return
types onto one contract, and counts *every* native solve -- including solves
made inside spawned worker processes -- via the repository's own
``STOIKA_MILP_TRACE_DIR`` hook, which instruments
``GurobiInterface.optimize`` itself.

Nothing here reimplements a strategy.  Where an entry cannot be reached without
a rewrite, it stays unavailable and says why.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import glob
import json
import os
from pathlib import Path
import sys
import time
from typing import Any

REPO = Path(__file__).resolve().parents[2]


# ---------------------------------------------------------------------------
# model construction
# ---------------------------------------------------------------------------
def fixture_to_thermo_model(fx):
    """
    Build a stoika ThermoModel for one analytic fixture.

    Routed through cobrapy so the model passes through exactly the same
    importer the biological cases use, rather than a private construction path.
    """
    import cobra

    from stoika.core.thermo_model import ThermoModel
    from stoika.io.sbml_importer import from_cobra_model

    cm = cobra.Model(fx.name)
    mets = {mid: cobra.Metabolite(mid, compartment="c") for mid in fx.metabolites}
    cm.add_metabolites(list(mets.values()))
    rxns = []
    for rid, (stoich, lb, ub) in fx.reactions.items():
        r = cobra.Reaction(rid, lower_bound=float(lb), upper_bound=float(ub))
        rxns.append(r)
    cm.add_reactions(rxns)
    for rid, (stoich, _, _) in fx.reactions.items():
        cm.reactions.get_by_id(rid).add_metabolites(
            {mets[m]: float(c) for m, c in stoich.items()}
        )
    obj_id, level = fx.requirement
    cm.reactions.get_by_id(obj_id).lower_bound = float(level)
    cm.objective = obj_id
    bm = from_cobra_model(cm, model_id=fx.name)
    return ThermoModel(bm, name=f"{fx.name}_fba_like")


def cobra_case_to_thermo_model(
    cobra_model,
    counted: list[str],
    requirement: tuple[str, float],
    *,
    uptake_only: bool,
):
    """Apply the frozen case to a cobra model and wrap it for the engine."""
    from stoika.core.thermo_model import ThermoModel
    from stoika.io.sbml_importer import from_cobra_model

    cm = cobra_model.copy()
    if uptake_only:
        for rid in counted:
            cm.reactions.get_by_id(rid).upper_bound = 0.0
    obj_id, level = requirement
    cm.reactions.get_by_id(obj_id).lower_bound = float(level)
    cm.objective = obj_id
    bm = from_cobra_model(cm, model_id=cm.id)
    return ThermoModel(bm, name=f"{cm.id}_fba_like")


# ---------------------------------------------------------------------------
# uniform solve counting through the repository's own trace hook
# ---------------------------------------------------------------------------
class SolveTrace:
    """
    Count and time every native solve, workers included.

    ``GurobiInterface.optimize`` writes one JSON line per solve into a
    pid-tagged file when ``STOIKA_MILP_TRACE_DIR`` is set.  Because the
    pools use *spawn*, and spawn inherits the environment, worker processes
    trace themselves -- which is how a hidden parallel resource becomes
    visible rather than being taken on trust.
    """

    def __init__(self, root: Path, tag: str):
        self.dir = root / tag
        self.dir.mkdir(parents=True, exist_ok=True)
        # Trace files are pid-tagged and appended to.  A re-run of the same arm
        # would otherwise re-count the previous run's solves -- measured on
        # 2026-09-11, where the counts doubled exactly.  Clear first.
        for stale in self.dir.glob("milp_trace_*.jsonl"):
            stale.unlink()
        self._prev = os.environ.get("STOIKA_MILP_TRACE_DIR")

    def __enter__(self) -> SolveTrace:
        os.environ["STOIKA_MILP_TRACE_DIR"] = str(self.dir)
        return self

    def __exit__(self, *exc) -> None:
        if self._prev is None:
            os.environ.pop("STOIKA_MILP_TRACE_DIR", None)
        else:
            os.environ["STOIKA_MILP_TRACE_DIR"] = self._prev

    def read(self) -> dict[str, Any]:
        files = sorted(glob.glob(str(self.dir / "milp_trace_*.jsonl")))
        recs: list[dict[str, Any]] = []
        per_pid: dict[str, int] = {}
        for f in files:
            pid = Path(f).stem.replace("milp_trace_", "")
            n = 0
            for line in Path(f).read_text().splitlines():
                if not line.strip():
                    continue
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue
                r["pid"] = pid
                recs.append(r)
                n += 1
            per_pid[pid] = n
        recs.sort(key=lambda r: r.get("t_start_unix") or 0.0)
        mip = sum(1 for r in recs if r.get("is_mip"))
        return {
            "n_solves": len(recs),
            "n_mip_solves": mip,
            "n_lp_solves": len(recs) - mip,
            "n_processes_observed": len(per_pid),
            "solves_per_pid": per_pid,
            "solver_seconds": round(
                sum(float(r.get("wall_sec") or 0.0) for r in recs), 4
            ),
            "status_counts": _counts(r.get("status") for r in recs),
            "records": recs,
        }


def _counts(it) -> dict[str, int]:
    out: dict[str, int] = {}
    for x in it:
        out[str(x)] = out.get(str(x), 0) + 1
    return out


#: the engine's escape hatch back to the pre-2026-09-14 status reading
TRUST_PRUNED_STATUS_ENV = "STOIKA_TRUST_PRUNED_STATUS"


def _stamp_legacy_status_trust(out, arm_log: Path) -> None:
    """Record whether this arm could have accepted a status as a proof.

    The order requires that ``STOIKA_TRUST_PRUNED_STATUS=1`` must not be
    able to produce a publication-eligible exclusion or completeness claim.
    Two independent marks are taken, because the solves happen in SPAWNED
    workers whose module state the parent cannot read:

    * the environment as this arm was launched -- the flag reaches a spawned
      worker through the environment, so the parent's view is authoritative
      about what was PERMITTED;
    * the count of ``[PRUNED-STATUS-LEGACY]`` lines the workers actually wrote
      into the arm log -- authoritative about what was USED.

    ``judge()`` refuses any arm where the flag was permitted, whether or not it
    was exercised: an arm that merely might have taken an uncertified absence
    cannot be told apart from one that did, after the fact.
    """
    permitted = os.environ.get(TRUST_PRUNED_STATUS_ENV, "").strip().lower() in (
        "1", "true", "yes", "on")
    used = 0
    try:
        if arm_log.exists():
            used = arm_log.read_text(errors="replace").count(
                "[PRUNED-STATUS-LEGACY]")
    except OSError:
        used = -1
    out.native_stats["legacy_pruned_status_permitted"] = permitted
    out.native_stats["legacy_pruned_status_acceptances_logged"] = used
    out.native_stats["publication_eligible"] = not permitted and used <= 0


# ---------------------------------------------------------------------------
# per-arm isolation
# ---------------------------------------------------------------------------
def clear_scan_cache() -> bool:
    """
    Remove the scan checkpoint directory before an arm runs.

    ``persistent_scan`` caches its phase-1 classification under
    ``Path.cwd()/min_scan_cache`` (``persistent_scan.py:2706``) when no
    ``cache_dir`` is supplied, and that path is process-global.  Leaving it in
    place would let one arm's classification reach the next one, so it is
    cleared between arms and its prior presence is recorded.

    The engine does carry its own guard -- it compares a ``bounds_hash`` and
    recomputes on a mismatch -- which was observed firing during this phase.
    The cache is still cleared, because a guard that depends on the bounds
    differing is not a guarantee when two arms share identical bounds.
    """
    import shutil

    d = Path.cwd() / "min_scan_cache"
    existed = d.exists()
    if existed:
        shutil.rmtree(d, ignore_errors=True)
    return existed


class CapturedOutput:
    """
    Send an arm's own logging to a file, workers included.

    The scan workers are spawned processes that inherit file descriptors 1 and
    2, so a python-level redirect would miss them.  This redirects at the
    descriptor level and restores afterwards; the log file is kept as evidence.
    """

    def __init__(self, path: Path):
        self.path = path
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._fh = None
        self._saved: tuple[int, int] | None = None

    def __enter__(self) -> CapturedOutput:
        sys.stdout.flush()
        sys.stderr.flush()
        self._fh = open(self.path, "a", buffering=1)
        self._saved = (os.dup(1), os.dup(2))
        os.dup2(self._fh.fileno(), 1)
        os.dup2(self._fh.fileno(), 2)
        return self

    def __exit__(self, *exc) -> None:
        sys.stdout.flush()
        sys.stderr.flush()
        if self._saved:
            os.dup2(self._saved[0], 1)
            os.dup2(self._saved[1], 2)
            os.close(self._saved[0])
            os.close(self._saved[1])
        if self._fh:
            self._fh.close()


# ---------------------------------------------------------------------------
# normalised result
# ---------------------------------------------------------------------------
@dataclass
class EntryResult:
    method_id: str
    case_id: str
    state: str  # ran | unavailable | error | blocked
    a_minus: frozenset[str] = frozenset()
    a_plus: frozenset[str] = frozenset()
    obligatory: frozenset[str] | None = None
    excluded: frozenset[str] = frozenset()
    unresolved: frozenset[str] = frozenset()
    k_star: int | None = None
    k_star_evidence: str = ""
    supports: list[frozenset[str]] = field(default_factory=list)
    family_closed: bool = False
    union_closed: bool = False
    terminal_state: str = ""
    wall_sec: float = 0.0
    conditioning_sec: float = 0.0
    trace: dict[str, Any] = field(default_factory=dict)
    native_stats: dict[str, Any] = field(default_factory=dict)
    why: str = ""

    def to_json(self) -> dict[str, Any]:
        t = dict(self.trace)
        t.pop("records", None)
        return {
            "method_id": self.method_id,
            "case_id": self.case_id,
            "state": self.state,
            "why": self.why,
            "a_minus": sorted(self.a_minus),
            "n_a_minus": len(self.a_minus),
            "a_plus": sorted(self.a_plus),
            "n_a_plus": len(self.a_plus),
            "d_union": sorted(self.a_plus - self.a_minus),
            "n_d_union": len(self.a_plus - self.a_minus),
            "obligatory": (
                sorted(self.obligatory) if self.obligatory is not None else None
            ),
            "excluded": sorted(self.excluded),
            "unresolved": sorted(self.unresolved),
            "k_star": self.k_star,
            "k_star_evidence": self.k_star_evidence,
            "n_supports": len(self.supports),
            "supports": [sorted(s) for s in self.supports],
            "family_closed": self.family_closed,
            "union_closed": self.union_closed,
            "terminal_state": self.terminal_state,
            "wall_sec": round(self.wall_sec, 4),
            "conditioning_sec": round(self.conditioning_sec, 4),
            "solve_trace": t,
            "native_stats": self.native_stats,
        }


# ---------------------------------------------------------------------------
# family A: the six superset strategies over ONE shared context
# ---------------------------------------------------------------------------
FAMILY_A = {
    "superset.per_reaction_scan": "per_reaction_scan",
    "superset.maxflip": "maxflip",
    "superset.max_coverage": "max_coverage",
    "superset.expansion": "expansion",
    "superset.convergence_kbest": "convergence_kbest",
    "superset.exhaustive_enumeration": "exhaustive_enumeration",
}


#: The reference-eligible numerical base of SUPPORT_CONTRACT.md, applied
#: uniformly to every arm of the controlled replay.  The 2026-09-11 phase used
#: the engine's shipped DEFAULT_MILP_CONFIG instead (Presolve = 2,
#: MIPGap = 1e-6, NumericFocus = 1, ScaleFlag = 2) on the grounds that changing
#: it would no longer be the historical method.  That is true, and it also means
#: those timings were a mixed-configuration diagnostic rather than a controlled
#: comparison -- and Presolve = 2 has been measured in this repository returning
#: a wrong optimum with a matching bound.  The replay therefore pins one profile
#: for everyone and reads it back from every productive worker.
#
# One deliberate deviation, measured rather than assumed.  The contract's
# reference policy is `Presolve = 0`, which is what the LP-only subset reference
# uses.  It does NOT transfer to the MILP arms: with presolve disabled, every
# family-B entry fails on both biological cases with the engine's own validator
# reporting "Primary NU solution failed validation with 1 violation(s)" — the
# engine refusing a master solution rather than returning a wrong one, which is
# correct behaviour.  Isolated on 2026-09-14 by reverting one parameter at a
# time (`diagnose_profile_failure.py`, `profile_failure_diagnosis.json`):
#
#     shipped defaults              ran        A- = 10, k* = 1
#     common as written             ERROR      validator rejected the master
#     common + keep ScaleFlag = 2   ERROR      "
#     common + NumericFocus = 1     ERROR      "
#     common + MIPGap = 1e-6        ERROR      "
#     common + Presolve = 2         ran        A- = 10, k* = 1
#
# Presolve is the single cause.  A profile that half the portfolio cannot
# execute is not a common profile, so the ranked arms keep the engine's
# `Presolve = 2` and every other parameter is pinned.  The deviation is one
# parameter, applied identically to every arm, and recorded here and in the
# results.  Proof and exclusion re-solves still run at `Presolve = 0`
# (`persistent_scan_worker._CLEAN_PROOF_PROFILE`): discovery may use presolve,
# a certificate may not rest on it.
#
# A second measured correction, from the same diagnosis.  ``NumericFocus = 0``
# (also from the LP reference policy) costs a true member: under it
# ``backbone.probing.two_pass`` returns A- = A+ = 9 on the carbon case where the
# reference proves 10 -- it FALSELY EXCLUDES one component -- while the engine's
# shipped ``NumericFocus = 1`` returns 10 and is sound.
#
# The common profile therefore pins what comparability actually requires -- the
# tolerances, the optimality gap, the thread count and the seed -- and leaves the
# solver's numerical heuristics at the engine's shipped values.  Every arm still
# receives one identical configuration object, which is the control the
# 2026-09-11 run lacked.  What it does not do is impose an LP-reference policy on
# MILP search and then report the resulting breakage as a property of the
# strategies.
COMMON_PROFILE = {
    "FeasibilityTol": 1e-9,
    "OptimalityTol": 1e-9,
    "IntFeasTol": 1e-9,
    "MIPGap": 0.0,
    "MIPGapAbs": 0.0,
    "Presolve": 2,
    "NumericFocus": 1,
    "ScaleFlag": 2,
    "IntegralityFocus": 1,
}


def make_solver_config(
    time_limit_sec: float,
    threads: int = 1,
    seed: int = 0,
    profile: str = "common",
    presolve: int | None = None,
    extra_gurobi: dict | None = None,
):
    """
    Build the solver config for one arm.

    ``profile="common"`` applies the reference-eligible base of
    SUPPORT_CONTRACT.md uniformly -- this is what the controlled replay uses.
    ``profile="shipped"`` leaves the engine's own DEFAULT_MILP_CONFIG in place
    and is kept only for the labelled default-diagnostic stratum, so the
    2026-09-11 numbers remain reproducible.

    ``presolve`` overrides the profile's ``Presolve`` and nothing else.  It
    exists for the parity route of Stage C2: the same instance, the same
    seed, the same tolerances, solved twice, so that a reported integer that
    depends on presolve becomes visible instead of being trusted.  ``None``
    -- the default -- leaves every recorded run bit-for-bit unchanged.
    """
    from stoika.solvers.config import DEFAULT_MILP_CONFIG

    cfg = DEFAULT_MILP_CONFIG.model_copy(deep=True)
    cfg.time_limit_sec = float(time_limit_sec)
    cfg.solver_specific_params.setdefault("gurobi", {})
    cfg.solver_specific_params["gurobi"]["Threads"] = int(threads)
    cfg.solver_specific_params["gurobi"]["Seed"] = int(seed)
    if profile == "common":
        cfg.milp_gap_relative = COMMON_PROFILE["MIPGap"]
        cfg.milp_integer_feasibility_tolerance = COMMON_PROFILE["IntFeasTol"]
        cfg.lp_optimality_tolerance = COMMON_PROFILE["OptimalityTol"]
        cfg.lp_feasibility_tolerance = COMMON_PROFILE["FeasibilityTol"]
        cfg.numeric_emphasis_level = COMMON_PROFILE["NumericFocus"]
        g = cfg.solver_specific_params["gurobi"]
        for _k in ("Presolve", "IntegralityFocus", "ScaleFlag"):
            g[_k] = COMMON_PROFILE[_k]
        # ScaleFlag is left at the engine's shipped value: the common profile
        # changes only what the contract names, plus the one measured Presolve
        # deviation recorded above.
    elif profile != "shipped":
        raise ValueError(f"unknown profile {profile!r}")
    if presolve is not None:
        cfg.solver_specific_params["gurobi"]["Presolve"] = int(presolve)
    if extra_gurobi:
        # Diagnostic escape hatch -- OutputFlag/LogFile for a gap trajectory,
        # nothing a measured arm should carry.  Applied last so it is visible
        # in the "Applying SolverConfig" line the engine logs.
        cfg.solver_specific_params["gurobi"].update(extra_gurobi)
    return cfg


def build_shared_context(
    tm,
    counted: list[str],
    *,
    time_limit_sec: float,
    gap: float,
    trace_root: Path,
    seed: int = 0,
    profile: str = "common",
    presolve: int | None = None,
    extra_gurobi: dict | None = None,
):
    """
    Stage 1-3 once, for every family-A arm.

    ``in_subsystem_rxn_ids`` is EMPTY so Stage 2's in-subsystem lock is skipped,
    and ``gap`` is ``inf`` so the Stage-3 parsimony row is OMITTED.  Both are
    deliberate: with them in place the family-A strategies enumerate
    ``F0 INTERSECT {in-subsystem-maximal} INTERSECT {parsimony window}``, which
    is a strict subset of the target family F0 (see SUPPORT_CONTRACT.md, S6).

    The 2026-09-11 phase used a large FINITE gap (1e6) instead, intending the
    same thing.  That was wrong: it left a dense row of 5858 unit coefficients
    in the problem with a right-hand side of 3.6e8, which is not binding but is
    badly conditioned, and Gurobi returned FALSE INFEASIBILITIES on the probes.
    Those false infeasibilities are the true origin of the "false exclusions"
    reported then.  ``inf`` now means "omit the row" (strategy_runners.py).
    """
    from stoika.analysis.parsimony.reaction_activity.strategy_runners import (
        build_superset_context,
    )
    from stoika.solvers.gurobi_interface import GurobiInterface

    cfg = make_solver_config(
        time_limit_sec, seed=seed, profile=profile, presolve=presolve,
        extra_gurobi=extra_gurobi,
    )
    t0 = time.time()
    with (
        SolveTrace(trace_root, "shared_context") as tr,
        CapturedOutput(trace_root / "shared_context.log"),
    ):
        ctx = build_superset_context(
            tm,
            list(counted),
            set(),
            solver_prototype=GurobiInterface(),
            solver_config=cfg,
            gap=gap,
        )
    return ctx, time.time() - t0, tr.read()


#: Family-A strategies that ENUMERATE the support family.  `per_reaction_scan`
#: does not: it returns a per-component classification, so it can close a UNION
#: without ever listing a member of F_min.  Its `proven_complete` means "the
#: classification finished", and reading that as family completeness over-states
#: the evidence.
# Historical name: these strategies explore alternatives; this is NOT a
# family-exhaustion capability or certificate. Kept for import compatibility.
ENUMERATING_STRATEGIES = frozenset(
    {
        "superset.maxflip",
        "superset.max_coverage",
        "superset.expansion",
        "superset.convergence_kbest",
        "superset.exhaustive_enumeration",
    }
)

#: Strategies whose ``entries`` really are ONE ALTERNATIVE EACH.  The others put
#: the UNION in ``entries[0]["active"]`` and say so in the engine:
#:
#:   maxflip  — "Synthesise a single entry for downstream ranking ... we don't
#:              track individual alternatives here since maxflip's primary
#:              output is the partition, not the alternatives themselves"
#:              (strategy_runners.py:2987, ``"active": superset_union``)
#:   scan     — one entry, ``"active": set(superset_union)``
#:              (strategy_runners.py:2828)
#:
#: Reading those as supports is what made the 2026-09-14 replay record a single
#: "support" of size 8, 9 or 10 against a reference k* of 1 to 4, on every one of
#: the 36 maxflip and scan arms, and fail ``supports_all_in_reference_family`` on
#: nine of them while the arm was still accepted.  A union is not a support.
PER_ALTERNATIVE_ENTRY_STRATEGIES = frozenset(
    {
        "superset.max_coverage",
        "superset.expansion",
        "superset.convergence_kbest",
        "superset.exhaustive_enumeration",
    }
)


def _from_certified(
    res, counted: list[str], method_id: str, case_id: str, n_pool: int
) -> EntryResult:
    superset = frozenset(res.superset) & frozenset(counted)
    absent = frozenset(res.certified_absent) & frozenset(counted)
    undef = frozenset(res.undefined) & frozenset(counted)
    # Unreported reactions are unresolved, never silently excluded from A+.
    missing = frozenset(counted) - superset - absent - undef
    undef |= missing
    partition_consistent = not (superset & absent or superset & undef or absent & undef)
    if not partition_consistent:
        raise ValueError("inconsistent reaction-union partition: overlapping evidence sets")
    supports = []
    if method_id in PER_ALTERNATIVE_ENTRY_STRATEGIES:
        for e in res.entries or []:
            act = e.get("active")
            if act is not None:
                supports.append(frozenset(act) & frozenset(counted))
    k = None
    if res.z_star is not None and float(res.z_star) >= 0:
        k = int(round(n_pool - float(res.z_star)))
    return EntryResult(
        method_id=method_id,
        case_id=case_id,
        state="ran",
        a_minus=superset,
        a_plus=superset | undef,
        excluded=absent,
        unresolved=undef,
        k_star=k,
        k_star_evidence=(
            "Stage-1 cardinality optimum z* replayed from the "
            "shared context; k* = |pool| - z*"
        ),
        supports=supports,
        # CertifiedSupersetResult describes reaction reachability, even when
        # entries happen to contain individual witnesses. It supplies no
        # family-exhaustion certificate; the separate family adapter does.
        family_closed=False,
        union_closed=bool(res.proven_complete) and not bool(undef) and partition_consistent,
        terminal_state=str(res.converged_by),
        native_stats={
            "z_star": res.z_star,
            "p_floor": res.p_floor,
            "n_solutions": res.n_solutions,
            "proven_complete": bool(res.proven_complete),
            "p_floor_certified": bool(res.p_floor_certified),
            "converged_by": res.converged_by,
            "enumerates_the_family": False,
            "partition_consistent": partition_consistent,
            "unreported_reactions": sorted(missing),
            "completeness_claim": (
                "reaction union certified; family not enumerated"
                if bool(res.proven_complete) and not undef and partition_consistent
                else f"reaction union unresolved ({res.converged_by}); "
                "returned supports are witnesses, not an exhaustive family"
            ),
            "n_entries": len(res.entries or []),
        },
    )


def run_family_a(
    method_id: str,
    tm,
    ctx,
    counted: list[str],
    case_id: str,
    *,
    budget_sec: float,
    trace_root: Path,
    seed: int = 0,
    profile: str = "common",
    certified: bool = False,
    sparse_phi: bool = True,
    presolve: int | None = None,
    k_alternatives: int | None = None,
) -> EntryResult:
    """Run one family-A entry over a shared Stage-1-3 context.

    ``certified`` selects the residual certification pass.  Every CENSUS run
    before 2026-09-25 used ``False``, which is why five of six superset arms
    reported ``A+ = J`` in all 21 runs each with ZERO exclusions between them:
    at ``certified=False`` the residual is REPORTED unresolved rather than
    excluded.  It is a reporting policy, not a statement about what the
    algorithm could prove -- which is why the on/off pair is the chapter's
    decisive control and not a footnote.  Certification is budgeted
    computation: it may discover participants, prove exclusions, or leave
    components unresolved when a solve is inconclusive, so both bounds AND both
    costs are recorded.

    ``k_alternatives`` caps the Stage-4 enumeration.  Left ``None`` the
    engine uses ``K_EFFECTIVE = min(K, 2|J|, k_hard_cap)`` with
    ``k_hard_cap = 200``, which at Stage S's ``Presolve = 0`` costs ~15 h for
    ONE thermodynamic cell at ``|J| = 119`` -- measured 2026-09-28, 4.5 min
    per solve.  A cap is therefore declared rather than inherited, and a cell
    that reaches it reports a LOWER BOUND.  Note what the cap does and does
    not bind: the coverage bracket is closed by the residual certification
    pass, not by enumeration depth (Stage S R1 closed A- = A+ in three
    solves), so the cap limits how many supports are LISTED, not whether the
    bracket closes.

    ``presolve`` overrides the profile's ``Presolve``.  Stage S passes 0:
    measured 2026-09-28, ``Presolve = 2`` returned an optimum one unit low
    with a matching bound on the whole-network cardinality master, so no
    REPORTED integer may come from it.  ``None`` leaves every earlier run
    unchanged.

    ``sparse_phi`` selects the maxflip flip-forcing cut formulation.  ``True``
    is the sparse cardinality-identity form; ``False`` is the legacy dense form
    that "can let MILP presolve certify a false infeasibility and silently
    under-count the support at biological flux scales" (strategy_runners.py).
    It is exposed here so that failure mode can be run as a LABELLED diagnostic
    rather than met by accident.
    """
    from stoika.analysis.parsimony.reaction_activity.strategy_runners import (
        run_superset_strategy,
    )
    from stoika.solvers.gurobi_interface import GurobiInterface

    strategy = FAMILY_A[method_id]
    cfg = make_solver_config(budget_sec, seed=seed, profile=profile,
                             presolve=presolve)
    kwargs: dict[str, Any] = {}
    if strategy == "maxflip":
        # the historical default is a 600 s per-iteration AND 600 s global wall
        # (strategy_runners.py:2918, :2923), the only wall in this family.  It
        # is set to the phase budget here so the comparison is on one budget,
        # and the substitution is recorded.
        kwargs["maxflip_time_limit_sec"] = budget_sec
        kwargs["maxflip_global_time_limit_sec"] = budget_sec
    if strategy == "per_reaction_scan":
        # one method worker, per the phase's serial-comparison rule
        kwargs["scan_processes"] = 1
        kwargs["scan_per_probe_time_limit_sec"] = min(30.0, budget_sec)
    stale = clear_scan_cache()
    t0 = time.time()
    with (
        SolveTrace(trace_root, method_id) as tr,
        CapturedOutput(trace_root / f"{method_id}.log"),
    ):
        try:
            res = run_superset_strategy(
                tm,
                ctx,
                solver_prototype=GurobiInterface(),
                solver_config=cfg,
                strategy=strategy,
                certified=certified,
                sparse_phi=sparse_phi,
                **({"K": int(k_alternatives)}
                   if k_alternatives is not None else {}),
                **kwargs,
            )
        except Exception as exc:  # noqa: BLE001
            out = EntryResult(
                method_id=method_id,
                case_id=case_id,
                state="error",
                why=f"{type(exc).__name__}: {exc}",
                wall_sec=time.time() - t0,
            )
            out.trace = tr.read()
            return out
    out = _from_certified(res, counted, method_id, case_id, len(counted))
    out.wall_sec = time.time() - t0
    out.trace = tr.read()
    out.native_stats["stale_scan_cache_cleared_before_run"] = stale
    out.native_stats["arm_log"] = str(
        (trace_root / f"{method_id}.log").relative_to(REPO)
    )
    out.native_stats["numerical_profile"] = profile
    out.native_stats["requested_gurobi_params"] = dict(
        cfg.solver_specific_params.get("gurobi", {})
    )
    out.native_stats["requested_time_limit_sec"] = cfg.time_limit_sec
    out.native_stats["certified"] = bool(certified)
    out.native_stats["sparse_phi"] = bool(sparse_phi)
    _stamp_legacy_status_trust(out, trace_root / f"{method_id}.log")
    if strategy == "maxflip":
        out.native_stats["historical_wall_substituted"] = {
            "historical": "600 s per iteration and 600 s global",
            "used": f"{budget_sec} s per iteration and global",
        }
    return out


# ---------------------------------------------------------------------------
# family B: the backbone runners (their own master, no shared context)
# ---------------------------------------------------------------------------
def _reduced_pool_from_summary(summary: Any) -> int | None:
    """
    Recover the post-preprocessing pool size from the free-text summary.

    ``EnumerationPreprocessing: 12 reactions -> 5 need MILP (58.3% reduction)``
    -- the arrow is a unicode right-arrow in the engine's own string.
    """
    if not isinstance(summary, str):
        return None
    import re

    m = re.search(r"(\d+)\s+reactions\s*[\u2192>-]+\s*(\d+)\s+need MILP", summary)
    return int(m.group(2)) if m else None


#: entries whose ``z_star`` field is not taken over the counted universe at
#: all, so no arithmetic on it can yield a support cardinality.
Z_STAR_NOT_OVER_COUNTED_POOL = {
    "backbone.hybrid_lprefix_probe": (
        "strategy_runners.py:1563 sets master_z = probe_result.z_star, and the "
        "probe at :1538 is launched with objective_reaction_ids=unresolved -- "
        "the components the L-prefix left open, not the counted universe.  On "
        "the carbon case it reported z* = 2 over a 2-component sub-pool where "
        "backbone_by_probing reported z* = 11 over all 12."
    ),
}


def _from_backbone(
    res, counted: list[str], method_id: str, case_id: str, n_pool: int
) -> EntryResult:
    C = frozenset(counted)
    pos = frozenset(res.positive_backbone) & C
    flex = frozenset(res.flexible) & C
    neg = frozenset(res.negative_backbone) & C
    unk = frozenset(res.unknown) & C
    k = None
    ev = ""
    extras = dict(res.extras or {})
    reduced = extras.get("preprocessing_pool_size")
    if reduced is None:
        # Only backbone_by_maxflip_enumeration exposes the reduced pool size as
        # a typed field; the hybrids report it ONLY inside a free-text
        # 'preprocessing' summary.  Parse it, because reading z* as a support
        # cardinality without it gave 10 instead of 3 on iJN1462.
        reduced = _reduced_pool_from_summary(extras.get("preprocessing"))
    if res.z_star is None or float(res.z_star) < 0:
        ev = (
            "z* is the -1 SENTINEL: this configuration skipped the master "
            "solve, so k* was never measured (missing, not zero)"
        )
    elif method_id in Z_STAR_NOT_OVER_COUNTED_POOL:
        ev = (
            "k* is NOT derivable from this entry's z*: "
            + Z_STAR_NOT_OVER_COUNTED_POOL[method_id]
        )
    elif reduced is not None and int(reduced) != n_pool:
        ev = (
            f"z* = {res.z_star} was solved over an INTERNALLY REDUCED pool of "
            f"{reduced} of {n_pool} counted components "
            f"(preprocess_for_enumeration collapsed flux-coupled components "
            f"into shared slots).  Minimising the active count over that pool "
            f"minimises the number of coupled GROUPS, not the number of "
            f"components, so |pool| - z* is not a support cardinality and k* "
            f"is reported as not measured."
        )
    else:
        k = int(round(n_pool - float(res.z_star)))
        ev = (
            "z* from this method's own solve_master_z_star over the full "
            "counted pool; k* = |pool| - z*"
        )
    return EntryResult(
        method_id=method_id,
        case_id=case_id,
        state="ran",
        a_minus=pos | flex,
        a_plus=pos | flex | unk,
        obligatory=pos,
        excluded=neg,
        unresolved=unk,
        k_star=k,
        k_star_evidence=ev,
        supports=[],
        family_closed=False,
        union_closed=bool(res.proven_complete) and not unk,
        terminal_state=(
            "proven_complete"
            if res.proven_complete
            else f"incomplete:{res.extras.get('stopping_reason', '?')}"
        ),
        native_stats={
            "z_star": res.z_star,
            "strategy": res.strategy,
            "n_milp_solves": res.n_milp_solves,
            "wall_time_sec": res.wall_time_sec,
            "proven_complete": bool(res.proven_complete),
            "extras": extras,
            "pool_reduced": (reduced is not None and int(reduced) != n_pool),
            "reduced_pool_size": reduced,
            "counted_pool_size": n_pool,
        },
    )


def run_family_b(
    method_id: str,
    tm,
    counted: list[str],
    case_id: str,
    *,
    budget_sec: float,
    trace_root: Path,
    seed: int = 0,
    topology_grouping: bool = False,
    profile: str = "common",
) -> EntryResult:
    """
    Run one family-B entry.

    ``topology_grouping`` defaults to **False**, which is a change from the
    engine default of True.  ``preprocess_for_enumeration`` collapses
    flux-coupled components into one pool slot, after which the master
    minimises the number of coupled GROUPS rather than the number of counted
    COMPONENTS.  On fixture F2 that makes the size-1 support {a} tie with the
    size-2 support {b,c}, and the merged answer {a,b,c} is then not an inner
    bound on the minimum-component family: two of three components are falsely
    established.  Pass ``topology_grouping=True`` to reproduce that as a
    labelled non-matching-family diagnostic.
    """
    from stoika.analysis.parsimony.reaction_activity import strategy_runners as SR
    from stoika.solvers.gurobi_interface import GurobiInterface

    cfg = make_solver_config(budget_sec, seed=seed, profile=profile)
    #: the config this arm actually runs on.  The two concurrent entries build a
    #: second four-thread config and run on THAT; recording ``cfg`` for them
    #: understated the request as one thread on 42 of the 252 arms of the
    #: 2026-09-14 replay, which the arm log contradicted.
    used_cfg = cfg
    common = dict(solver_prototype=GurobiInterface(), activity_witness_epsilon=1e-8)
    if method_id == "backbone.probing.two_pass":
        fn, kw = (
            SR.backbone_by_probing,
            dict(
                solver_config=cfg,
                time_limit_sec=budget_sec,
                per_probe_time_limit_sec=min(30.0, budget_sec),
                worker_count=1,
                min_scan_strategy="two_pass",
                max_threads=1,
                use_topology_preprocessing=topology_grouping,
            ),
        )
    elif method_id == "backbone.probing.proof_first_concurrent":
        cfg4 = make_solver_config(budget_sec, threads=4, seed=seed, profile=profile)
        used_cfg = cfg4
        fn, kw = (
            SR.backbone_by_probing,
            dict(
                solver_config=cfg4,
                time_limit_sec=budget_sec,
                per_probe_time_limit_sec=min(30.0, budget_sec),
                worker_count=1,
                min_scan_strategy="proof_first_concurrent",
                concurrent_mip_count=4,
                max_threads=4,
                proof_phase_time_limit_sec=min(30.0, budget_sec),
                incumbent_phase_time_limit_sec=min(30.0, budget_sec),
                use_topology_preprocessing=topology_grouping,
            ),
        )
    elif method_id == "backbone.maxflip":
        fn, kw = (
            SR.backbone_by_maxflip_enumeration,
            dict(
                master_solver_config=cfg,
                enumeration_solver_config=cfg,
                time_limit_sec=budget_sec,
                global_time_limit_sec=budget_sec,
                max_threads=1,
                concurrent_mip_count=1,
                use_topology_preprocessing=topology_grouping,
            ),
        )
    elif method_id == "backbone.maxflip.concurrent4":
        cfg4 = make_solver_config(budget_sec, threads=4, seed=seed, profile=profile)
        used_cfg = cfg4
        fn, kw = (
            SR.backbone_by_maxflip_enumeration,
            dict(
                master_solver_config=cfg4,
                enumeration_solver_config=cfg4,
                time_limit_sec=budget_sec,
                global_time_limit_sec=budget_sec,
                max_threads=4,
                concurrent_mip_count=4,
                use_topology_preprocessing=topology_grouping,
            ),
        )
    elif method_id == "backbone.hybrid_lprefix_probe":
        fn, kw = (
            SR.backbone_hybrid_lprefix_probe,
            dict(
                enumeration_solver_config=cfg,
                probe_solver_config=cfg,
                L=20,
                probe_time_limit_sec=min(30.0, budget_sec),
                lprefix_per_iteration_time_limit_sec=min(30.0, budget_sec),
                max_threads=1,
                concurrent_mip_count=1,
                use_topology_preprocessing=topology_grouping,
            ),
        )
    elif method_id == "backbone.hybrid_maxflip_probe":
        fn, kw = (
            SR.backbone_hybrid_maxflip_probe,
            dict(
                master_solver_config=cfg,
                enumeration_solver_config=cfg,
                probe_solver_config=cfg,
                maxflip_time_limit_sec=budget_sec,
                maxflip_global_time_limit_sec=budget_sec,
                probe_time_limit_sec=min(30.0, budget_sec),
                probe_min_scan_strategy="two_pass",
                max_threads=1,
                probe_proof_phase_time_limit_sec=min(30.0, budget_sec),
                probe_incumbent_phase_time_limit_sec=min(30.0, budget_sec),
                use_topology_preprocessing=topology_grouping,
            ),
        )
    else:
        raise KeyError(method_id)

    stale = clear_scan_cache()
    t0 = time.time()
    with (
        SolveTrace(trace_root, method_id) as tr,
        CapturedOutput(trace_root / f"{method_id}.log"),
    ):
        try:
            res = fn(tm, list(counted), **common, **kw)
        except Exception as exc:  # noqa: BLE001
            out = EntryResult(
                method_id=method_id,
                case_id=case_id,
                state="error",
                why=f"{type(exc).__name__}: {exc}",
                wall_sec=time.time() - t0,
            )
            out.trace = tr.read()
            return out
    out = _from_backbone(res, counted, method_id, case_id, len(counted))
    out.wall_sec = time.time() - t0
    out.trace = tr.read()
    out.native_stats["stale_scan_cache_cleared_before_run"] = stale
    out.native_stats["arm_log"] = str(
        (trace_root / f"{method_id}.log").relative_to(REPO)
    )
    out.native_stats["topology_grouping"] = topology_grouping
    out.native_stats["numerical_profile"] = profile
    out.native_stats["requested_gurobi_params"] = dict(
        used_cfg.solver_specific_params.get("gurobi", {})
    )
    _stamp_legacy_status_trust(out, trace_root / f"{method_id}.log")
    out.native_stats["requested_time_limit_sec"] = used_cfg.time_limit_sec
    out.native_stats["requested_max_threads"] = kw.get("max_threads")
    out.native_stats["requested_concurrent_mip_count"] = kw.get("concurrent_mip_count")
    out.native_stats["scientific_target"] = (
        "minimum number of coupled GROUPS (NON-MATCHING family)"
        if topology_grouping
        else "minimum number of counted COMPONENTS (the target family)"
    )
    return out


FAMILY_B = (
    "backbone.probing.two_pass",
    "backbone.probing.proof_first_concurrent",
    "backbone.maxflip",
    "backbone.maxflip.concurrent4",
    "backbone.hybrid_lprefix_probe",
    "backbone.hybrid_maxflip_probe",
)

#: entries that cannot be reached on this phase's shared context without a
#: rewrite.  They stay in the registry as unavailable, with the reason.
FAMILY_C_UNAVAILABLE = {
    "foreign.dorfman_group_scan": (
        "reachable only as a flag inside persistent_variable_scan "
        "(use_dorfman_group_testing=True, dorfman_initial_group_size, "
        "dorfman_num_processes), and it needs a SERIALIZED MILP file "
        "(model_filepath -> solver.build_problem_from_file) plus an externally "
        "supplied nu_witness and z*.  Re-checked 2026-09-14: the scan branch of "
        "solve_certified_superset calls persistent_variable_scan with a fixed "
        "argument list that does not include that flag, so reaching it from the "
        "shared context needs an engine signature change, not an adapter.  That "
        "is outside this phase's scope, so the entry stays unavailable with the "
        "reason rather than being removed or reimplemented.  Its per-MILP wall "
        "also lives in an environment variable "
        "(PYTFA_DORFMAN_MILP_TIMELIMIT), not a parameter."
    ),
    "foreign.persistent_variable_backbone_scan": (
        "dead code: the only call site is commented out "
        "(min_network.py:770-781).  It also has no 'undefined' bucket -- "
        "anything unproven is silently labelled 'optional' "
        "(backbone_scan.py:866) -- which is an unsound A_minus under this "
        "phase's evidence rules, independent of whether the code runs."
    ),
}

#: four-core configurations: correctness may be judged, timings may not be
#: ranked against the one-thread serial matrix.
RESOURCE_STRATUM = {
    "backbone.probing.proof_first_concurrent",
    "backbone.maxflip.concurrent4",
}
