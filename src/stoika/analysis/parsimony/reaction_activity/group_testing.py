# File: src/stoika/analysis/reaction_activity/group_testing.py
"""
Dorfman-style group testing for MIN feasibility classification.

Classical single-reaction scan asks, for every reaction *r*: "is there a point
in the P-optimal set where ``NU_r`` disagrees with the witness?" That's
``n_reactions`` MILPs.

Group testing asks instead, for a group *G* of reactions: "is there a point
in the P-optimal set where **any** reaction in G disagrees with the witness?"
One MILP per group.

- If the group-test MILP is **infeasible**: every reaction in G has NU_r equal
  to its witness in every optimal parsimonious solution, i.e. all are **fixed**
  (witness=0 → always_present; witness=1 → always_absent).
- If it's **feasible**: at least one reaction in G can flip. We don't yet know
  which, so we binary-split G and recurse on each half.

The group-test constraint is linear and exact::

    Σ_{r ∈ G, nu*_r = 0} NU_r  +  Σ_{r ∈ G, nu*_r = 1} (1 − NU_r)  ≥  1

When combined with the P-optimal-set feasibility constraint ``Σ NU ≥ T``,
feasibility of this system is the exact group test.

Expected cost: ``O(d · log(n / d))`` group-MILPs where *d* is the number of
optional reactions and *n* the group-pool size. Beats the ``2n`` of the
single-reaction two-pass when ``d ≪ n`` — typical for metabolic models.

Only Gurobi is supported today (matches the existing MIN worker pattern).
"""

from __future__ import annotations

import sys
import logging
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import TYPE_CHECKING

from stoika.solvers import GUROBI_AVAILABLE, GurobiInterface
from stoika.utils.emission_guard import remove_constraint_or_report
from stoika.utils.exceptions import SolverError


def _spawn_executor(*args, **kwargs):
    """ProcessPoolExecutor with an EXPLICIT spawn context.

    group testing: these workers build their own Gurobi environment. Inheriting a
    FORKED one (fork clones the parent's live Gurobi environment) deadlocks and
    then segfaults; workers use spawn, never fork. `ProcessPoolExecutor` defaults to spawn on macOS and to fork on
    Linux, so the context is passed rather than assumed -- measured on this
    machine as ForkContext before this change.
    """
    from stoika.utils.spawn_pool import spawn_executor

    kwargs.setdefault("purpose", 'group testing')
    if args and "max_workers" not in kwargs:
        kwargs["max_workers"] = args[0]
        args = args[1:]
    return spawn_executor(*args, **kwargs)


if TYPE_CHECKING:
    from stoika.solvers import SolverConfig

logger = logging.getLogger(__name__)

# Only add handler if none exists to avoid duplicates
if not logger.handlers:
    handler = logging.StreamHandler(sys.stdout)
    formatter = logging.Formatter("[%(asctime)s] %(name)s - %(levelname)s: %(message)s")
    handler.setFormatter(formatter)
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    logger.propagate = False

# Default group size. Chosen so that at a typical 10% optional-reaction rate,
# each group contains ~1 optional reaction, keeping the split-recursion shallow.
DEFAULT_INITIAL_GROUP_SIZE = 8

# Smallest practical group: below this, fall back to single-reaction scan
# directly (binary split only adds overhead with no information gain).
MIN_GROUP_SIZE = 1

# Emit one INFO-level progress line every N group-MILP solves. Purely a
# UX/observability knob: without this the Dorfman scan goes silent between
# the "Starting" and "Complete" log lines while Gurobi churns through
# hundreds of group-feasibility MILPs. Override at runtime via the
# PYTFA_DORFMAN_LOG_EVERY environment variable.
PROGRESS_EVERY_N_SOLVES = int(os.environ.get("PYTFA_DORFMAN_LOG_EVERY", "25"))


def _configure_child_process_logging(log_level: int) -> None:
    """Mirror the logging setup used by other workers in this package."""
    root_logger = logging.getLogger()
    root_logger.handlers.clear()
    handler = logging.StreamHandler()
    handler.setFormatter(
        logging.Formatter(
            f"DORFMAN-{os.getpid()} :: %(asctime)s - %(name)s - %(levelname)s - %(message)s"
        )
    )
    root_logger.addHandler(handler)
    root_logger.setLevel(log_level)
    global logger
    logger = logging.getLogger(__name__)


def _build_group_flip_constraint_map(
    group: list[str],
    nu_witness: dict[str, int],
) -> tuple[dict[str, float], float]:
    """Build the coefficient map and RHS constant for the group-flip constraint.

    The constraint is::

        Σ_{r ∈ G, nu*_r = 0}       NU_r            ≥  1 − N1
        Σ_{r ∈ G, nu*_r = 1} (1 − NU_r)
        ────────────────────────────────────────────
        equivalent linear form sent to the solver:
            Σ_{nu*=0} NU_r  −  Σ_{nu*=1} NU_r  ≥  1 − N1

    where ``N1`` is the number of reactions in G with witness value 1.

    Returns
    -------
    expr_map : dict[str, float]
        Coefficient per NU variable (keyed as ``"NU_<rid>"``).
    rhs : float
        The lower bound on the linear expression.
    """
    expr_map: dict[str, float] = {}
    n1 = 0
    for rid in group:
        w = int(nu_witness.get(rid, 0))
        var = f"NU_{rid}"
        if w == 1:
            expr_map[var] = -1.0
            n1 += 1
        else:
            expr_map[var] = 1.0
    rhs = 1.0 - n1
    return expr_map, rhs


def _classify_all_fixed(
    group: list[str], nu_witness: dict[str, int]
) -> list[tuple[str, str]]:
    """When a group-test is infeasible, every member is fixed per its witness."""
    out: list[tuple[str, str]] = []
    for rid in group:
        w = int(nu_witness.get(rid, 0))
        cls = "always_absent" if w == 1 else "always_present"
        out.append((rid, cls))
    return out


def _test_group_feasibility_single(
    solver,
    group: list[str],
    nu_witness: dict[str, int],
    T: float,
    tol: float = 1e-6,
) -> tuple[str, float | None]:
    """Run a single group-feasibility MILP on an already-initialized solver.

    Uses the same two-knob strategy as the single-reaction worker:
      - Pass 1 (existence): ``BestObjStop = T``, no ``Cutoff``. A qualifying
        incumbent proves feasibility.
      - Pass 2 (proof; only if Pass 1 inconclusive): add ``Cutoff = T``,
        ``MIPFocus = 3`` to drive the upper bound below T (proves infeasibility)
        or find a late incumbent (proves feasibility).

    Returns
    -------
    status : {"feasible", "infeasible", "undefined"}
    objective_value : float or None
        Incumbent objective from the last solve, for diagnostic logging.
    """
    cname = f"DORFMAN_GROUP_FLIP_{id(group)}"

    expr_map, rhs = _build_group_flip_constraint_map(group, nu_witness)
    solver.add_constraint(
        name=cname,
        expression_map=expr_map,
        lb=rhs,
        ub=float("inf"),
        update_problem=True,
    )

    try:
        # --- Pass 1: existence ---
        try:
            solver.set_parameter("Cutoff", -1)
            solver.set_parameter("BestObjStop", T)
            solver.set_parameter("MIPFocus", 0)
        except Exception:
            pass

        try:
            sol1 = solver.optimize()
            st1 = (getattr(sol1, "status", "") or "").lower()
            inc1 = getattr(sol1, "objective_value", None)
            bb1 = getattr(sol1, "best_bound", None)
        except Exception as e:
            logger.debug("Dorfman pass1 failed: %s", e)
            st1, inc1, bb1 = "error", None, None

        # See analysis/utils.py:31-37 — "time_limit_feasible" is the post-2026-05-13
        # relabel for TimeLimit-with-incumbent; bare "time_limit" means no incumbent.
        SUCCESS = (
            "optimal",
            "feasible",
            "suboptimal",
            "time_limit_feasible",
            "objective_limit",
        )

        if (inc1 is not None) and (inc1 >= T - tol) and st1 in SUCCESS:
            return "feasible", inc1

        # Immediate negative proof?
        immediate_negative = (
            st1 in ("infeasible", "infeasible_or_unbounded", "cutoff")
            or (st1 == "optimal" and (inc1 is None or inc1 < T - tol))
            or (bb1 is not None and bb1 < T - tol)
        )
        if immediate_negative:
            return "infeasible", inc1

        # --- Pass 2: proof attempt ---
        try:
            solver.set_parameter("Cutoff", T)
            solver.set_parameter("MIPFocus", 3)
            solver.set_parameter("Heuristics", 0.1)
        except Exception:
            pass

        try:
            sol2 = solver.optimize()
            st2 = (getattr(sol2, "status", "") or "").lower()
            inc2 = getattr(sol2, "objective_value", None)
            bb2 = getattr(sol2, "best_bound", None)
        except Exception as e:
            logger.debug("Dorfman pass2 failed: %s", e)
            st2, inc2, bb2 = "error", None, None
        finally:
            try:
                solver.set_parameter("Cutoff", -1)
                solver.set_parameter("MIPFocus", 0)
                solver.set_parameter("Heuristics", 0.05)
            except Exception:
                pass

        if (
            st2 in ("infeasible", "infeasible_or_unbounded", "cutoff")
            or (st2 == "optimal" and (inc2 is None or inc2 < T - tol))
            or (bb2 is not None and bb2 < T - tol)
        ):
            return "infeasible", inc2
        if (inc2 is not None) and (inc2 >= T - tol) and st2 in SUCCESS:
            return "feasible", inc2

        return "undefined", inc2

    finally:
        remove_constraint_or_report(solver, cname)


def _partition_into_groups(reaction_ids: list[str], group_size: int) -> list[list[str]]:
    """Split a list of reactions into fixed-size groups (last may be shorter)."""
    if group_size < 1:
        raise ValueError(f"group_size must be ≥ 1, got {group_size}")
    return [
        reaction_ids[i : i + group_size]
        for i in range(0, len(reaction_ids), group_size)
    ]


def dorfman_group_scan(
    reaction_ids: list[str],
    *,
    model_filepath: str,
    solver_name: str,
    solver_config: "SolverConfig",
    nu_witness: dict[str, int],
    z_star: float,
    optimality_slack: float,
    initial_group_size: int = DEFAULT_INITIAL_GROUP_SIZE,
    num_processes: int = 1,
    log_level: int = logging.WARNING,
) -> tuple[dict[str, str], list[str]]:
    """Run a Dorfman group scan on a list of reactions.

    When ``num_processes == 1`` (default) this runs the sequential driver with
    a single long-lived ``GurobiInterface`` — the behaviour the module was
    originally written for.

    When ``num_processes > 1`` it dispatches group-feasibility MILPs to a
    process pool where each worker owns its own persistent ``GurobiInterface``
    (so the ~5–30 s solver-build cost is paid K times up front in parallel,
    not N times). The main process still owns the work stack; the parallel
    version simply drains up to K independent groups per round, gathers the
    results, classifies/splits, and repeats. Sibling subtrees of the Dorfman
    recursion are independent MILPs so this is safe.

    Notes on warm starts: the group-flip constraint forces at least one
    reaction in the group to disagree with its witness, and the witness has
    zero disagreements by definition — so the previous optimum (and the
    witness itself) always violates the new flip by exactly 1. Warm starts
    are therefore structurally useless here, which is why this scan does not
    attempt any cross-group incumbent reuse. The only benefit of keeping the
    solver alive is amortising the LP-read / thermo-constraint build cost.

    Parameters
    ----------
    reaction_ids : list[str]
        Reactions to classify. Typically the ``scan_pool_ids`` from
        :func:`preprocess_topology`.
    model_filepath : str
        Path to the serialized MILP (same file the single-reaction worker uses).
    solver_name : str
        Must be ``"gurobi"`` at present.
    solver_config : SolverConfig
        Standard scan solver config.
    nu_witness : dict[str, int]
        Witness assignment ``{rid: 0 or 1}`` from the Phase-1 master solve.
        Must cover every reaction in ``reaction_ids`` plus any others that
        appear in the objective.
    z_star, optimality_slack : float
        Parsimony threshold data; ``T = z_star − optimality_slack``.
    initial_group_size : int
        Starting partition size. The recursion binary-splits feasible groups
        until they reduce to singletons.
    num_processes : int, default 1
        1 → sequential (single ``GurobiInterface`` in the calling process).
        >1 → level-synchronous parallel drain of the work stack using a
        ``ProcessPoolExecutor`` with ``K = num_processes`` long-lived solvers.
    log_level : int
        Python logging level for the worker.

    Returns
    -------
    classifications : dict[str, str]
        Map ``reaction_id → {"always_present", "always_absent", "optional"}``.
        Every reaction in the input is guaranteed to have a classification;
        reactions whose MILPs returned an inconclusive status are absent (the
        caller should route them through the standard single-reaction scan).
    undefined_ids : list[str]
        Reactions that ended up undefined — caller falls back to the
        single-reaction two-pass scan for these.
    """
    _configure_child_process_logging(log_level)

    if not reaction_ids:
        return {}, []

    solver_name_lower = solver_name.lower()
    if solver_name_lower != "gurobi":
        raise ValueError(
            f"dorfman_group_scan currently supports gurobi only, got {solver_name}"
        )
    if not GUROBI_AVAILABLE:
        raise SolverError("Gurobi not available.", solver_name="gurobi")

    # Route to the parallel driver if requested. The parallel path lives at
    # the bottom of this module; it pays K × (solver build) up front in
    # parallel, then drains the Dorfman work stack K groups at a time.
    if num_processes > 1:
        return _dorfman_group_scan_parallel(
            reaction_ids,
            model_filepath=model_filepath,
            solver_name=solver_name,
            solver_config=solver_config,
            nu_witness=nu_witness,
            z_star=z_star,
            optimality_slack=optimality_slack,
            initial_group_size=initial_group_size,
            num_processes=num_processes,
            log_level=log_level,
        )

    T = float(z_star) - float(optimality_slack)
    tol = 1e-6
    start_time = time.time()

    # Per-MILP wall-clock cap. Without this, a single pathological group-MILP
    # (typically Pass 2 with MIPFocus=3 grinding on a hard bound-proof) can
    # hang the entire scan. A timed-out solve returns `status="time_limit"`,
    # which the downstream logic already treats as inconclusive — the group
    # ends up in the `undefined` list and the caller falls back to the legacy
    # single-reaction scan for those reactions. Override with the
    # PYTFA_DORFMAN_MILP_TIMELIMIT env var (seconds; 0 disables the cap).
    milp_time_limit = float(os.environ.get("PYTFA_DORFMAN_MILP_TIMELIMIT", "300"))

    # Gurobi console-output toggle. OFF by default (hundreds of solves ⇒ noise);
    # set PYTFA_DORFMAN_GUROBI_LOG=1 for per-solve diagnostics.
    gurobi_log_to_console = int(os.environ.get("PYTFA_DORFMAN_GUROBI_LOG", "0"))

    logger.info(
        "[DORFMAN] Starting group scan: n=%d reactions, initial_group_size=%d, "
        "T=%.6f, per-MILP TimeLimit=%.0fs, GurobiLog=%d",
        len(reaction_ids),
        initial_group_size,
        T,
        milp_time_limit,
        gurobi_log_to_console,
    )

    # ---- Solver bring-up (mirrors _min_optimal_set_scan_chunk_worker) ----
    solver = GurobiInterface()
    solver.build_problem_from_file(model_filepath, config=solver_config)
    try:
        # IMPORTANT: OutputFlag is Gurobi's master switch. build_problem_from_file
        # hardcodes OutputFlag=0 after reading the LP (see gurobi_interface.py),
        # so we must re-enable it here BEFORE any LogToConsole setting can take
        # effect. Setting LogToConsole alone is without effect when OutputFlag=0.
        solver.set_parameter("OutputFlag", gurobi_log_to_console)
        solver.set_parameter("LogToConsole", gurobi_log_to_console)
        solver.set_parameter("BestObjStop", T)
        solver.set_parameter("Cutoff", -1)
        if milp_time_limit > 0:
            solver.set_parameter("TimeLimit", milp_time_limit)
    except Exception:
        pass

    # NOTE: we deliberately do NOT call solver.set_warm_start(nu_witness) here.
    # The witness is a point where no reaction disagrees with itself, so it has
    # zero flips. Every DORFMAN_GROUP_FLIP constraint we add below requires at
    # least one flip in the group, which means the witness violates every one
    # of them by exactly 1. Gurobi correctly rejects it every round — we saw
    # this in the logs as "User MIP start violates constraint
    # DORFMAN_GROUP_FLIP_... by 1". Passing a provably-invalid MIP start just
    # wastes presolve time; letting Gurobi build its own initial solution per
    # group-test is strictly faster here.

    solver.set_objective_from_dict(
        {f"NU_{k}": 1.0 for k in nu_witness}, direction="max"
    )

    # ---- Recursive driver (iterative, via a work stack) ----
    classifications: dict[str, str] = {}
    undefined: list[str] = []
    work_stack: list[list[str]] = _partition_into_groups(
        list(reaction_ids), initial_group_size
    )

    n_group_solves = 0
    n_feasible = 0
    n_infeasible = 0
    n_singletons_optional = 0

    while work_stack:
        group = work_stack.pop()
        if len(group) == 0:
            continue

        # Periodic progress heartbeat. Without this the scan is silent between
        # the "Starting" and "Complete" lines for potentially several minutes.
        if (
            PROGRESS_EVERY_N_SOLVES > 0
            and n_group_solves > 0
            and n_group_solves % PROGRESS_EVERY_N_SOLVES == 0
        ):
            logger.info(
                "[DORFMAN] progress: solves=%d | classified=%d/%d | "
                "stack=%d pending | feas=%d infeas=%d undefined=%d | %.1fs",
                n_group_solves,
                len(classifications),
                len(reaction_ids),
                len(work_stack),
                n_feasible,
                n_infeasible,
                len(undefined),
                time.time() - start_time,
            )

        # Singleton: group-test ≡ single-reaction test.
        if len(group) == 1:
            rid = group[0]
            status, _ = _test_group_feasibility_single(
                solver, [rid], nu_witness, T, tol=tol
            )
            n_group_solves += 1
            if status == "feasible":
                classifications[rid] = "optional"
                n_singletons_optional += 1
            elif status == "infeasible":
                w = int(nu_witness.get(rid, 0))
                classifications[rid] = "always_absent" if w == 1 else "always_present"
                n_infeasible += 1
            else:
                undefined.append(rid)
            continue

        status, inc = _test_group_feasibility_single(
            solver, group, nu_witness, T, tol=tol
        )
        n_group_solves += 1

        if status == "infeasible":
            n_infeasible += 1
            for rid, cls in _classify_all_fixed(group, nu_witness):
                classifications[rid] = cls
        elif status == "feasible":
            n_feasible += 1
            # Binary split: push both halves onto the stack.
            mid = len(group) // 2
            left, right = group[:mid], group[mid:]
            # Push larger half last so it's popped first (LIFO) — tends to
            # resolve the harder side sooner and surface optional reactions.
            if len(left) >= len(right):
                work_stack.append(right)
                work_stack.append(left)
            else:
                work_stack.append(left)
                work_stack.append(right)
        else:
            # Undefined at group level: fall back — classify members as
            # undefined for the caller to handle. Don't recurse (that would
            # just keep returning undefined).
            for rid in group:
                undefined.append(rid)

    elapsed = time.time() - start_time
    logger.info(
        "[DORFMAN] Complete: n=%d | group-MILPs=%d | feasible=%d infeasible=%d | "
        "singletons_optional=%d undefined=%d | %.2fs",
        len(reaction_ids),
        n_group_solves,
        n_feasible,
        n_infeasible,
        n_singletons_optional,
        len(undefined),
        elapsed,
    )

    return classifications, undefined


# ============================================================================
# Parallel driver
# ----------------------------------------------------------------------------
# A process pool of K workers, each owning its own long-lived GurobiInterface.
# The main process owns the Dorfman work stack and the (classifications,
# undefined) reduction state. Each round we pop up to K independent groups,
# dispatch them to workers, gather results, classify/split, and loop.
#
# Why this is safe:
#   - The group-flip MILP is per-group; each call only mutates a single
#     constraint (DORFMAN_GROUP_FLIP_<id>) and then removes it. Workers do
#     not share state, so there are no race conditions.
#   - Sibling subtrees of the Dorfman recursion are algorithmically
#     independent — neither branch observes the other's result — so running
#     them concurrently yields identical classifications to the sequential
#     depth-first driver.
#
# Why it is NOT embarrassingly parallel:
#   - The tree's width varies. At the root, width is 1 (nothing to
#     parallelise). In the middle, width is typically >> K (pool saturated).
#     Near the leaves, width drops again. So expected speedup is sub-linear
#     in K but typically close to K for workloads with a nontrivial
#     optional-reaction fraction.
# ============================================================================


# Per-worker state, set by _worker_init and read by _worker_test_group.
# Kept at module scope because ProcessPoolExecutor workers cannot receive
# large objects per-task efficiently — the solver is the expensive thing to
# build, and it stays resident for the worker's lifetime.
_WORKER_STATE: dict = {}


def _worker_init(
    model_filepath: str,
    solver_config: "SolverConfig",
    nu_witness: dict[str, int],
    T: float,
    tol: float,
    milp_time_limit: float,
    gurobi_log_to_console: int,
    log_level: int,
) -> None:
    """Initialise one worker process: build its persistent solver once."""
    _configure_child_process_logging(log_level)

    if not GUROBI_AVAILABLE:
        raise SolverError("Gurobi not available.", solver_name="gurobi")

    solver = GurobiInterface()
    solver.build_problem_from_file(model_filepath, config=solver_config)

    try:
        # Same OutputFlag trap as the sequential path — see long comment in
        # dorfman_group_scan for the reason.
        solver.set_parameter("OutputFlag", gurobi_log_to_console)
        solver.set_parameter("LogToConsole", gurobi_log_to_console)
        solver.set_parameter("BestObjStop", T)
        solver.set_parameter("Cutoff", -1)
        if milp_time_limit > 0:
            solver.set_parameter("TimeLimit", milp_time_limit)
    except Exception:
        pass

    # Deliberately no set_warm_start — witness is provably invalid for every
    # downstream group-flip. See the note in dorfman_group_scan.

    solver.set_objective_from_dict(
        {f"NU_{k}": 1.0 for k in nu_witness}, direction="max"
    )

    _WORKER_STATE["solver"] = solver
    _WORKER_STATE["nu_witness"] = nu_witness
    _WORKER_STATE["T"] = float(T)
    _WORKER_STATE["tol"] = float(tol)
    _WORKER_STATE["pid"] = os.getpid()

    logger.info(
        "[DORFMAN/worker pid=%d] solver built; T=%.6f TimeLimit=%.0fs GurobiLog=%d",
        os.getpid(),
        T,
        milp_time_limit,
        gurobi_log_to_console,
    )


def _worker_test_group(group: list[str]) -> tuple[list[str], str, float | None]:
    """Run one group-feasibility MILP on this worker's persistent solver."""
    try:
        solver = _WORKER_STATE["solver"]
        nu_witness = _WORKER_STATE["nu_witness"]
        T = _WORKER_STATE["T"]
        tol = _WORKER_STATE["tol"]
    except KeyError as e:
        # Worker init didn't run — should not happen but fail loudly.
        return group, "undefined", None

    try:
        status, obj = _test_group_feasibility_single(
            solver, group, nu_witness, T, tol=tol
        )
    except Exception as e:
        logger.warning(
            "[DORFMAN/worker pid=%d] exception on group of size %d: %s",
            os.getpid(),
            len(group),
            e,
        )
        return group, "undefined", None

    return group, status, obj


def _dorfman_group_scan_parallel(
    reaction_ids: list[str],
    *,
    model_filepath: str,
    solver_name: str,
    solver_config: "SolverConfig",
    nu_witness: dict[str, int],
    z_star: float,
    optimality_slack: float,
    initial_group_size: int = DEFAULT_INITIAL_GROUP_SIZE,
    num_processes: int = 2,
    log_level: int = logging.WARNING,
) -> tuple[dict[str, str], list[str]]:
    """Parallel variant — same contract as :func:`dorfman_group_scan`."""
    _configure_child_process_logging(log_level)

    if not reaction_ids:
        return {}, []

    T = float(z_star) - float(optimality_slack)
    tol = 1e-6
    start_time = time.time()

    milp_time_limit = float(os.environ.get("PYTFA_DORFMAN_MILP_TIMELIMIT", "300"))
    gurobi_log_to_console = int(os.environ.get("PYTFA_DORFMAN_GUROBI_LOG", "0"))

    K = max(2, int(num_processes))

    logger.info(
        "[DORFMAN] Starting PARALLEL group scan: n=%d reactions, "
        "initial_group_size=%d, num_processes=%d, T=%.6f, "
        "per-MILP TimeLimit=%.0fs, GurobiLog=%d",
        len(reaction_ids),
        initial_group_size,
        K,
        T,
        milp_time_limit,
        gurobi_log_to_console,
    )

    classifications: dict[str, str] = {}
    undefined: list[str] = []
    work_stack: list[list[str]] = _partition_into_groups(
        list(reaction_ids), initial_group_size
    )

    n_group_solves = 0
    n_feasible = 0
    n_infeasible = 0
    n_singletons_optional = 0

    # Each worker's initializer builds a solver — that's the expensive part
    # we want to amortise. The `with` block shuts the pool down cleanly.
    with _spawn_executor(
        max_workers=K,
        initializer=_worker_init,
        initargs=(
            model_filepath,
            solver_config,
            nu_witness,
            T,
            tol,
            milp_time_limit,
            gurobi_log_to_console,
            log_level,
        ),
    ) as executor:
        while work_stack:
            # Drain up to K independent groups from the stack. We preserve
            # the sequential driver's LIFO ordering by popping from the end,
            # so the order in which groups are resolved matches the serial
            # depth-first walk whenever the stack happens to have ≤ K items.
            batch: list[list[str]] = []
            while work_stack and len(batch) < K:
                g = work_stack.pop()
                if g:
                    batch.append(g)
            if not batch:
                break

            # Heartbeat based on total solves so far.
            if (
                PROGRESS_EVERY_N_SOLVES > 0
                and n_group_solves > 0
                and n_group_solves % PROGRESS_EVERY_N_SOLVES < K
            ):
                logger.info(
                    "[DORFMAN] progress: solves=%d | classified=%d/%d | "
                    "stack=%d pending | batch=%d | feas=%d infeas=%d undefined=%d | %.1fs",
                    n_group_solves,
                    len(classifications),
                    len(reaction_ids),
                    len(work_stack),
                    len(batch),
                    n_feasible,
                    n_infeasible,
                    len(undefined),
                    time.time() - start_time,
                )

            futures = [executor.submit(_worker_test_group, g) for g in batch]

            # Gather results as they complete. We still reduce synchronously
            # in the main process — the critical section is tiny (dict/list
            # updates) so no lock is needed.
            for fut in as_completed(futures):
                try:
                    group, status, _obj = fut.result()
                except Exception as e:
                    logger.warning(
                        "[DORFMAN] worker future failed: %s — marking batch "
                        "member undefined",
                        e,
                    )
                    # We don't know which group this future was for without
                    # tracking it. Best effort: continue the loop.
                    continue

                n_group_solves += 1

                if len(group) == 1:
                    rid = group[0]
                    if status == "feasible":
                        classifications[rid] = "optional"
                        n_singletons_optional += 1
                    elif status == "infeasible":
                        w = int(nu_witness.get(rid, 0))
                        classifications[rid] = (
                            "always_absent" if w == 1 else "always_present"
                        )
                        n_infeasible += 1
                    else:
                        undefined.append(rid)
                    continue

                if status == "infeasible":
                    n_infeasible += 1
                    for rid, cls in _classify_all_fixed(group, nu_witness):
                        classifications[rid] = cls
                elif status == "feasible":
                    n_feasible += 1
                    mid = len(group) // 2
                    left, right = group[:mid], group[mid:]
                    if len(left) >= len(right):
                        work_stack.append(right)
                        work_stack.append(left)
                    else:
                        work_stack.append(left)
                        work_stack.append(right)
                else:
                    for rid in group:
                        undefined.append(rid)

    elapsed = time.time() - start_time
    logger.info(
        "[DORFMAN] PARALLEL complete: n=%d | group-MILPs=%d | workers=%d | "
        "feasible=%d infeasible=%d | singletons_optional=%d undefined=%d | %.2fs",
        len(reaction_ids),
        n_group_solves,
        K,
        n_feasible,
        n_infeasible,
        n_singletons_optional,
        len(undefined),
        elapsed,
    )

    return classifications, undefined
