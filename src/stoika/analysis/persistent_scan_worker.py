# File: src/stoika/analysis/persistent_scan_worker.py
"""
Worker function for parallel backbone / persistent activity analysis.

This worker loads a single model per process chunk and, for each reaction in the
chunk, runs two tiny MILPs:
  - MAX of the requested binary variable (NU_/FU_/BU_)
  - MIN of the requested binary variable

It optionally nudges Gurobi with BestObjStop to return as soon as we establish
"can be 1?" (MAX > 0.5) or "can be 0?" (MIN <= ~0). All original constraints
(including your flux-activity coupling) remain enforced by the solver.
"""

from __future__ import annotations

import json
import logging
import os
import sys
import time
from typing import TYPE_CHECKING, Any

from stoika.solvers import (
    CPLEX_AVAILABLE,
    GUROBI_AVAILABLE,
    CplexInterface,
    GurobiInterface,
)
from stoika.utils.emission_guard import (
    remove_constraint_or_report,
    report_emission_failure,
)
from stoika.utils.exceptions import SolverError
from stoika.utils.numerics import ACTIVITY_WITNESS_EPSILON

if TYPE_CHECKING:
    from stoika.solvers import SolverConfig

logger = logging.getLogger(__name__)


# ===========================================================================
# A pruned or stopped solve is not a proof of absence.  (CENSUS, 2026-09-14)
# ===========================================================================
#
# The probe asks "can Sum NU still reach T with NU_r pinned against the
# witness?".  A negative answer is written as ``always_absent`` /
# ``always_present``, which is an exclusion certificate.  Before this guard the
# raw string ``"cutoff"`` was accepted as that certificate.  It is not one:
# Gurobi's CUTOFF says only that no solution better than the configured cutoff
# was found (gurobipy 12.0.3 ``_paramdetails.py``: "Indicates that you aren't
# interested in solutions whose objective values are worse than the specified
# value ... Otherwise, it will terminate with a CUTOFF status").
#
# On the two_pass branch the proof pass set ``Cutoff = T`` while the acceptance
# test is ``incumbent >= T - tol``.  Every sibling branch in this file uses
# ``Cutoff = T - 0.5`` for exactly this reason -- the objective is an integer
# count, so a half-unit buffer keeps every acceptable witness -- and two_pass
# was the one that did not.  A witness landing in [T - tol, T) was therefore
# pruned by the cutoff and would have been accepted by the classifier.
#
# Measured consequence before the guard: on the iJN1462 carbon case the number
# of CUTOFF probes equalled the number of falsely excluded components at 8 of 8
# seeds, and three of those eight seeds produced an unsound outer bound -- once
# excluding D-glucose itself.
#
# The guard does two things and nothing else:
#   1. a negative classification must rest on a real certificate -- accepted
#      infeasibility, a valid bound below the threshold, or a proved optimum
#      below it;
#   2. otherwise the SAME query is re-posed once with the objective cutoff
#      removed, and the verdict is taken from that clean solve.  If the clean
#      solve is itself inconclusive the component is returned ``undefined``,
#      never excluded.
#
# The raw status is always logged as observed and is never rewritten.
# ``STOIKA_TRUST_PRUNED_STATUS=1`` restores the pre-2026-09-14 behaviour so
# that the defect can still be reproduced as a labelled diagnostic.

#: Statuses that stop or prune a search without deciding the question.
PRUNED_OR_STOPPED_STATUSES = frozenset({
    "cutoff", "infeasible_or_unbounded", "time_limit", "node_limit",
    "solution_limit", "iteration_limit", "work_limit", "interrupted",
    "numeric_error", "error", "loaded", "suboptimal",
})

#: Gurobi's documented "no cutoff" for a MAXIMISE objective.  NOT ``-1``:
#: ``-1`` is a literal objective bound that is inert here only because
#: ``Sum NU >= 0``, and is actively harmful on a minimisation.  See
#: ``_paramdetails.py``: default "Infinity for minimization, -Infinity for
#: maximization".
NO_CUTOFF_MAXIMISE = -1e100

TRUST_PRUNED_STATUS_ENV = "STOIKA_TRUST_PRUNED_STATUS"

#: Every uncertified acceptance granted by the legacy flag, in this process.
#: Non-empty means at least one classification here rests on a status string
#: rather than on a certificate, and the run is a labelled diagnostic.
_LEGACY_ACCEPTANCES: list[str] = []

#: Opt-in probe-state dump.  Set to a directory and every probe records, right
#: before its ``optimize()``, which rows the persistent model is carrying and
#: which parameters are in force; an infeasible or pruned result additionally
#: writes Gurobi's irreducible infeasible subsystem.  Unset -- the default --
#: every hook below returns immediately and touches nothing.
#:
#: This exists because the per-probe model is MUTATED IN PLACE: each probe adds
#: a ``FIX_NU_<rid>`` pin and one or two witness rows to a model that has
#: already served every earlier probe in the same chunk, and removes them again
#: afterwards.  Whether that bookkeeping is exact is not observable from the
#: result files, and the census carbon case runs all twelve probes through ONE
#: worker in a seed-dependent order.
SCAN_STATE_DUMP_ENV = "STOIKA_SCAN_STATE_DUMP"

#: Parameters read back before each probe solve.  A persistent model carries
#: parameter state between probes just as it carries rows.
_DUMPED_PARAMETERS = (
    "Cutoff", "BestObjStop", "MIPFocus", "Heuristics", "Presolve",
    "NumericFocus", "ScaleFlag", "Symmetry", "Cuts", "IntegralityFocus",
    "TimeLimit", "Threads", "Seed", "MIPGap", "MIPGapAbs", "IntFeasTol",
    "FeasibilityTol", "OptimalityTol", "ConcurrentMIP",
)

#: Row-name prefixes that a probe adds and must remove again.
_PROBE_ROW_PREFIXES = ("FIX_NU_", "F_WIT_", "R_WIT_", "FU_PIN0_", "BU_PIN0_")


def state_dump_dir():
    """The directory to dump probe state into, or ``None`` when disabled."""
    raw = os.environ.get(SCAN_STATE_DUMP_ENV, "").strip()
    if not raw:
        return None
    import pathlib

    d = pathlib.Path(raw)
    try:
        d.mkdir(parents=True, exist_ok=True)
    except OSError:
        return None
    return d


def dump_probe_state(solver, *, label, pid, rid, phase, **extra) -> None:
    """One JSONL line describing the model the worker is about to solve.

    Does nothing unless ``STOIKA_SCAN_STATE_DUMP`` names a directory.
    """
    d = state_dump_dir()
    if d is None:
        return
    rec = {"label": label, "pid": pid, "rid": rid, "phase": phase,
           "t_unix": time.time(), **extra}
    try:
        m = solver._solver_problem  # noqa: SLF001 - diagnostic, gurobi-only
        m.update()
        rec["n_constrs"] = int(m.NumConstrs)
        rec["n_vars"] = int(m.NumVars)
        rec["n_bin_vars"] = int(m.NumBinVars)
        probe_rows = [c.ConstrName for c in m.getConstrs()
                      if c.ConstrName.startswith(_PROBE_ROW_PREFIXES)]
        rec["probe_rows"] = sorted(probe_rows)
        rec["n_probe_rows"] = len(probe_rows)
        # a row naming a reaction OTHER than the one being probed is a leak
        rec["foreign_probe_rows"] = sorted(
            r for r in probe_rows if rid and not r.endswith(rid))
    except Exception as exc:  # noqa: BLE001 - a diagnostic must never fail a run
        rec["model_read_error"] = f"{type(exc).__name__}: {exc}"
    params = {}
    for name in _DUMPED_PARAMETERS:
        try:
            params[name] = solver.get_parameter(name)
        except Exception:  # noqa: BLE001
            params[name] = None
    rec["parameters"] = params
    try:
        with (d / f"probe_state_{pid}.jsonl").open("a") as fh:
            fh.write(json.dumps(rec, default=str) + "\n")
    except OSError:
        pass


def dump_infeasibility_certificate(solver, *, label, pid, rid, phase) -> None:
    """Write Gurobi's IIS for a model the worker has just called infeasible.

    The IIS names the irreducible set of rows and bounds responsible, which is
    the difference between "the worker says infeasible" and knowing WHY.  It is
    not an ``optimize()`` call and leaves no per-solve trace record, so a caller
    that budgets native work must reserve for it explicitly.

    Does nothing unless ``STOIKA_SCAN_STATE_DUMP`` names a directory.
    """
    d = state_dump_dir()
    if d is None:
        return
    try:
        m = solver._solver_problem  # noqa: SLF001 - diagnostic, gurobi-only
        m.computeIIS()
        path = d / f"iis_{label}_{rid}_{phase}_{pid}.ilp"
        m.write(str(path))
        rows = [c.ConstrName for c in m.getConstrs() if c.IISConstr]
        lbs = [v.VarName for v in m.getVars() if v.IISLB]
        ubs = [v.VarName for v in m.getVars() if v.IISUB]
        payload = {"label": label, "pid": pid, "rid": rid, "phase": phase,
                   "iis_file": str(path), "n_iis_constrs": len(rows),
                   "iis_constrs": sorted(rows)[:400],
                   "iis_var_lower_bounds": sorted(lbs)[:400],
                   "iis_var_upper_bounds": sorted(ubs)[:400]}
        with (d / f"iis_{pid}.jsonl").open("a") as fh:
            fh.write(json.dumps(payload, default=str) + "\n")
        logger.info("[IIS] %s-WORKER-%d %s (%s): %d rows, %d lower and %d upper "
                    "variable bounds -> %s", label, pid, rid, phase, len(rows),
                    len(lbs), len(ubs), path)
    except Exception as exc:  # noqa: BLE001 - a diagnostic must never fail a run
        logger.info("[IIS] %s-WORKER-%d %s (%s): could not compute (%s)",
                    label, pid, rid, phase, exc)


#: The parameter state a confirmation solve runs under.  "Clean" means more
#: than removing the cutoff: the probe model is solved with Presolve = 2,
#: Symmetry = 2, aggressive cut generation and a tuned MIPFocus/Heuristics, all
#: chosen to find an incumbent FAST.  Those are discovery settings, and an
#: infeasibility reported under them is not an accepted infeasibility for the
#: purpose of excluding a component.  Measured 2026-09-14 on the iJN1462 carbon
#: case: the probe that pins EX_2dhglcn_e active is OPTIMAL at the target when
#: the same problem is rebuilt cleanly, and INFEASIBLE under the discovery
#: profile.  -1 is Gurobi's "automatic" setting for these three.
_CLEAN_PROOF_PROFILE = {
    "Presolve": 0,
    "Symmetry": -1,
    "Cuts": -1,
    "ScaleFlag": -1,
    "MIPFocus": 0,
    "Heuristics": 0.05,
}


def trust_pruned_status() -> bool:
    """True when the caller has explicitly asked for the legacy behaviour."""
    return os.environ.get(TRUST_PRUNED_STATUS_ENV, "").strip().lower() in (
        "1", "true", "yes", "on")


def absence_status_certifies(status) -> bool:
    """Does this status ALONE certify that the query has no solution?

    Only an accepted infeasibility does.  ``CUTOFF`` says a pruning bound was
    not beaten; ``INF_OR_UNBD`` is ambiguous by construction; every limit or
    interruption says only that the search stopped.  A site that needs one of
    those to decide must obtain its own evidence -- a valid bound, or a clean
    re-solve -- rather than reading the string.

    ``STOIKA_TRUST_PRUNED_STATUS=1`` restores the pre-2026-09-14 reading so
    the defect stays reproducible as a labelled diagnostic.
    """
    st = (status or "").lower()
    if st == "infeasible":
        return True
    if st in ("infeasible_or_unbounded", "cutoff") and trust_pruned_status():
        # Measured 2026-09-14: the eight-seed sweep produced false exclusions
        # under the legacy flag and logged NOTHING, because the legacy reading
        # is granted HERE -- at twelve literal sites that decide and move on --
        # while only `negative_verdict` was logging.  A result that cannot be
        # told apart from a sound one afterwards is exactly what the flag must
        # never produce, so every grant is now announced and counted.
        _LEGACY_ACCEPTANCES.append(st)
        logger.warning(
            "[PRUNED-STATUS-LEGACY] status=%s accepted as an absence proof "
            "WITHOUT a certificate because %s is set. This result is a "
            "labelled diagnostic and is NOT publication-eligible. "
            "(%d such acceptances in this process so far.)",
            st, TRUST_PRUNED_STATUS_ENV, len(_LEGACY_ACCEPTANCES))
        return True
    return False


def legacy_acceptance_count() -> int:
    """How many absences this process accepted on a pruned status alone.

    Non-zero means some classification in this process rests on a status
    string rather than a certificate.  Callers that publish must refuse such a
    result; ``run_family_a`` / ``run_family_b`` stamp it into the arm record and
    the pilot's ``judge`` marks the arm invalid.
    """
    return len(_LEGACY_ACCEPTANCES)


def negative_is_proven(status, incumbent, best_bound, T, tol):
    """Does THIS result, on its own, certify that the threshold is unreachable?

    Returns ``(proven, evidence)``.  ``evidence`` names the certificate or the
    reason there is none, and is recorded either way.
    """
    st = (status or "").lower()
    if best_bound is not None and best_bound < T - tol:
        return True, f"valid_bound {best_bound:.9g} < T-tol {T - tol:.9g}"
    if st == "infeasible":
        return True, "accepted_infeasible"
    if st == "optimal" and (incumbent is None or incumbent < T - tol):
        inc_s = "none" if incumbent is None else f"{incumbent:.9g}"
        return True, f"proved_optimal, best incumbent {inc_s} < T-tol"
    return False, f"no certificate (status={st or 'unknown'})"


def negative_verdict(
    solver,
    *,
    status,
    incumbent,
    best_bound,
    T,
    tol,
    time_limit,
    get_bound,
    label="scan",
    pid=0,
    rid="",
    success_statuses=(),
):
    """``'negative'`` | ``'positive'`` | ``'undefined'`` for one probe.

    ``'negative'`` is returned only on a real certificate.  A pruned or stopped
    status triggers one clean re-solve with the objective cutoff removed; the
    verdict then comes from that solve, and an inconclusive re-solve yields
    ``'undefined'``.
    """
    st = (status or "").lower()
    proven, evidence = negative_is_proven(st, incumbent, best_bound, T, tol)
    if proven:
        return "negative"
    if trust_pruned_status():
        # legacy, kept only so the defect is reproducible as a diagnostic
        if st in ("infeasible", "infeasible_or_unbounded", "cutoff"):
            logger.info("[PRUNED-STATUS-LEGACY] %s-WORKER-%d %s: status=%s "
                        "accepted as absence without a certificate",
                        label, pid, rid, st)
            return "negative"
        return "undefined"
    if st not in PRUNED_OR_STOPPED_STATUSES:
        return "undefined"

    # -- one clean re-solve of the SAME query -------------------------------
    #
    # "Clean" means more than removing the cutoff.  The probe model is solved
    # with Presolve = 2 (set at worker init), and an infeasibility produced
    # under aggressive presolve is not an accepted infeasibility for this
    # purpose -- this repository has measured Presolve = 2 returning a wrong
    # optimum with a matching bound on a structurally similar cardinality
    # master.  The confirmation therefore also drops presolve to 0.  Every
    # other qualified tolerance and the time budget are preserved.
    _saved = {}
    try:
        for _name in ("Cutoff", *_CLEAN_PROOF_PROFILE):
            try:
                _saved[_name] = solver.get_parameter(_name)
            except Exception:
                _saved[_name] = None
        solver.set_parameter("Cutoff", NO_CUTOFF_MAXIMISE)
        for _name, _val in _CLEAN_PROOF_PROFILE.items():
            try:
                solver.set_parameter(_name, _val)
            except Exception:
                pass
        if time_limit is not None:
            solver.set_parameter("TimeLimit", float(time_limit))
        dump_probe_state(solver, label=label, pid=pid, rid=rid,
                         phase="clean_resolve_before", first_status=st,
                         first_evidence=evidence, T=T, tol=tol)
        sol = solver.optimize()
        st2 = (getattr(sol, "status", "") or "").lower()
        inc2 = getattr(sol, "objective_value", None)
        bb2 = get_bound(solver, sol) if get_bound is not None else None
        dump_probe_state(solver, label=label, pid=pid, rid=rid,
                         phase="clean_resolve_after", status=st2,
                         incumbent=inc2, best_bound=bb2, T=T, tol=tol)
        if st2 == "infeasible":
            # the decisive record: WHICH rows and bounds are irreducibly
            # inconsistent.  Only ever runs with the dump enabled.
            dump_infeasibility_certificate(solver, label=label, pid=pid,
                                           rid=rid, phase="clean_resolve")
    except Exception as exc:  # noqa: BLE001 - an unresolved probe, not a crash
        logger.info("[CUTOFF-RECHECK] %s-WORKER-%d %s: re-solve raised %s; "
                    "returning undefined", label, pid, rid, exc)
        return "undefined"
    finally:
        for _name, _val in _saved.items():
            if _val is None or _name == "Cutoff":
                continue
            try:
                solver.set_parameter(_name, _val)
            except Exception:
                pass
        try:
            solver.set_parameter("Cutoff", NO_CUTOFF_MAXIMISE)
        except Exception:
            pass

    if (inc2 is not None) and (inc2 >= T - tol) and (
            not success_statuses or st2 in success_statuses):
        logger.info("[CUTOFF-RECHECK] %s-WORKER-%d %s: first status=%s was NOT "
                    "an absence proof; clean re-solve found a qualifying "
                    "witness (obj=%.9g >= T-tol=%.9g). FALSE EXCLUSION "
                    "PREVENTED.", label, pid, rid, st, inc2, T - tol)
        return "positive"
    proven2, ev2 = negative_is_proven(st2, inc2, bb2, T, tol)
    logger.info("[CUTOFF-RECHECK] %s-WORKER-%d %s: first status=%s (%s); clean "
                "re-solve status=%s -> %s (%s)", label, pid, rid, st, evidence,
                st2, "negative" if proven2 else "undefined", ev2)
    return "negative" if proven2 else "undefined"

# Only add handler if none exists to avoid duplicates
if not logger.handlers:
    handler = logging.StreamHandler(sys.stdout)
    formatter = logging.Formatter("[%(asctime)s] %(name)s - %(levelname)s: %(message)s")
    handler.setFormatter(formatter)
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    # Prevent propagation to parent to avoid NullHandler interference
    logger.propagate = False


# Default ε for activity-witness Big-M constraints.
#
# This used to be an independent literal, which meant "active reaction" was
# defined twice — 1e-8 here and in ``alternative_states``, against a literal
# 1e-6 in ``mt_lumper.superset_scan`` — and which definition applied depended
# on which scan you happened to run. It is now the one constant in
# ``utils.numerics``; see there for the measurement behind its value and for
# the coupling rule ``IntFeasTol · M_j ≤ ε`` it has to satisfy.
#
# Note this module's per-probe witness (``_add_per_probe_activity_witness``)
# is called WITHOUT an ε argument at both of its call sites, so it takes this
# default regardless of any ``activity_witness_epsilon`` the caller threaded
# into the scan. Restricting the witness to the per-reaction probe scope does
# not change the leak either: the leak is a property of each coupling row, not
# of how many rows carry a witness.
DEFAULT_ACTIVITY_WITNESS_EPSILON = ACTIVITY_WITNESS_EPSILON


#: Emission failures are reported once per direction per process. The failure
#: below is a signature mismatch, so it recurs on every reaction of every probe
#: — logging it per call would produce one line per probe and be ignored, which
#: is how a bare ``except Exception: pass`` hid it for as long as it did.
_WITNESS_EMISSION_WARNED: set[str] = set()


def _warn_witness_emission_failed(direction: str, rid: str, exc: Exception) -> None:
    """Report at ERROR that a per-probe witness row could not be added.

    Behaviour is unchanged — the row is still not emitted — but the failure is
    no longer silent. If this fires, the scan is classifying reactions with NO
    activity witness: a use-binary can read 1 at zero flux cost, and the probe
    that asks "can this reaction be forced active?" is answered yes for free.
    That is a wrong answer, not a degraded one, so it is ERROR rather than
    WARNING — a WARNING is what a caller filters out of a scan log.

    It also goes through ``utils.emission_guard`` so that
    ``emission_failure_summary()`` sees it alongside every other emission
    failure in the process, rather than being counted in a set only this module
    knows about.
    """
    report_emission_failure(
        "add_constraint",
        f"{'F' if direction == 'F' else 'R'}_WIT_{rid}",
        exc,
        context=(
            f"per-probe activity witness, {direction} direction. The witness is "
            f"absent for every reaction in this process, so use-binaries are "
            f"unconstrained by flux and the scan's active/inactive "
            f"classification is not being enforced. See the docstring of "
            f"_add_per_probe_activity_witness."
        ),
        log=logger,
    )
    _WITNESS_EMISSION_WARNED.add(direction)


def _add_per_probe_activity_witness(
    solver_obj,
    rid: str,
    eps: float = DEFAULT_ACTIVITY_WITNESS_EPSILON,
) -> list[str]:
    """
    Add the activity-witness Big-M constraints for ONE reaction `rid`.

    Forward witness:  F_<rid> − ε · FU_<rid> ≥ 0     (FU=1 ⇒ v_f ≥ ε)
    Reverse witness:  R_<rid> − ε · BU_<rid> ≥ 0     (BU=1 ⇒ v_r ≥ ε)

    Each constraint is skipped when the corresponding variable's own
    upper bound is ≤ ε.

    THIS FUNCTION EMITTED NOTHING, FOR ANY REACTION, ON ANY MODEL, from its
    introduction in ``55443c88`` until it was repaired on 2026-08-09.
    ``GurobiInterface.add_constraint`` takes ``ub`` as a REQUIRED argument; both
    calls omitted it, so every call raised ``TypeError`` before reaching
    ``names.append``, and the bare ``except Exception: pass`` around each one
    swallowed it. So the per-probe witness layer — the layer the master MILP
    delegated to when the global witness was removed — was inert, and every MiN
    probe classification made through this module before that date was made with
    NO witness at any ε. Any scan artefact predating 2026-08-09 carries that.

    THREE DEFECTS. Two are repaired here; the third is arithmetic that this
    function cannot fix, and conflating them is how the first two survived.

    1. **The signature mismatch** — total, and independent of ε. Fixed: both
       calls now pass ``ub=float("inf")``, the one-sided row the witness means.
    2. **The skip-without-pin.** When the matching bound is ≤ ε the old code
       skipped the witness row and left the use variable free. A previous note
       claimed that was safe "when ``v_ub`` is EXACTLY 0, because FU=1 is
       already infeasible from the variable's own bound". That is FALSE:
       ``ProblemBuilder._emit_flux_use_coupling`` skips the ``V_FU_COUPLING``
       row entirely when ``forward_ub == 0``, so at that point nothing ties FU
       to F at all. Use variables with no forcing row of any kind (no flux/use
       coupling, no ``TD_FEAS``): 18 on e_coli_core and 930 on iML1515, ALL at
       bound exactly 0, of which 334 are exchanges and only 5 carry
       thermodynamic constraints. The open interval ``(0, ε]`` is empty on all
       six shipped models at every ε from 1e-9 to 1e-5, so it is the ``== 0``
       case that matters. Fixed: the direction's use variable is now PINNED to
       0, matching ``alternative_states.create_activity_witness_constraints``
       (the 25HVITD2t bug on a genome-scale task).
    3. **``Presolve = 2`` returns solutions that violate the emitted row.** NOT
       repaired, and not repairable inside this function. Measured 2026-08-09 on
       e_coli_core with the shipped probe config (``FeasibilityTol = 1e-9``, so
       this is not a feasibility-tolerance effect), pinning ``NU_r = 0`` and
       solving the probe's own objective:

           Presolve = 2, NumericFocus = 1   44 optimal,  9 infeasible,  6 ghosts
           Presolve = 0, NumericFocus = 1   44 optimal,  9 infeasible,  0 ghosts
           Presolve = 2, NumericFocus = 3   52 optimal,  1 infeasible, 17 ghosts

       ``NumericFocus = 3`` repairs a single probe in isolation and is worse in
       aggregate, so it is not the fix — measure the sweep, not one reaction.

       **``Presolve = 0`` is not free, and e_coli_core does not show it.** On
       e_coli_core it returns the same nine infeasibles, so it looks like a pure
       recovery of the witness at no cost to classification. On iML1515, 250
       probes, it is not:

           Presolve = 2, NumericFocus = 1  238 optimal, 12 infeasible, 115 ghosts
           Presolve = 0, NumericFocus = 1  207 optimal, 43 infeasible,   6 ghosts

       It eliminates 109 of the 115 ghosts and moves **31 reactions from
       ``optional`` to ``always_absent``** — 12 % of the probe set. That shift is
       the witness working, not a regression: those 31 were reported ``optional``
       only because presolve let their use-binary read 1 at zero flux. But it is
       a large change to every scan, it does not show up on the small model, and
       6 ghosts survive even at ``Presolve = 0``. Whoever turns this on owns a
       full re-run and a diff of the classifications.

       On ``PPS`` the returned solution has ``FU = 1`` and ``F = 0`` against a
       row demanding ``F ≥ 1e-8``: violated by 1e-8, ten times the feasibility
       tolerance, and still labelled optimal. This is the same family as the
       ε = 1e-6 landmine in ``utils.numerics`` — ``Presolve = 2`` mishandling a
       Big-M row whose coefficient is tiny — and it is DISTINCT from the
       aggregation story that an unpublished measurement script
       refuted: that measurement forced ``FU = 1`` and minimised ``F``, which
       keeps the row and returns exactly ε. The row is present; the returned
       point violates it.

       It was invisible before this repair for the obvious reason: with no row
       emitted there was nothing for presolve to violate.

    Measured on e_coli_core (53 reactions with a direction at or below ε,
    ``NU_r`` pinned to 0 exactly as the MiN probe does):

        before repair   53/53 feasible,  0 infeasible, 32 ghosts
        after repair    44/53 feasible,  9 infeasible,  6 ghosts

    A "ghost" is a solution with the use-binary at 1 and the matching split flux
    below ε — the reaction decodes as active (NU = 1 − FU − BU) while carrying
    no flux. The 9 that became infeasible are reactions the probe used to report
    ``optional`` and now reports ``always_absent``: EX_fru_e, EX_fum_e,
    EX_gln__L_e, EX_mal__L_e, FRD7, FRUpts2, FUMt2_2, GLNabc, MALt2_2. The 6
    surviving ghosts are defect 3 and nothing else; they are all on the
    flux-capable direction, whose witness row is emitted and then tolerated
    away. Reproduce either arm with
    an unpublished measurement script.

    Raising ε is NOT the fix for defect 3, and does not need to be considered:
    the witness binds correctly at the shipped ε = 1e-8 once presolve is off.
    That matters, because ε = 1e-6 is the value already measured to return a
    wrong ``z*`` labelled optimal under ``Presolve=2``, so the ε axis leads
    straight back into the landmine while the presolve axis does not. The
    coupling rule ``IntFeasTol · M_j ≤ ε`` is separately violated at
    ``M_j = 1000`` and is a real constraint on ε, but it is not what produces
    the ghosts measured here — see ``utils.numerics.ACTIVITY_WITNESS_EPSILON``.

    Returns the list of constraint names added (for matching cleanup
    by `_remove_per_probe_activity_witness`).

    Gurobi-only via direct `_solver_problem.getVarByName` to read
    variable bounds. CPLEX path falls back to skipping the witness
    (returns empty list) — caller should be aware.
    """
    names: list[str] = []
    # Read F_<rid>.UB and R_<rid>.UB from the underlying gurobi model.
    # Worker is gurobi-only (raises before reaching here for CPLEX),
    # so direct attribute access is safe.
    try:
        gp_model = solver_obj._solver_problem  # type: ignore[attr-defined]
    except AttributeError:
        return names

    try:
        f_var = gp_model.getVarByName(f"F_{rid}")
        f_ub = float(f_var.UB) if f_var is not None else 0.0
    except Exception:
        f_ub = 0.0
    try:
        r_var = gp_model.getVarByName(f"R_{rid}")
        r_ub = float(r_var.UB) if r_var is not None else 0.0
    except Exception:
        r_ub = 0.0

    eps = float(eps)
    # ``ub`` is REQUIRED by GurobiInterface.add_constraint. Omitting it is what
    # made every call below raise TypeError from 55443c88 until 2026-08-09.
    # ``lb=0.0, ub=inf`` is the one-sided row the witness means: F − ε·FU ≥ 0.
    if f_ub > eps:
        n = f"F_WIT_{rid}"
        try:
            solver_obj.add_constraint(
                name=n,
                expression_map={f"F_{rid}": 1.0, f"FU_{rid}": -eps},
                lb=0.0,
                ub=float("inf"),
                update_problem=False,
            )
            names.append(n)
        except Exception as exc:  # noqa: BLE001
            _warn_witness_emission_failed("F", rid, exc)
    else:
        # Flux-incapable direction. Skipping here (the shipped behaviour) left
        # FU free to switch on at zero flux cost, and the superset accounting
        # reads NU = 1 − FU − BU, so a free FU=1 decodes the reaction as active
        # while it carries no flux. Pin it instead, exactly as
        # ``alternative_states.create_activity_witness_constraints`` does.
        n = f"FU_PIN0_{rid}"
        try:
            solver_obj.add_constraint(
                name=n,
                expression_map={f"FU_{rid}": 1.0},
                lb=0.0,
                ub=0.0,
                update_problem=False,
            )
            names.append(n)
        except Exception as exc:  # noqa: BLE001
            _warn_witness_emission_failed("F", rid, exc)
    if r_ub > eps:
        n = f"R_WIT_{rid}"
        try:
            solver_obj.add_constraint(
                name=n,
                expression_map={f"R_{rid}": 1.0, f"BU_{rid}": -eps},
                lb=0.0,
                ub=float("inf"),
                update_problem=True,  # batch-commit on last
            )
            names.append(n)
        except Exception as exc:  # noqa: BLE001
            _warn_witness_emission_failed("R", rid, exc)
    else:
        n = f"BU_PIN0_{rid}"
        try:
            solver_obj.add_constraint(
                name=n,
                expression_map={f"BU_{rid}": 1.0},
                lb=0.0,
                ub=0.0,
                update_problem=True,  # batch-commit on last
            )
            names.append(n)
        except Exception as exc:  # noqa: BLE001
            _warn_witness_emission_failed("R", rid, exc)
    return names


def _remove_per_probe_activity_witness(solver_obj, names: list[str]) -> None:
    """Remove the per-probe activity-witness constraints (best effort)."""
    for n in names:
        remove_constraint_or_report(solver_obj, n)


def _configure_child_process_logging(
    log_level: int,
    worker_log_file_template: str | None = None,
) -> None:
    """
    Configure logging from scratch in this child process to avoid inheriting
    handlers from the parent process.

    Parameters
    ----------
    log_level : int
        Logging level applied to the root logger.
    worker_log_file_template : str, optional
        Path template for a per-worker log file. May contain ``{pid}``,
        which is substituted with the current ``os.getpid()`` at file-
        open time. When provided, a flushed ``FileHandler`` is added so
        worker progress survives VS Code / SSH disconnects (workers
        run as forked processes — their stdout is captured by ipykernel
        → IOPub → VS Code, which silently drops bytes when the client
        is gone). Parent directories are created on demand.

        When ``None`` (default), only the StreamHandler is attached
        (legacy behavior).

    """
    root_logger = logging.getLogger()
    # Clear any pre-existing handlers (some libs auto-configure on import)
    root_logger.handlers.clear()

    pid = os.getpid()
    formatter = logging.Formatter(
        f"WORKER-{pid} :: %(asctime)s - %(name)s - %(levelname)s - %(message)s"
    )

    # 1) StreamHandler — visible in the parent's stdout pipe (when connected).
    stream_handler = logging.StreamHandler()
    stream_handler.setFormatter(formatter)
    root_logger.addHandler(stream_handler)

    # 2) FileHandler — persistent, survives client disconnects. Each worker
    #    PID gets its own file so independent processes don't interleave
    #    writes (line-atomic on Linux up to PIPE_BUF, but per-PID is
    #    unambiguously safe and easier to tail individually).
    if worker_log_file_template:
        try:
            log_file_path = worker_log_file_template.format(pid=pid)
            log_dir = os.path.dirname(log_file_path)
            if log_dir:
                os.makedirs(log_dir, exist_ok=True)
            file_handler = logging.FileHandler(
                log_file_path, mode="a", encoding="utf-8"
            )
            file_handler.setFormatter(formatter)

            # Force flush after every record so `tail -F <file>` shows
            # progress in real time — matches the main-process file
            # handler's behavior in the strategy_comparison notebook.
            _orig_emit = file_handler.emit

            def _emit_and_flush(record, _emit=_orig_emit, _h=file_handler):
                _emit(record)
                _h.flush()

            file_handler.emit = _emit_and_flush  # type: ignore[method-assign]
            root_logger.addHandler(file_handler)
            # Announce on stream + file so both report which file is live.
            root_logger.log(
                logging.INFO,
                "[child-logging] Worker file log -> %s",
                log_file_path,
            )
        except Exception as exc:  # pragma: no cover - best-effort fallback
            root_logger.log(
                logging.WARNING,
                "[child-logging] Could not attach FileHandler "
                "(template=%r): %s. Stdout-only.",
                worker_log_file_template,
                exc,
            )

    root_logger.setLevel(log_level)

    # 3) Force every stoika.* logger to propagate to root and to
    # have NO local handlers. This is the fix for "worker progress
    # lines don't appear in the worker file log" — at the top of
    # persistent_scan_worker.py the module-level logger has
    # `propagate = False` and a local StreamHandler that writes to
    # sys.stdout. Records from that logger never reach root, so they
    # never hit our FileHandler. Workers inherit this state via fork
    # (Linux) and also re-run the module-level setup under spawn
    # (macOS). Override it here so all stoika records flow
    # through root's StreamHandler + FileHandler pipeline.
    for _name in list(logging.Logger.manager.loggerDict.keys()):
        if not _name.startswith("stoika"):
            continue
        _lg = logging.getLogger(_name)
        if not isinstance(_lg, logging.Logger):
            continue
        # Drop any local handlers (e.g. persistent_scan_worker's
        # StreamHandler-to-stdout) — they would compete with our
        # PID-prefixed formatter and produce dual output.
        for _h in list(_lg.handlers):
            _lg.removeHandler(_h)
        _lg.propagate = True

    # ensure module-level logger uses this config
    global logger
    logger = logging.getLogger(__name__)


def _debug_scan_nu_bounds_if_available(native_model: Any) -> None:
    """
    Debug helper: if the native model exposes a Gurobi-like API (getVars),
    scan NU_ variables and report how many are fixed/free.

    Does nothing for other solver APIs.
    """
    try:
        if not hasattr(native_model, "getVars"):
            return  # likely not a Gurobi model; skip

        fixed_nu_vars = 0
        free_nu_vars = 0
        for v in native_model.getVars():
            # VarName, LB, UB exist on gurobipy.Var
            name = getattr(v, "VarName", "")
            if name.startswith("NU_"):
                lb = float(getattr(v, "LB", 0.0))
                ub = float(getattr(v, "UB", 0.0))
                if abs(lb - ub) < 1e-9:
                    if fixed_nu_vars < 5:
                        logger.warning(
                            "[WORKER DEBUG] FIXED VARIABLE FOUND: %s, LB=%g, UB=%g",
                            name,
                            lb,
                            ub,
                        )
                    fixed_nu_vars += 1
                else:
                    free_nu_vars += 1

        logger.info(
            "[WORKER DEBUG] Summary: Found %d fixed NU variables and %d free NU variables.",
            fixed_nu_vars,
            free_nu_vars,
        )
        if fixed_nu_vars > 0:
            logger.error(
                "[WORKER DEBUG] ROOT CAUSE IDENTIFIED: NU variables are fixed before the scan. The problem is upstream."
            )
    except Exception as e:
        # Never let debug code break the worker
        logger.debug("NU-bounds debug scan skipped due to: %s", e)


def _maybe_set_early_stop_for_gurobi(
    solver: Any, when: str, variable_type_to_scan: str
) -> None:
    """
    For Gurobi only:
      - on MAX: stop as soon as objective > 0.5 (i.e., 'can be 1?')
      - on MIN: stop as soon as objective <= ~0  (i.e., 'can be 0?')
    Resets are handled by caller.

    Does nothing for non-binary scans or other solvers.
    """
    if variable_type_to_scan.upper() not in {"NU", "FU", "BU"}:
        return

    if when == "max":
        # Any value > 0.5 proves "can be 1"
        try:
            solver.set_parameter("BestObjStop", 0.5)
        except Exception as e:
            logger.debug("Could not set BestObjStop (max): %s", e)
    elif when == "min":
        # Any value <= ~0 proves "can be 0"
        try:
            solver.set_parameter("BestObjStop", 1e-6)
        except Exception as e:
            logger.debug("Could not set BestObjStop (min): %s", e)


def _reset_early_stop_for_gurobi(solver: Any) -> None:
    """Reset BestObjStop for Gurobi so it doesn't leak to the next solve."""
    try:
        solver.set_parameter("BestObjStop", None)
    except Exception:
        pass


def _solve_bound_for_variable(
    solver: Any,
    var_name: str,
    sense: str,
    variable_type_to_scan: str,
    solver_name_lower: str,
) -> tuple[float | None, str]:
    """
    Solve a one-term objective for var_name with the given sense ('max'|'min').
    Uses early-stop hints for Gurobi when scanning NU/FU/BU.
    Returns (value_or_None, status).
    """
    # set objective
    solver.set_objective_from_dict({var_name: 1.0}, sense)

    # early-stop only on Gurobi
    if solver_name_lower == "gurobi":
        _maybe_set_early_stop_for_gurobi(solver, sense, variable_type_to_scan)

    try:
        sol = solver.optimize()
        # See analysis/utils.py:31-37 — post-2026-05-13 relabel: "time_limit_feasible"
        # = TimeLimit with valid incumbent; bare "time_limit" = no incumbent.
        # An incumbent at the time limit is a usable result, so accept it.
        acceptable_statuses = ("optimal", "suboptimal", "time_limit_feasible")
        value = sol.objective_value if sol.status in acceptable_statuses else None

        # Handle time-limited-with-incumbent more intelligently for binary scans.
        # Post-2026-05-13 the relabel renames this status to "time_limit_feasible";
        # the old "time_limit" form is now reserved for the no-incumbent case.
        if sol.status == "time_limit_feasible" and sol.objective_value is not None:
            is_binary_scan = variable_type_to_scan.upper() in {"NU", "FU", "BU"}
            if is_binary_scan:
                # If we were minimizing and timed out at ~1, it's a solid 1.
                if sense == "min" and sol.objective_value > (1.0 - 1e-6):
                    value = 1.0
                    logger.debug(
                        f"Time limit on MIN {var_name}, accepting obj=1.0 as definitive."
                    )
                # If we were maximizing and timed out at ~0, it's a solid 0.
                elif sense == "max" and sol.objective_value < 1e-6:
                    value = 0.0
                    logger.debug(
                        f"Time limit on MAX {var_name}, accepting obj=0.0 as definitive."
                    )
                else:
                    # It timed out with an inconclusive value, so it's truly unknown
                    value = None
                    logger.warning(
                        f"Time limit for {sense.upper()} {var_name} with ambiguous result: {sol.objective_value}"
                    )
            else:  # Not a binary scan, time limit is inconclusive
                value = None

        status = sol.status

    except Exception as e:
        logger.warning("Solve (%s) for %s failed: %s", sense.upper(), var_name, e)
        value, status = None, "error"

    # reset early-stop so it doesn't carry over
    if solver_name_lower == "gurobi":
        _reset_early_stop_for_gurobi(solver)

    return value, status


def _persistent_scan_chunk_worker(
    reaction_id_chunk: list[str],
    variable_type: str,  # "FU" or "BU"
    model_filepath: str,
    solver_name: str,
    solver_config: SolverConfig,
    warm_start_basis: dict,
    log_level: int,
    # --- NEW ---
    all_nu_ids: list[str],
    fixed_present_ids: set[str],
    fixed_absent_ids: set[str],
    z_star: float,
    optimality_slack: float,
) -> tuple[list[tuple[str, float | None, float | None]], list[str]]:
    """
    Worker task for directionality scan (FU/BU) on a CHUNK of reactions.

    NEW:
      • Fix NU bounds: NU=0 for always-present; NU=1 for always-absent.
      • Enforce parsimony-set feasibility: sum(NU) >= z_star - optimality_slack - eps
        so that FU/BU variability is computed within the P-optimal set.
      • Track reactions that hit time limits for sequential deep-solve retry.

    Returns
    -------
    results_chunk : list[tuple[str, float | None, float | None]]
        Successfully completed reactions with (reaction_id, max_val, min_val)
    time_limit_reactions : list[str]
        Reactions that hit time limit and need sequential deep-solve processing

    """
    _configure_child_process_logging(log_level)

    start_time = time.time()
    results_chunk: list[tuple[str, float | None, float | None]] = []
    time_limit_reactions: list[str] = []  # NEW: Track problematic reactions

    chunk_size = len(reaction_id_chunk)
    first_rxn = reaction_id_chunk[0] if reaction_id_chunk else "<none>"
    pid = os.getpid()

    try:
        solver_name_lower = solver_name.lower()

        # 1) pick backend
        if solver_name_lower == "gurobi":
            if not GUROBI_AVAILABLE:
                raise SolverError("Gurobi worker not available.")
            solver = GurobiInterface()
        elif solver_name_lower == "cplex":
            if not CPLEX_AVAILABLE:
                raise SolverError("CPLEX worker not available.")
            solver = CplexInterface()
        else:
            raise ValueError(f"Unsupported solver for backbone scan: {solver_name}")

        # 2) load model once for the chunk
        logger.info(
            "[WORKER-%d][%s] Starting chunk: %d reactions (first: %s)",
            pid,
            variable_type,
            chunk_size,
            first_rxn,
        )

        # Bracket-logging: this whole stretch (LP read → fixed-NU
        # constraints → cardinality constraint) used to be silent at INFO
        # level, so when a worker hung between "Starting chunk" and the
        # per-reaction loop there was no way to tell which step was
        # responsible without py-spy. Each step now emits a checkpoint
        # log + elapsed seconds.
        _t_load_start = time.time()
        logger.info(
            "[WORKER-%d][%s] Loading LP from %s ...",
            pid,
            variable_type,
            model_filepath,
        )
        solver.build_problem_from_file(model_filepath, config=solver_config)
        logger.info(
            "[WORKER-%d][%s] LP loaded in %.2fs",
            pid,
            variable_type,
            time.time() - _t_load_start,
        )

        # Threads per worker: read from solver_config.solver_specific_params if
        # the caller set it explicitly (e.g. sequential-with-max-threads
        # mode), otherwise default to 1 to avoid oversubscription on the
        # parallel-workers pattern (N workers × 1 thread = N total cores).
        _gp = (solver_config.solver_specific_params or {}).get("gurobi", {})
        _worker_threads = max(1, int(_gp.get("Threads", 1)))
        solver.set_threads(_worker_threads)

        # Quiet solver banners
        try:
            solver.set_parameter("LogToConsole", 0)
        except Exception:
            pass

        # Best-effort warm start for continuous basis (if provided)
        if warm_start_basis:
            _t_ws_start = time.time()
            logger.info(
                "[WORKER-%d][%s] Applying warm-start basis (%d entries) ...",
                pid,
                variable_type,
                len(warm_start_basis),
            )
            try:
                solver.set_warm_start(warm_start_basis)
                logger.info(
                    "[WORKER-%d][%s] Warm-start applied in %.2fs",
                    pid,
                    variable_type,
                    time.time() - _t_ws_start,
                )
            except Exception as e:
                logger.info(
                    "[WORKER-%d][%s] Warm-start not applied (after %.2fs): %s",
                    pid,
                    variable_type,
                    time.time() - _t_ws_start,
                    e,
                )

        # ----------------------------
        # NEW: Fix NU for known classes
        # ----------------------------
        setup_start = time.time()

        # present -> NU = 0
        n_fix_present = len(fixed_present_ids) if fixed_present_ids else 0
        n_fix_absent = len(fixed_absent_ids) if fixed_absent_ids else 0
        if n_fix_present or n_fix_absent:
            logger.info(
                "[WORKER-%d][%s] Adding fixed-NU constraints: %d present (NU=0) + %d absent (NU=1) ...",
                pid,
                variable_type,
                n_fix_present,
                n_fix_absent,
            )
        if fixed_present_ids:
            for rid in fixed_present_ids:
                solver.add_constraint(
                    name=f"PH2_FIX_NU0_{rid}",
                    expression_map={f"NU_{rid}": 1.0},
                    lb=0.0,
                    ub=0.0,
                    update_problem=False,
                )

        # absent -> NU = 1
        if fixed_absent_ids:
            for rid in fixed_absent_ids:
                solver.add_constraint(
                    name=f"PH2_FIX_NU1_{rid}",
                    expression_map={f"NU_{rid}": 1.0},
                    lb=1.0,
                    ub=1.0,
                    update_problem=False,
                )
        if n_fix_present or n_fix_absent:
            logger.info(
                "[WORKER-%d][%s] Fixed-NU constraints staged in %.2fs (update deferred to cardinality)",
                pid,
                variable_type,
                time.time() - setup_start,
            )

        # ---------------------------------------------
        # NEW: Keep-optimal parsimony:  Σ NU ≥ z* - gap
        # ---------------------------------------------
        # If this worker happens to be reused, remove any stale copy. A failure
        # here leaves the PREVIOUS phase-2 cardinality floor in the model, where
        # it would silently constrain this one.
        remove_constraint_or_report(
            solver,
            "PH2_KEEP_OPT_CARDINALITY",
            context="phase-2 keep-optimal cardinality, stale-copy sweep",
        )

        if not all_nu_ids:
            raise RuntimeError(
                "all_nu_ids must be provided for Phase-2 cardinality constraint."
            )

        try:
            feas_tol = getattr(
                solver, "get_feasibility_tolerance", lambda default=1e-6: default
            )()
        except Exception:
            feas_tol = 1e-6

        T = float(z_star) - float(optimality_slack)
        keep_lb = T - 10.0 * feas_tol
        expr_map = {f"NU_{rid}": 1.0 for rid in all_nu_ids}

        _t_card_start = time.time()
        logger.info(
            "[WORKER-%d][%s] Adding cardinality constraint Σ NU ≥ %.4f over %d NU vars ...",
            pid,
            variable_type,
            keep_lb,
            len(expr_map),
        )
        solver.add_constraint(
            name="PH2_KEEP_OPT_CARDINALITY",
            expression_map=expr_map,
            lb=keep_lb,
            ub=float("inf"),
            update_problem=True,
        )
        logger.info(
            "[WORKER-%d][%s] Cardinality constraint added + problem updated in %.2fs",
            pid,
            variable_type,
            time.time() - _t_card_start,
        )

        setup_time = time.time() - setup_start
        logger.info(
            "[WORKER-%d][%s] Model setup complete in %.2fs "
            "(fixed: %d present, %d absent) — entering per-reaction loop",
            pid,
            variable_type,
            setup_time,
            n_fix_present,
            n_fix_absent,
        )

        # 4) per-reaction scans with progress tracking
        solve_times = []
        last_log_time = time.time()
        log_interval = 10.0  # Log every 10 seconds within chunk

        for idx, reaction_id in enumerate(reaction_id_chunk, 1):
            rxn_start = time.time()

            var_to_scan = f"{variable_type.upper()}_{reaction_id}"
            max_val: float | None = None
            min_val: float | None = None
            hit_time_limit = False  # NEW: Track if this reaction hit time limit

            # MAX: "can it be 1?"
            _t_max_start = time.time()
            logger.info(
                "[WORKER-%d][%s] %d/%d %s: solving MAX %s ...",
                pid,
                variable_type,
                idx,
                chunk_size,
                reaction_id,
                var_to_scan,
            )
            try:
                max_val, max_status = _solve_bound_for_variable(
                    solver, var_to_scan, "max", variable_type, solver_name_lower
                )
                logger.info(
                    "[WORKER-%d][%s] %d/%d %s: MAX done in %.2fs (status=%s, value=%s)",
                    pid,
                    variable_type,
                    idx,
                    chunk_size,
                    reaction_id,
                    time.time() - _t_max_start,
                    max_status,
                    max_val,
                )
                if max_status == "time_limit":
                    hit_time_limit = True
                    logger.warning(
                        "[WORKER-%d] MAX %s solve for %s HIT TIME LIMIT (marking for sequential retry)",
                        pid,
                        variable_type,
                        reaction_id,
                    )
                elif max_status not in ("optimal", "suboptimal"):
                    logger.warning(
                        "[WORKER-%d] MAX %s solve for %s returned status=%s",
                        pid,
                        variable_type,
                        reaction_id,
                        max_status,
                    )
            except Exception as e:
                logger.warning(
                    "[WORKER-%d] MAX %s solve for %s failed: %s",
                    pid,
                    variable_type,
                    reaction_id,
                    e,
                )

            # MIN: "can it be 0?"
            _t_min_start = time.time()
            logger.info(
                "[WORKER-%d][%s] %d/%d %s: solving MIN %s ...",
                pid,
                variable_type,
                idx,
                chunk_size,
                reaction_id,
                var_to_scan,
            )
            try:
                min_val, min_status = _solve_bound_for_variable(
                    solver, var_to_scan, "min", variable_type, solver_name_lower
                )
                logger.info(
                    "[WORKER-%d][%s] %d/%d %s: MIN done in %.2fs (status=%s, value=%s)",
                    pid,
                    variable_type,
                    idx,
                    chunk_size,
                    reaction_id,
                    time.time() - _t_min_start,
                    min_status,
                    min_val,
                )
                if min_status == "time_limit":
                    hit_time_limit = True
                    logger.warning(
                        "[WORKER-%d] MIN %s solve for %s HIT TIME LIMIT (marking for sequential retry)",
                        pid,
                        variable_type,
                        reaction_id,
                    )
                elif min_status not in ("optimal", "suboptimal"):
                    logger.warning(
                        "[WORKER-%d] MIN %s solve for %s returned status=%s",
                        pid,
                        variable_type,
                        reaction_id,
                        min_status,
                    )
            except Exception as e:
                logger.warning(
                    "[WORKER-%d] MIN %s solve for %s failed: %s",
                    pid,
                    variable_type,
                    reaction_id,
                    e,
                )

            # NEW: Decide if we keep this result or mark for sequential retry
            if hit_time_limit:
                time_limit_reactions.append(reaction_id)
                logger.info(
                    "[WORKER-%d][%s] Reaction %s marked for SEQUENTIAL deep-solve (hit time limit)",
                    pid,
                    variable_type,
                    reaction_id,
                )
            else:
                # Only store result if we didn't hit time limit
                results_chunk.append((reaction_id, max_val, min_val))

            rxn_time = time.time() - rxn_start
            solve_times.append(rxn_time)

            # Periodic progress within chunk
            current_time = time.time()
            if (current_time - last_log_time >= log_interval) or (idx == chunk_size):
                elapsed_chunk = current_time - start_time
                avg_time = sum(solve_times) / len(solve_times) if solve_times else 0
                remaining = chunk_size - idx
                eta_chunk = remaining * avg_time
                progress_pct = (idx / chunk_size) * 100

                logger.info(
                    "[WORKER-%d][%s] Chunk progress: %d/%d (%.1f%%) | "
                    "Avg: %.2fs/rxn | Chunk ETA: %.1fs | Time-limits: %d",
                    pid,
                    variable_type,
                    idx,
                    chunk_size,
                    progress_pct,
                    avg_time,
                    eta_chunk,
                    len(time_limit_reactions),
                )
                last_log_time = current_time

    except Exception as e:
        # If the whole chunk fails (e.g., file missing), log and return
        logger.error(
            "[WORKER-%d] Backbone chunk worker failed for chunk starting with %s: %s",
            pid,
            first_rxn,
            e,
            exc_info=True,
        )

    elapsed = time.time() - start_time
    avg_time_per_rxn = elapsed / chunk_size if chunk_size > 0 else 0

    logger.info(
        "[WORKER-%d][%s] Chunk COMPLETE: %d reactions in %.2fs (%.2fs/rxn, first: %s) | "
        "%d successful, %d marked for sequential retry",
        pid,
        variable_type,
        chunk_size,
        elapsed,
        avg_time_per_rxn,
        first_rxn,
        len(results_chunk),
        len(time_limit_reactions),
    )

    return results_chunk, time_limit_reactions


def _directionality_probe_chunk_worker(
    reaction_id_chunk: list[str],
    *,
    model_filepath: str,
    solver_name: str,
    solver_config: SolverConfig,
    log_level: int,
    all_nu_ids: list[str],
    fixed_present_ids: set[str],
    fixed_absent_ids: set[str],
    z_star: float,
    optimality_slack: float,
    directionality_strategy: str = "proof_first",
    proof_phase_time_limit_sec: float = 180.0,
    incumbent_phase_time_limit_sec: float = 300.0,
    concurrent_mip_count: int = 1,
    worker_log_file_template: str | None = None,
) -> tuple[
    list[tuple[str, float | None, float | None, float | None, float | None]],
    list[tuple[str, str]],
]:
    """
    Fused FU+BU cardinality-feasibility probe worker.

    For each reaction R in the chunk, runs *four* feasibility probes against
    the optimal-cardinality set, all on a single loaded model:

      • MAX FU (pin FU_R = 1) → max_fu = 1.0 if reachable, 0.0 otherwise
      • MIN FU (pin FU_R = 0) → min_fu = 0.0 if avoidable, 1.0 otherwise
      • MAX BU (pin BU_R = 1) → max_bu = 1.0 / 0.0
      • MIN BU (pin BU_R = 0) → min_bu = 0.0 / 1.0

    Each probe pins one directionality binary and asks "is there still a
    solution with Σ NU ≥ T?" with T = z_star − optimality_slack. Replaces
    the legacy "fix Σ NU ≥ T as a hard MIP constraint, then MAX/MIN FU_R
    as the objective" formulation, whose hard ≥-constraint over hundreds
    of NU binaries pathologically stalled certain reactions. Here Σ NU
    *is* the objective, and ``Cutoff = T − 0.5`` + ``BestObjStop = T``
    push the cardinality bound through Gurobi's parameter-level pruning.

    The fused topology (one worker covers BOTH FU and BU per reaction)
    halves the per-pool model loads vs. the previous two-pool design,
    reuses the persistent NU pins from Phase 1 across all four probes,
    and lets the B&B tree warm-start across same-reaction probes that
    differ only in which single binary is pinned.

    Strategies (``directionality_strategy``):

      ``"proof_first"`` (default): Phase 1 = MIPFocus=3, Heuristics=0.1,
        Cutoff=T-0.5, BestObjStop=T, TimeLimit=proof_phase_time_limit_sec
        (default 180 s). Phase 2 only if Phase 1 inconclusive: MIPFocus=1,
        Heuristics=0.5, Cutoff=disabled, TimeLimit=
        incumbent_phase_time_limit_sec (default 300 s).

      ``"proof_first_concurrent"``: same flow with Gurobi
        ``ConcurrentMIP=N`` enabled.

    Returns
    -------
    results_chunk : list[(rid, max_fu, min_fu, max_bu, min_bu)]
        Each entry is 0.0 or 1.0 mapped from probe feasibility. Entries
        with at least one inconclusive probe are NOT in this list — they
        appear in ``time_limit_pairs`` instead.
    time_limit_pairs : list[(rid, variable_type)]
        Per-(reaction, variable_type) markers for Phase B sequential
        deep solve. ``variable_type`` ∈ {"FU", "BU"}; both senses for a
        given (rid, vt) need to be deep-solved together since the legacy
        ``_sequential_deep_solve_reaction`` operates on a single VT.

    """
    if directionality_strategy not in ("proof_first", "proof_first_concurrent"):
        raise ValueError(
            f"directionality_strategy must be 'proof_first' or "
            f"'proof_first_concurrent', got {directionality_strategy!r}."
        )

    _configure_child_process_logging(log_level, worker_log_file_template)

    start_time = time.time()
    results_chunk: list[
        tuple[str, float | None, float | None, float | None, float | None]
    ] = []
    time_limit_pairs: list[tuple[str, str]] = []

    pid = os.getpid()
    chunk_size = len(reaction_id_chunk)
    first_rxn = reaction_id_chunk[0] if reaction_id_chunk else "<none>"
    tol = 1e-6
    T = float(z_star) - float(optimality_slack)

    # See analysis/utils.py:31-37 for the post-2026-05-13 relabel —
    # "time_limit_feasible" = TimeLimit with incumbent (success);
    # bare "time_limit" = TimeLimit without incumbent (not success).
    SUCCESS_STATUSES = (
        "optimal",
        "feasible",
        "suboptimal",
        "time_limit_feasible",
        "objective_limit",
    )

    def _get_best_bound_safe(solver_obj, sol_obj) -> float | None:
        try:
            bb = getattr(sol_obj, "best_bound", None)
            if bb is not None:
                return float(bb)
        except Exception:
            pass
        try:
            if hasattr(solver_obj, "get_best_bound"):
                return float(solver_obj.get_best_bound())
        except Exception:
            pass
        return None

    logger.info(
        "[DIR-WORKER-%d][FUSED] ===== STARTING chunk: %d reactions (first: %s) =====",
        pid,
        chunk_size,
        first_rxn,
    )
    logger.info(
        "[DIR-WORKER-%d][FUSED] strategy=%s | T=Z*-slack=%.6f (Z*=%.4f, slack=%.4f)",
        pid,
        directionality_strategy,
        T,
        z_star,
        optimality_slack,
    )

    # --- SOLVER SETUP ---
    solver_name_lower = solver_name.lower()
    if solver_name_lower != "gurobi":
        raise ValueError(
            f"Directionality probe worker currently supports gurobi only, "
            f"got {solver_name}"
        )
    if not GUROBI_AVAILABLE:
        raise SolverError("Gurobi worker not available.", solver_name="gurobi")

    try:
        _t_load = time.time()
        logger.info(
            "[DIR-WORKER-%d][FUSED] Loading LP from %s ...",
            pid,
            model_filepath,
        )
        solver = GurobiInterface()
        solver.build_problem_from_file(model_filepath, config=solver_config)
        logger.info(
            "[DIR-WORKER-%d][FUSED] LP loaded in %.2fs",
            pid,
            time.time() - _t_load,
        )

        try:
            solver.set_parameter("LogToConsole", 0)
        except Exception:
            pass

        _gp = (solver_config.solver_specific_params or {}).get("gurobi", {})
        _worker_threads = max(1, int(_gp.get("Threads", 1)))
        solver.set_threads(_worker_threads)
        logger.info(
            "[DIR-WORKER-%d][FUSED] Threads per worker = %d",
            pid,
            _worker_threads,
        )

        try:
            solver.set_parameter("Symmetry", 2)
            solver.set_parameter("Presolve", 2)
            solver.set_parameter("Cuts", 2)
            solver.set_parameter("BestObjStop", T)
        except Exception:
            pass

        # Phase 1 init params (proof tuning); Phase 2 swaps inside the loop.
        try:
            solver.set_parameter("MIPFocus", 3)
            solver.set_parameter("Heuristics", 0.1)
            solver.set_parameter("Cutoff", T - 0.5)
        except Exception:
            pass

        if directionality_strategy == "proof_first_concurrent":
            try:
                solver.set_parameter("ConcurrentMIP", int(concurrent_mip_count))
                logger.info(
                    "[DIR-WORKER-%d][FUSED] ConcurrentMIP = %d "
                    "(~%d threads per seeded env per phase)",
                    pid,
                    concurrent_mip_count,
                    max(1, _worker_threads // max(1, int(concurrent_mip_count))),
                )
            except Exception as exc:
                logger.warning(
                    "[DIR-WORKER-%d][FUSED] Could not set ConcurrentMIP=%d "
                    "(%s); falling back to single-strategy proof_first.",
                    pid,
                    concurrent_mip_count,
                    exc,
                )

        logger.info(
            "[DIR-WORKER-%d][FUSED] proof_phase TimeLimit = %.0fs, "
            "incumbent_phase TimeLimit = %.0fs",
            pid,
            proof_phase_time_limit_sec,
            incumbent_phase_time_limit_sec,
        )

        # --- PERSISTENT NU PINS from Phase 1 classification ---
        _t_pins = time.time()
        n_pin_present = len(fixed_present_ids) if fixed_present_ids else 0
        n_pin_absent = len(fixed_absent_ids) if fixed_absent_ids else 0
        if fixed_present_ids:
            for rid in fixed_present_ids:
                solver.add_constraint(
                    name=f"DIR_FIX_NU0_{rid}",
                    expression_map={f"NU_{rid}": 1.0},
                    lb=0.0,
                    ub=0.0,
                    update_problem=False,
                )
        if fixed_absent_ids:
            for rid in fixed_absent_ids:
                solver.add_constraint(
                    name=f"DIR_FIX_NU1_{rid}",
                    expression_map={f"NU_{rid}": 1.0},
                    lb=1.0,
                    ub=1.0,
                    update_problem=False,
                )

        if not all_nu_ids:
            raise RuntimeError("all_nu_ids must be provided for directionality probe.")
        # set_objective_from_dict updates the model — flushes deferred pins.
        solver.set_objective_from_dict(
            {f"NU_{rid}": 1.0 for rid in all_nu_ids}, direction="max"
        )
        logger.info(
            "[DIR-WORKER-%d][FUSED] Persistent NU pins applied "
            "(%d present=0, %d absent=1) + Σ NU objective set in %.2fs — "
            "entering per-reaction probe loop (4 probes/reaction: "
            "FU=1, FU=0, BU=1, BU=0)",
            pid,
            n_pin_present,
            n_pin_absent,
            time.time() - _t_pins,
        )

        def _run_one_probe(
            rid: str,
            variable_type: str,
            target_val: int,
            idx: int,
        ) -> tuple[float | None, bool]:
            """Run one fix-and-prove probe. Returns (probe_answer, hit_timelimit)."""
            var_name = f"{variable_type}_{rid}"
            cname = f"DIR_PIN_{variable_type}_{rid}"
            _t_probe = time.time()

            # Pin
            try:
                solver.add_constraint(
                    name=cname,
                    expression_map={var_name: 1.0},
                    lb=float(target_val),
                    ub=float(target_val),
                    update_problem=True,
                )
            except Exception as e:
                logger.warning(
                    "[DIR-WORKER-%d][FUSED] %d/%d %s: failed to pin %s=%d "
                    "(%s); marking probe inconclusive",
                    pid,
                    idx,
                    chunk_size,
                    rid,
                    var_name,
                    target_val,
                    e,
                )
                return None, True

            # ----- PHASE 1: PROOF -----
            try:
                solver.set_parameter("TimeLimit", float(proof_phase_time_limit_sec))
                solver.set_parameter("MIPFocus", 3)
                solver.set_parameter("Heuristics", 0.1)
                solver.set_parameter("Cutoff", T - 0.5)
            except Exception:
                pass
            try:
                sol1 = solver.optimize()
                st1 = (getattr(sol1, "status", "") or "").lower()
                inc1 = getattr(sol1, "objective_value", None)
                bb1 = _get_best_bound_safe(solver, sol1)
            except Exception as e:
                logger.warning(
                    "[DIR-WORKER-%d][FUSED] %d/%d %s: Phase 1 (%s=%d) failed: %s",
                    pid,
                    idx,
                    chunk_size,
                    rid,
                    var_name,
                    target_val,
                    e,
                )
                st1, inc1, bb1 = "error", None, None

            answer: float | None = None
            if (
                absence_status_certifies(st1)
                or (st1 == "optimal" and (inc1 is None or inc1 < T - tol))
                or (bb1 is not None and bb1 < T - tol)
            ):
                answer = float(1 - target_val)
            elif inc1 is not None and inc1 >= T - tol and st1 in SUCCESS_STATUSES:
                answer = float(target_val)

            hit_tl = False
            if answer is None:
                # ----- PHASE 2: INCUMBENT -----
                try:
                    solver.set_parameter(
                        "TimeLimit", float(incumbent_phase_time_limit_sec)
                    )
                    solver.set_parameter("MIPFocus", 1)
                    solver.set_parameter("Heuristics", 0.5)
                    solver.set_parameter("Cutoff", -1)
                except Exception:
                    pass
                try:
                    sol2 = solver.optimize()
                    st2 = (getattr(sol2, "status", "") or "").lower()
                    inc2 = getattr(sol2, "objective_value", None)
                    bb2 = _get_best_bound_safe(solver, sol2)
                except Exception as e:
                    logger.warning(
                        "[DIR-WORKER-%d][FUSED] %d/%d %s: Phase 2 (%s=%d) failed: %s",
                        pid,
                        idx,
                        chunk_size,
                        rid,
                        var_name,
                        target_val,
                        e,
                    )
                    st2, inc2, bb2 = "error", None, None
                finally:
                    try:
                        solver.set_parameter("MIPFocus", 3)
                        solver.set_parameter("Heuristics", 0.1)
                        solver.set_parameter("Cutoff", T - 0.5)
                    except Exception:
                        pass

                if inc2 is not None and inc2 >= T - tol and st2 in SUCCESS_STATUSES:
                    answer = float(target_val)
                elif (
                    absence_status_certifies(st2)
                    or (st2 == "optimal" and (inc2 is None or inc2 < T - tol))
                    or (bb2 is not None and bb2 < T - tol)
                ):
                    answer = float(1 - target_val)
                else:
                    hit_tl = True
                    logger.warning(
                        "[DIR-WORKER-%d][FUSED] %d/%d %s: probe %s=%d "
                        "INCONCLUSIVE after Phase 2 "
                        "(P1 st=%s inc=%s bb=%s | P2 st=%s inc=%s bb=%s) — "
                        "marking for sequential retry",
                        pid,
                        idx,
                        chunk_size,
                        rid,
                        var_name,
                        target_val,
                        st1,
                        str(inc1),
                        str(bb1),
                        st2,
                        str(inc2),
                        str(bb2),
                    )

            # Unpin
            remove_constraint_or_report(solver, cname)

            logger.info(
                "[DIR-WORKER-%d][FUSED] %d/%d %s: probe %s=%d done in %.2fs "
                "→ answer=%s",
                pid,
                idx,
                chunk_size,
                rid,
                var_name,
                target_val,
                time.time() - _t_probe,
                str(answer),
            )
            return answer, hit_tl

        # --- PER-REACTION LOOP: 4 probes per reaction ---
        last_log_time = time.time()
        log_interval = 10.0
        solve_times: list[float] = []
        n_tl_pairs = 0

        for idx, rid in enumerate(reaction_id_chunk, 1):
            rxn_start = time.time()

            # Order: FU first (target=1, then 0), then BU (target=1, then 0).
            # This lets a same-reaction Phase-2 incumbent for FU=1 warm the
            # B&B tree for FU=0; analogous for BU.
            max_fu, fu_max_tl = _run_one_probe(rid, "FU", 1, idx)
            min_fu, fu_min_tl = _run_one_probe(rid, "FU", 0, idx)
            max_bu, bu_max_tl = _run_one_probe(rid, "BU", 1, idx)
            min_bu, bu_min_tl = _run_one_probe(rid, "BU", 0, idx)

            fu_hit = fu_max_tl or fu_min_tl
            bu_hit = bu_max_tl or bu_min_tl

            # Each side needing retry is dispatched separately to Phase B.
            if fu_hit:
                time_limit_pairs.append((rid, "FU"))
                n_tl_pairs += 1
            if bu_hit:
                time_limit_pairs.append((rid, "BU"))
                n_tl_pairs += 1

            # Successful per-side answers are kept even if the OTHER side
            # hit a time limit — the unpacking caller pairs them up by
            # reaction_id and only re-solves the missing side.
            results_chunk.append(
                (
                    rid,
                    None if fu_hit else max_fu,
                    None if fu_hit else min_fu,
                    None if bu_hit else max_bu,
                    None if bu_hit else min_bu,
                )
            )

            rxn_time = time.time() - rxn_start
            solve_times.append(rxn_time)

            current_time = time.time()
            if (current_time - last_log_time >= log_interval) or (idx == chunk_size):
                avg_time = sum(solve_times) / len(solve_times) if solve_times else 0
                remaining = chunk_size - idx
                eta_chunk = remaining * avg_time
                progress_pct = (idx / chunk_size) * 100
                logger.info(
                    "[DIR-WORKER-%d][FUSED] Chunk progress: %d/%d (%.1f%%) | "
                    "Avg: %.2fs/rxn (4 probes/rxn) | Chunk ETA: %.1fs | "
                    "Time-limit pairs: %d",
                    pid,
                    idx,
                    chunk_size,
                    progress_pct,
                    avg_time,
                    eta_chunk,
                    n_tl_pairs,
                )
                last_log_time = current_time

    except Exception as e:
        logger.error(
            "[DIR-WORKER-%d][FUSED] Probe chunk worker failed for chunk "
            "starting with %s: %s",
            pid,
            first_rxn,
            e,
            exc_info=True,
        )

    elapsed = time.time() - start_time
    avg_time_per_rxn = elapsed / chunk_size if chunk_size > 0 else 0
    logger.info(
        "[DIR-WORKER-%d][FUSED] Chunk COMPLETE: %d reactions in %.2fs "
        "(%.2fs/rxn, first: %s) | %d successful, %d FU+BU time-limit pairs",
        pid,
        chunk_size,
        elapsed,
        avg_time_per_rxn,
        first_rxn,
        len(results_chunk),
        len(time_limit_pairs),
    )
    return results_chunk, time_limit_pairs


def _sequential_deep_solve_reaction(
    reaction_id: str,
    variable_type: str,
    model_filepath: str,
    solver_name: str,
    solver_config: SolverConfig,
    warm_start_basis: dict,
    log_level: int,
    all_nu_ids: list[str],
    fixed_present_ids: set[str],
    fixed_absent_ids: set[str],
    z_star: float,
    optimality_slack: float,
    available_threads: int,
) -> tuple[str, float | None, float | None]:
    """
    Deep solve for a single difficult reaction using all available cores.

    STRATEGY: Uses Feasibility Checking (Epsilon-Constraint) via add_constraint.
    This is preferred over changing bounds because the SolverInterface does not
    expose a way to read original bounds for restoration.

    Parameters
    ----------
    reaction_id : str
        Single reaction to solve
    available_threads : int
        Number of threads to use

    Returns
    -------
    reaction_id : str
    max_val : float or None (1000.0=Active, 0.0=Inactive)
    min_val : float or None (-1000.0=Active, 0.0=Inactive)

    """
    _configure_child_process_logging(log_level)

    logger.info(
        "[SEQUENTIAL-DEEP][%s] Starting deep feasibility check for %s using %d threads",
        variable_type,
        reaction_id,
        available_threads,
    )

    start_time = time.time()
    solver_name_lower = solver_name.lower()

    # Threshold: net flux must reach this magnitude for the reaction to count
    # as "Active". It IS the witness ε, applied here as a constraint RHS
    # (``v ≥ ε`` / ``v ≤ −ε``) rather than as a matrix coefficient, so it must
    # track the same constant — a deep solve that used a different threshold
    # from the scan that called it would classify the same reaction two ways.
    #
    # The premise this comment used to carry — "one decade above the IntFeasTol
    # leak floor for narrow-bound reactions" — is retired. The leak floor is
    # per-row and equals M_j · IntFeasTol with M_j the reaction's OWN bound
    # (1e-6 on stock BiGG bounds, 1e-7 clamped), so 1e-8 was one to two decades
    # BELOW it, not above, and narrow bounds do not help.
    EPSILON = ACTIVITY_WITNESS_EPSILON

    try:
        # 1. Initialize Solver
        if solver_name_lower == "gurobi":
            if not GUROBI_AVAILABLE:
                raise SolverError("Gurobi not available.")
            solver = GurobiInterface()
        elif solver_name_lower == "cplex":
            if not CPLEX_AVAILABLE:
                raise SolverError("CPLEX not available.")
            solver = CplexInterface()
        else:
            raise ValueError(f"Unsupported solver: {solver_name}")

        # 2. Load Model & Settings
        solver.build_problem_from_file(model_filepath, config=solver_config)
        solver.set_threads(available_threads)

        # 3. Apply Hard Settings for Feasibility Mode (Gurobi Specifics)
        try:
            if solver_name_lower == "gurobi":
                solver.set_parameter("LogToConsole", 0)
                solver.set_parameter(
                    "MIPFocus", 1
                )  # Focus on finding feasible solutions
                solver.set_parameter("Presolve", 2)  # Aggressive Presolve
                # NumericFocus 2 here is NOT justified by "the Big-M witness
                # widens the range to 11 decades", which is what this comment
                # used to say: this path carries no witness coefficient at all
                # (ε is a constraint RHS below, not a matrix entry). It is
                # justified by the model's own conditioning — measured on the
                # built e_coli_core TFBA problem, |coefficient| spans 18.6
                # decades from the ΔG-side TD_FEAS rows alone, and 29.8 once
                # the correlated-uncertainty CC_DGSTD rows are counted.
                # DEFAULT_MILP_CONFIG ships NumericFocus 1 for the general
                # solve; this deep-feasibility path keeps 2 deliberately.
                solver.set_parameter("NumericFocus", 2)
                solver.set_parameter(
                    "IntegralityFocus", 1
                )  # guard against Big-M trickle flow
                # Tolerances must be tighter than EPSILON
                solver.set_parameter("FeasibilityTol", 1e-9)
                solver.set_parameter("IntFeasTol", 1e-9)
                solver.set_parameter("OptimalityTol", 1e-9)
                # Ensure no early stopping based on objective, as we are constraint-driven
                solver.set_parameter("BestObjStop", float("inf"))
        except Exception as e:
            logger.debug("[SEQUENTIAL-DEEP] Could not set aggressive parameters: %s", e)

        # 4. Apply Warm Start
        if warm_start_basis:
            try:
                solver.set_warm_start(warm_start_basis)
            except Exception:
                pass

        # 5. Fix known NU values (MIN Logic)
        if fixed_present_ids:
            for rid in fixed_present_ids:
                solver.add_constraint(
                    name=f"DEEP_FIX_NU0_{rid}",
                    expression_map={f"NU_{rid}": 1.0},
                    lb=0.0,
                    ub=0.0,
                    update_problem=False,
                )
        if fixed_absent_ids:
            for rid in fixed_absent_ids:
                solver.add_constraint(
                    name=f"DEEP_FIX_NU1_{rid}",
                    expression_map={f"NU_{rid}": 1.0},
                    lb=1.0,
                    ub=1.0,
                    update_problem=False,
                )

        # 6. Add Cardinality Constraint (Z*)
        try:
            feas_tol = solver.get_feasibility_tolerance(default=1e-6)
        except Exception:
            feas_tol = 1e-6

        T = float(z_star) - float(optimality_slack)
        keep_lb = T - 10.0 * feas_tol
        expr_map = {f"NU_{rid}": 1.0 for rid in all_nu_ids}

        solver.add_constraint(
            name="DEEP_KEEP_OPT_CARDINALITY",
            expression_map=expr_map,
            lb=keep_lb,
            ub=float("inf"),
            update_problem=True,
        )

        # 7. Prepare for Checks
        max_val: float | None = None
        min_val: float | None = None

        # Clear Objective (We check feasibility only)
        solver.set_objective_from_dict({}, direction="max")

        # =================================================================
        # FORWARD CHECK (Flux >= EPSILON)
        # =================================================================
        logger.info(
            "[SEQUENTIAL-DEEP][%s] %s: Checking Forward Feasibility...",
            variable_type,
            reaction_id,
        )
        max_solve_start = time.time()
        cname_fwd = f"SEQ_FIX_FWD_{reaction_id}"

        try:
            # Add Constraint: reaction_id >= EPSILON (the witness ε; the
            # literal "5e-9" this comment used to name has never been the
            # value used here)
            solver.add_constraint(
                name=cname_fwd,
                expression_map={reaction_id: 1.0},
                lb=EPSILON,
                ub=float("inf"),
                update_problem=True,
            )

            solution = solver.optimize()
            status = solution.status.lower()

            if status in ["optimal", "feasible", "suboptimal"]:
                max_val = 1000.0  # Feasible = Active
                max_status_str = "feasible"
            elif status in ["infeasible", "cutoff", "infeasible_or_unbounded"]:
                max_val = 0.0  # Infeasible = Inactive
                max_status_str = "infeasible"
            else:
                # Conservative fallback for TimeLimit/Error
                max_val = 1000.0
                max_status_str = status

        except Exception as e:
            logger.error("[SEQUENTIAL-DEEP] Forward check error: %s", e)
            max_val = 1000.0
            max_status_str = "error"
        finally:
            # Clean up constraint
            remove_constraint_or_report(solver, cname_fwd)

        max_solve_time = time.time() - max_solve_start
        logger.info(
            "[SEQUENTIAL-DEEP][%s] %s: FWD Check complete in %.2fs (Result=%s)",
            variable_type,
            reaction_id,
            max_solve_time,
            max_status_str,
        )

        # =================================================================
        # BACKWARD CHECK (Flux <= -EPSILON)
        # =================================================================
        logger.info(
            "[SEQUENTIAL-DEEP][%s] %s: Checking Backward Feasibility...",
            variable_type,
            reaction_id,
        )
        min_solve_start = time.time()
        cname_bwd = f"SEQ_FIX_BWD_{reaction_id}"

        try:
            # Add Constraint: reaction_id <= -5e-9
            solver.add_constraint(
                name=cname_bwd,
                expression_map={reaction_id: 1.0},
                lb=-float("inf"),
                ub=-EPSILON,
                update_problem=True,
            )

            solution = solver.optimize()
            status = solution.status.lower()

            if status in ["optimal", "feasible", "suboptimal"]:
                min_val = -1000.0  # Feasible = Active
                min_status_str = "feasible"
            elif status in ["infeasible", "cutoff", "infeasible_or_unbounded"]:
                min_val = 0.0  # Infeasible = Inactive
                min_status_str = "infeasible"
            else:
                min_val = -1000.0
                min_status_str = status

        except Exception as e:
            logger.error("[SEQUENTIAL-DEEP] Backward check error: %s", e)
            min_val = -1000.0
            min_status_str = "error"
        finally:
            remove_constraint_or_report(solver, cname_bwd)

        min_solve_time = time.time() - min_solve_start
        logger.info(
            "[SEQUENTIAL-DEEP][%s] %s: BWD Check complete in %.2fs (Result=%s)",
            variable_type,
            reaction_id,
            min_solve_time,
            min_status_str,
        )

    except Exception as e:
        logger.error(
            "[SEQUENTIAL-DEEP][%s] %s: Deep solve failed: %s",
            variable_type,
            reaction_id,
            e,
            exc_info=True,
        )
        max_val, min_val = None, None

    total_time = time.time() - start_time
    logger.info(
        "[SEQUENTIAL-DEEP][%s] %s: COMPLETE in %.2fs",
        variable_type,
        reaction_id,
        total_time,
    )

    return reaction_id, max_val, min_val


def _min_optimal_set_scan_chunk_worker(
    reaction_id_chunk: list[str],
    *,
    model_filepath: str,
    solver_name: str,
    solver_config: SolverConfig,
    nu_witness: dict[str, int],
    z_star: float,
    optimality_slack: float,
    log_level: int = logging.WARNING,
    chunk_index: int = 0,
    total_chunks: int = 1,
    min_scan_strategy: str = "two_pass",
    proof_phase_time_limit_sec: float = 180.0,
    incumbent_phase_time_limit_sec: float = 300.0,
    worker_log_file_template: str | None = None,
    concurrent_mip_count: int = 4,
    scan_label: str = "MIN",
) -> list[tuple[str, str]]:
    """
    MIN scan using MAX ΣNU. Two strategies are supported:

    ``min_scan_strategy = "two_pass"`` (default; legacy behavior)
        Pass 1 (existence): MAX ΣNU with BestObjStop = T (no Cutoff),
            MIPFocus=1, Heuristics=0.5.
            If incumbent obj ≥ T → 'optional'.

        Pass 2 (proof; only if needed): MAX ΣNU with Cutoff = T,
            MIPFocus=3, Heuristics=0.1.
            If status in {cutoff, infeasible, infeasible_or_unbounded}
            OR status == optimal with inc < T OR best_bound < T
            → fixed: witness=1 -> 'always_absent'; witness=0 -> 'always_present'.
            Else → 'undefined'.

        Specialization is the strength: each pass is tuned for one of the
        two possible outcomes. Cost: Pass 2 starts from scratch when Pass 1
        ends inconclusive (the B&B tree is thrown away).

    ``min_scan_strategy = "single_pass"``
        One solve with BOTH BestObjStop = T AND Cutoff = T - 0.5,
        MIPFocus=1, Heuristics=0.5.

        Cutoff = T - 0.5: for integer Σ NU objective this prunes the same
        nodes as Cutoff = T (the only integer below T is T-1, which is
        excluded by both), but the half-integer buffer is robust to LP-
        relaxation numerical noise — an LP bound computed as T - 1e-9 due
        to fuzz won't be falsely pruned.

        Outcomes map directly:
          - inc ≥ T → 'optional'
          - status in {cutoff, infeasible, infeasible_or_unbounded}
            OR optimal with inc < T OR best_bound < T → backbone
          - time_limit / error → 'undefined'

        Trade-off: doesn't throw away B&B work between passes (one tree),
        but uses existence-tuned MIPFocus/Heuristics for both outcomes
        instead of specializing for proof. Net win is empirical and
        depends on the optional-vs-backbone prior in the scan pool.

    ``min_scan_strategy = "proof_first_concurrent"``
        Same two-phase flow as ``proof_first`` (Phase 1 = proof, Phase 2 =
        incumbent if Phase 1 inconclusive), but each phase enables Gurobi's
        ConcurrentMIP=N (default ``concurrent_mip_count=4``). Within a
        phase, Gurobi runs N seeded races of the SAME parameter set on
        ~Threads/N threads each; whichever seed terminates first wins
        that phase.

        Differs from ``"concurrent"`` (which races proof-tuned vs
        incumbent-tuned envs in parallel): here we keep the proof_first
        specialization (MIPFocus=3 for Phase 1, MIPFocus=1 for Phase 2)
        and add seed diversification inside each phase.

        When to prefer over ``proof_first``: when individual probes show
        high run-to-run variance (some unlucky seeds dive into bad
        subtrees and time out). The 4 seeded races bound that variance —
        if any one seed is fast, the phase ends fast.

        When to prefer over ``concurrent``: when most probes are
        backbone (Phase 1 always wins) and you want to keep the
        proof-tuned specialization rather than splitting threads
        between proof and incumbent envs.

        Cost: 4× thread split per phase, so each individual env runs at
        ~30-40% of full-threads-on-one-env performance. The hope is
        the seed variance more than makes up for it on the worst probes.

        Non-deterministic (Gurobi has no deterministic mode for
        concurrent MIP).

    ``min_scan_strategy = "concurrent"``
        ONE solve per probe with TWO Gurobi concurrent environments
        racing internally:

          - Env 0 (proof):     MIPFocus=3, Heuristics=0.1, Cutoff=T-0.5,
                               BestObjStop=T.
          - Env 1 (incumbent): MIPFocus=1, Heuristics=0.5, Cutoff=disabled,
                               BestObjStop=T.

        Gurobi splits the worker's thread budget evenly across the two
        envs (~36 threads each on a 72-thread worker). Whichever env
        terminates first wins; ``model.optimize()`` returns that winner's
        status. Classification logic is identical to ``single_pass``:

          - inc ≥ T → optional (incumbent env hit BestObjStop)
          - cutoff/infeasible/bb<T → backbone (proof env succeeded)
          - time_limit / inconclusive → undefined

        Best when the optional/backbone ratio is ≥ ~15% — the incumbent
        env collapses the long Phase-1 wait that ``proof_first`` pays
        on optionals, while the proof env still catches backbones fast.
        Pays a per-env thread-split penalty (~30-40% of single-env-on-
        full-threads performance per env), so it loses to ``proof_first``
        when backbones dominate at >85%.

        **Non-deterministic.** Concurrent MIP has no deterministic mode
        (Gurobi documents this explicitly) — re-running a notebook
        produces the same classifications but different timings, and
        the set of probes that hit time-limit can differ run-to-run.

    ``min_scan_strategy = "proof_first"``
        Two-pass with REVERSED order — proof phase first, then
        incumbent search if inconclusive.

        Phase 1 (proof, default 180s via ``proof_phase_time_limit_sec``):
            Cutoff=T-0.5, MIPFocus=3, Heuristics=0.1, BestObjStop=T.
            Prunes aggressively from node 1; status=cutoff/infeasible
            classifies as backbone immediately. Heuristics are minimal
            but BestObjStop is still set — if heuristics happen to
            stumble into a qualifying incumbent (rare), exit as optional.

        Phase 2 (incumbent search, default 300s via
        ``incumbent_phase_time_limit_sec``): runs only if Phase 1
        timed out without proving anything. Switch to MIPFocus=1,
        Heuristics=0.5, Cutoff=-1 (off) to find the witness incumbent.
        BestObjStop=T stays set.

        Best when the prior tilts heavily toward backbone (most probes
        infeasible). Phase 1 short-circuits the majority of probes
        without ever running incumbent heuristics. The minority that
        ARE optional pay an extra Phase-1 timeout (≤ 180s) before
        Phase 2 finds the witness in seconds.

        Pessimistic case (mostly optional): each probe pays the full
        Phase-1 budget waiting for cutoff to fire (it never will), then
        Phase-2 finds the incumbent fast. Wall time ≈
        proof_phase_time_limit_sec + ~few-seconds. Pick another
        strategy in that regime.

    Notes:
      • T := z_star - optimality_slack
      • No SolutionLimit is used.
      • Objective is built from witness keys (assumed to cover all NU_*).

    """
    if min_scan_strategy not in (
        "two_pass",
        "single_pass",
        "proof_first",
        "concurrent",
        "proof_first_concurrent",
    ):
        raise ValueError(
            f"min_scan_strategy must be 'two_pass', 'single_pass', "
            f"'proof_first', 'concurrent', or 'proof_first_concurrent', "
            f"got {min_scan_strategy!r}."
        )
    _configure_child_process_logging(log_level, worker_log_file_template)

    start_time = time.time()
    results_chunk: list[tuple[str, str]] = []

    pid = os.getpid()
    chunk_id = f"Chunk-{chunk_index + 1}/{total_chunks}"
    chunk_size = len(reaction_id_chunk)
    first_rxn = reaction_id_chunk[0][:15] if reaction_id_chunk else "empty"

    logger.info(
        "[%s-WORKER-%d] ===== STARTING %s ===== First: %s, Size: %d",
        scan_label,
        pid,
        chunk_id,
        first_rxn,
        chunk_size,
    )

    T = float(z_star) - float(optimality_slack)
    tol = 1e-6
    logger.info(
        "[%s-WORKER-%d] Z*=%.4f, Slack=%.4f, T=Z*-Slack=%.6f",
        scan_label,
        pid,
        z_star,
        optimality_slack,
        T,
    )

    # --- SOLVER SETUP ---
    solver_name_lower = solver_name.lower()
    if solver_name_lower != "gurobi":
        raise ValueError(
            f"MIN feasibility worker currently supports gurobi only, got {solver_name}"
        )
    if not GUROBI_AVAILABLE:
        raise SolverError("Gurobi worker not available.", solver_name="gurobi")

    solver = GurobiInterface()
    solver.build_problem_from_file(model_filepath, config=solver_config)

    try:
        solver.set_parameter("LogToConsole", 0)
        # --- Per-worker thread limit ---
        # Threads per worker: read from solver_config.solver_specific_params
        # if the caller set it explicitly. Two regimes:
        #
        #   - Parallel workers (N processes, default Threads=1 each):
        #     N workers × 1 thread = N total cores. Safe; no oversubscription.
        #
        #   - Sequential workers (1 process, Threads=N each, e.g. via
        #     `_build_witness_sequential_config(N)` in strategy_runners.py):
        #     1 worker × N threads = N total cores. Each individual probe
        #     gets the full thread budget — empirically required for hard
        #     MIN probes that return `undefined` at Threads=1.
        #
        # Defaulting to 1 preserves the historical behaviour for callers
        # that don't set Threads explicitly (the parallel scan path).
        _gp = (solver_config.solver_specific_params or {}).get("gurobi", {})
        _worker_threads = max(1, int(_gp.get("Threads", 1)))
        solver.set_threads(_worker_threads)
        logger.info(
            "[%s-WORKER-%d] Threads per worker = %d (from solver_config).",
            scan_label,
            pid,
            _worker_threads,
        )
        # --- Pass-1 existence params (find any feasible incumbent at T) ---
        # MIPFocus=1 prioritizes incumbent search over bound improvement.
        # Heuristics=0.5 allocates 50% of B&B time to feasibility heuristics
        # (RINS, feasibility pump, sub-MIP) — directly aligned with the
        # "is there ANY feasible point at T" question.
        # Symmetry=2 forces aggressive symmetry detection — metabolic
        # models have lots of isomorphic substructure (isozymes, transport
        # pairs) that produce equivalent B&B branches.
        # Presolve=2 / Cuts=2 tighten the LP relaxation through aggressive
        # bound propagation and cutting planes.
        solver.set_parameter("Symmetry", 2)
        solver.set_parameter("Presolve", 2)
        solver.set_parameter("Cuts", 2)
        solver.set_parameter("BestObjStop", T)  # early stop once ΣNU ≥ T

        if min_scan_strategy == "single_pass":
            # SINGLE PASS: Cutoff=T-0.5 active throughout, existence-tuned
            # MIPFocus/Heuristics for the incumbent fast-path.
            solver.set_parameter("MIPFocus", 1)
            solver.set_parameter("Heuristics", 0.5)
            solver.set_parameter("Cutoff", T - 0.5)
        elif min_scan_strategy == "proof_first":
            # PROOF FIRST: Phase 1 init = proof params. If Phase 1
            # times out, the per-reaction loop swaps to incumbent
            # params for Phase 2.
            solver.set_parameter("MIPFocus", 3)
            solver.set_parameter("Heuristics", 0.1)
            solver.set_parameter("Cutoff", T - 0.5)
        elif min_scan_strategy == "proof_first_concurrent":
            # PROOF FIRST + CONCURRENT seed-diversified races:
            # same Phase-1 proof params, plus ConcurrentMIP=N to run
            # N seeded copies of the same params racing on Threads/N
            # cores each. The per-reaction loop reuses the proof_first
            # branch (Phase 2 swaps to incumbent params); ConcurrentMIP
            # stays set across phases.
            solver.set_parameter("MIPFocus", 3)
            solver.set_parameter("Heuristics", 0.1)
            solver.set_parameter("Cutoff", T - 0.5)
            try:
                solver.set_parameter("ConcurrentMIP", int(concurrent_mip_count))
            except Exception as exc:
                logger.warning(
                    "[%s-WORKER-%d] Could not set ConcurrentMIP=%d (%s); "
                    "falling back to single-strategy proof_first.",
                    scan_label,
                    pid,
                    concurrent_mip_count,
                    exc,
                )
        elif min_scan_strategy == "concurrent":
            # CONCURRENT: don't set MIPFocus / Heuristics / Cutoff on the
            # MODEL — those go on the per-env objects below. Only the
            # SHARED params (Symmetry/Presolve/Cuts/BestObjStop and the
            # Threads count, set above) live on the model, which gives
            # them to both envs at env-creation time.
            pass
        else:
            # TWO PASS (legacy): Pass 1 = existence; Cutoff disabled
            # to protect the optimum, will be set to T in Pass 2.
            solver.set_parameter("MIPFocus", 1)
            solver.set_parameter("Heuristics", 0.5)
            solver.set_parameter("Cutoff", -1)
    except Exception:
        pass

    logger.info(
        "[%s-WORKER-%d] Strategy = %s.",
        scan_label,
        pid,
        min_scan_strategy,
    )
    if min_scan_strategy in ("proof_first", "proof_first_concurrent"):
        logger.info(
            "[%s-WORKER-%d] proof_phase TimeLimit = %.0fs, "
            "incumbent_phase TimeLimit = %.0fs.",
            scan_label,
            pid,
            proof_phase_time_limit_sec,
            incumbent_phase_time_limit_sec,
        )
    if min_scan_strategy == "proof_first_concurrent":
        logger.info(
            "[%s-WORKER-%d] ConcurrentMIP = %d (~%d threads per seeded env per phase).",
            scan_label,
            pid,
            concurrent_mip_count,
            max(1, _worker_threads // max(1, int(concurrent_mip_count))),
        )

    # ----------------------------------------------------------------------
    # Concurrent-env setup (only when strategy == "concurrent")
    # ----------------------------------------------------------------------
    # Gurobi's docs:
    #   "If you want more control over concurrent optimization (e.g., to
    #    choose the exact strategies used for each independent solve), you
    #    can do so by creating two or more concurrent environments. ...
    #    Once these have been created, subsequent optimization calls will
    #    start one independent solve for each concurrent environment you
    #    created."
    # And:
    #   "For MIP, we divide available threads evenly among the independent
    #    solves."
    #
    # So the recipe is:
    #   1. Set common params on the MODEL (Threads, BestObjStop, Cuts, etc.)
    #      — already done above. They're inherited at env creation.
    #   2. Create the envs via getConcurrentEnv(i).
    #   3. Set per-env params (MIPFocus, Heuristics, Cutoff) DIFFERENTLY.
    #   4. solver.optimize() races them; first finisher wins; model.status
    #      reflects the winner.
    #
    # We reach into solver._solver_problem (the underlying gurobipy.Model)
    # because stoika's GurobiInterface doesn't yet expose
    # getConcurrentEnv. The worker is gurobi-specific anyway (the
    # GUROBI_AVAILABLE check above bails on cplex).
    if min_scan_strategy == "concurrent":
        try:
            gp_model = solver._solver_problem  # underlying gurobipy.Model
            env_proof = gp_model.getConcurrentEnv(0)
            env_proof.setParam("MIPFocus", 3)
            env_proof.setParam("Heuristics", 0.1)
            env_proof.setParam("Cutoff", T - 0.5)
            # BestObjStop already inherited from model. Re-assert defensively
            # in case InheritParams gets set differently elsewhere.
            env_proof.setParam("BestObjStop", T)

            env_incumbent = gp_model.getConcurrentEnv(1)
            env_incumbent.setParam("MIPFocus", 1)
            env_incumbent.setParam("Heuristics", 0.5)
            env_incumbent.setParam("Cutoff", -1)  # disabled (Gurobi sentinel)
            env_incumbent.setParam("BestObjStop", T)

            logger.info(
                "[%s-WORKER-%d] Concurrent envs ready: "
                "env0=proof (MIPFocus=3, Heuristics=0.1, Cutoff=T-0.5), "
                "env1=incumbent (MIPFocus=1, Heuristics=0.5, Cutoff=off). "
                "Threads split ~%d per env.",
                scan_label,
                pid,
                max(1, _worker_threads // 2),
            )
        except Exception as exc:
            # If getConcurrentEnv isn't available for any reason, fall
            # back to behaving like single_pass on the same model.
            logger.warning(
                "[%s-WORKER-%d] Could not configure concurrent envs (%s); "
                "falling back to single_pass parameters.",
                scan_label,
                pid,
                exc,
            )
            try:
                solver.set_parameter("MIPFocus", 1)
                solver.set_parameter("Heuristics", 0.5)
                solver.set_parameter("Cutoff", T - 0.5)
            except Exception:
                pass

    logger.info(
        "[%s-CHUNK] start %d reactions (first=%s)",
        scan_label,
        len(reaction_id_chunk),
        reaction_id_chunk[0] if reaction_id_chunk else "<none>",
    )

    # Warm start from witness (best effort)
    try:
        solver.set_warm_start({f"NU_{k}": float(v) for k, v in nu_witness.items()})
    except Exception:
        pass

    # Objective: MAX Σ NU over all NU variables (witness keys cover all NU).
    # Fail-loud (no skip_missing): with the LP-format serialisation in
    # choose_optimal_model_format the worker reads the same variable
    # names the master wrote, so a missing NU_<rid> here means a real
    # mismatch (master/worker out of sync) — better to crash the chunk
    # than to silently drop terms. The skip_missing API on
    # set_objective_from_dict is retained for callers that genuinely
    # work with a superset (none in the current MIN-scan path).
    solver.set_objective_from_dict(
        {f"NU_{k}": 1.0 for k in nu_witness}, direction="max"
    )

    # snapshot 4 of the transport chain: the model as this worker loaded it,
    # before any probe has touched it.  Does nothing unless the dump is enabled.
    dump_probe_state(
        solver, label=scan_label, pid=pid, rid="", phase="worker_loaded",
        model_filepath=model_filepath, chunk=chunk_id,
        chunk_reactions=list(reaction_id_chunk), z_star=z_star,
        optimality_slack=optimality_slack,
        witness_ones=sorted(k for k, v in nu_witness.items() if int(v) == 1),
        witness_zeros=sorted(k for k, v in nu_witness.items() if int(v) == 0),
    )

    counts = {"always_present": 0, "always_absent": 0, "optional": 0, "undefined": 0}
    log_interval = max(1, chunk_size // 10)
    last_log_time = start_time

    def _get_best_bound_safe(solver_obj, sol_obj) -> float | None:
        """Upper bound for MAX; try solution attribute then solver interface."""
        try:
            bb = getattr(sol_obj, "best_bound", None)
            if bb is not None:
                return float(bb)
        except Exception:
            pass
        try:
            if hasattr(solver_obj, "get_best_bound"):
                return float(solver_obj.get_best_bound())
        except Exception:
            pass
        return None

    # Accept statuses that indicate we have an incumbent hitting/qualifying the threshold.
    # See analysis/utils.py:31-37 for the post-2026-05-13 relabel — "time_limit_feasible"
    # is the with-incumbent variant of TimeLimit; bare "time_limit" means no incumbent.
    SUCCESS_STATUSES = (
        "optimal",
        "feasible",
        "suboptimal",
        "time_limit_feasible",
        "objective_limit",
    )

    for idx, rid in enumerate(reaction_id_chunk, 1):
        nu_star = int(nu_witness.get(rid, 0))  # 0 or 1 in witness
        force_val = 1 - nu_star  # test the opposite value
        cname = f"FIX_NU_{rid}"

        # Periodic progress log
        current_time = time.time()
        if (
            idx % log_interval == 0
            or idx == chunk_size
            or (current_time - last_log_time) >= 5.0
        ):
            elapsed = current_time - start_time
            rate = idx / elapsed if elapsed > 0 else 0
            eta = (chunk_size - idx) / rate if rate > 0 else 0
            logger.info(
                "[%s-WORKER-%d] %s: %d/%d (%.1f%%) | %.2f rxn/s | ETA: %.1fs | "
                "Present:%d Absent:%d Optional:%d Undefined:%d",
                scan_label,
                pid,
                chunk_id,
                idx,
                chunk_size,
                (idx / chunk_size) * 100.0,
                rate,
                eta,
                counts["always_present"],
                counts["always_absent"],
                counts["optional"],
                counts["undefined"],
            )
            last_log_time = current_time

        # Pin NU_rid to opposite of witness: NU_rid = force_val
        solver.add_constraint(
            name=cname,
            expression_map={f"NU_{rid}": 1.0},
            lb=float(force_val),
            ub=float(force_val),
            update_problem=True,
        )

        # ----- Add the per-probe activity-witness for THIS reaction -----
        # Master MILP no longer carries activity-witness globally; it's
        # added per-probe to keep the ε=1e-8 coefficient out of the
        # MILP's main LP relaxation. Two constraints at most per probe,
        # cleaned up in every exit path below.
        _wit_names = _add_per_probe_activity_witness(solver, rid)

        if min_scan_strategy == "concurrent":
            # =========================================================
            # CONCURRENT: 2 envs (proof + incumbent) racing internally.
            # One model.optimize() call; whichever env terminates first
            # wins. model.status reflects the winner. Same classification
            # logic as single_pass — Gurobi handles the parallelism.
            # =========================================================
            try:
                sol = solver.optimize()
                st = (getattr(sol, "status", "") or "").lower()
                inc = getattr(sol, "objective_value", None)
                bb = _get_best_bound_safe(solver, sol)
            except Exception as e:
                logger.debug(
                    "[%s-WORKER-%d] Solve(Concurrent) failed for %s: %s",
                    scan_label,
                    pid,
                    rid,
                    e,
                )
                st, inc, bb = "error", None, None

            if (inc is not None) and (inc >= T - tol) and st in SUCCESS_STATUSES:
                cls = "optional"
            elif (
                absence_status_certifies(st)
                or (st == "optimal" and (inc is None or inc < T - tol))
                or (bb is not None and bb < T - tol)
            ):
                cls = "always_absent" if nu_star == 1 else "always_present"
            else:
                cls = "undefined"
                logger.debug(
                    "[%s-WORKER-%d] %s: inconclusive concurrent race "
                    "(st=%s, inc=%s, bb=%s | T=%.6f)",
                    scan_label,
                    pid,
                    rid,
                    st,
                    str(inc),
                    str(bb),
                    T,
                )

            counts[cls] += 1
            results_chunk.append((rid, cls))
            _remove_per_probe_activity_witness(solver, _wit_names)
            remove_constraint_or_report(solver, cname)
            continue

        if min_scan_strategy in ("proof_first", "proof_first_concurrent"):
            # =========================================================
            # PROOF FIRST: Phase 1 = proof, Phase 2 = incumbent.
            # proof_first_concurrent additionally has ConcurrentMIP=N
            # set on the model (init), so each phase's solve runs N
            # seeded races at ~Threads/N cores each. The per-reaction
            # logic is otherwise identical.
            # =========================================================
            # ----- PHASE 1: PROOF (Cutoff=T-0.5, MIPFocus=3) -----
            try:
                solver.set_parameter("TimeLimit", float(proof_phase_time_limit_sec))
                # Phase 1 params already set in init (or restored at the end
                # of the previous reaction's Phase 2). Re-assert for safety.
                solver.set_parameter("MIPFocus", 3)
                solver.set_parameter("Heuristics", 0.1)
                solver.set_parameter("Cutoff", T - 0.5)
            except Exception:
                pass

            try:
                sol1 = solver.optimize()
                st1 = (getattr(sol1, "status", "") or "").lower()
                inc1 = getattr(sol1, "objective_value", None)
                bb1 = _get_best_bound_safe(solver, sol1)
            except Exception as e:
                logger.debug(
                    "[%s-WORKER-%d] Solve(ProofFirst-P1) failed for %s: %s",
                    scan_label,
                    pid,
                    rid,
                    e,
                )
                st1, inc1, bb1 = "error", None, None

            # Backbone proof from Phase 1 — most common outcome on a
            # backbone-heavy scan pool. Exit fast.
            if (
                absence_status_certifies(st1)
                or (st1 == "optimal" and (inc1 is None or inc1 < T - tol))
                or (bb1 is not None and bb1 < T - tol)
            ):
                cls = "always_absent" if nu_star == 1 else "always_present"
                counts[cls] += 1
                results_chunk.append((rid, cls))
                _remove_per_probe_activity_witness(solver, _wit_names)
                remove_constraint_or_report(solver, cname)
                continue

            # Rare: Phase 1 stumbled into a qualifying incumbent despite
            # MIPFocus=3 / low heuristics. Take it.
            if (inc1 is not None) and (inc1 >= T - tol) and st1 in SUCCESS_STATUSES:
                cls = "optional"
                counts[cls] += 1
                results_chunk.append((rid, cls))
                _remove_per_probe_activity_witness(solver, _wit_names)
                remove_constraint_or_report(solver, cname)
                continue

            # ----- PHASE 2: INCUMBENT (Cutoff=-1, MIPFocus=1) -----
            try:
                solver.set_parameter("TimeLimit", float(incumbent_phase_time_limit_sec))
                solver.set_parameter("MIPFocus", 1)
                solver.set_parameter("Heuristics", 0.5)
                solver.set_parameter("Cutoff", -1)
                # BestObjStop = T stays set
            except Exception:
                pass

            try:
                sol2 = solver.optimize()
                st2 = (getattr(sol2, "status", "") or "").lower()
                inc2 = getattr(sol2, "objective_value", None)
                bb2 = _get_best_bound_safe(solver, sol2)
            except Exception as e:
                logger.debug(
                    "[%s-WORKER-%d] Solve(ProofFirst-P2) failed for %s: %s",
                    scan_label,
                    pid,
                    rid,
                    e,
                )
                st2, inc2, bb2 = "error", None, None
            finally:
                # Restore Phase 1 params for the NEXT reaction's Phase 1
                # (proof). Without this, the next reaction would inherit
                # Phase 2's incumbent-search params.
                try:
                    solver.set_parameter("MIPFocus", 3)
                    solver.set_parameter("Heuristics", 0.1)
                    solver.set_parameter("Cutoff", T - 0.5)
                except Exception:
                    pass

            if (inc2 is not None) and (inc2 >= T - tol) and st2 in SUCCESS_STATUSES:
                cls = "optional"
            elif (
                absence_status_certifies(st2)
                or (st2 == "optimal" and (inc2 is None or inc2 < T - tol))
                or (bb2 is not None and bb2 < T - tol)
            ):
                cls = "always_absent" if nu_star == 1 else "always_present"
            else:
                cls = "undefined"
                logger.debug(
                    "[%s-WORKER-%d] %s: still inconclusive after proof_first "
                    "Phase 2 (st1=%s, inc1=%s, bb1=%s | st2=%s, inc2=%s, bb2=%s | T=%.6f)",
                    scan_label,
                    pid,
                    rid,
                    st1,
                    str(inc1),
                    str(bb1),
                    st2,
                    str(inc2),
                    str(bb2),
                    T,
                )

            counts[cls] += 1
            results_chunk.append((rid, cls))
            _remove_per_probe_activity_witness(solver, _wit_names)
            remove_constraint_or_report(solver, cname)
            continue

        if min_scan_strategy == "single_pass":
            # =========================================================
            # SINGLE PASS: BestObjStop = T AND Cutoff = T - 0.5 together.
            # =========================================================
            try:
                sol = solver.optimize()
                st = (getattr(sol, "status", "") or "").lower()
                inc = getattr(sol, "objective_value", None)
                bb = _get_best_bound_safe(solver, sol)
            except Exception as e:
                logger.debug(
                    "[%s-WORKER-%d] Solve(SinglePass) failed for %s: %s",
                    scan_label,
                    pid,
                    rid,
                    e,
                )
                st, inc, bb = "error", None, None

            if (inc is not None) and (inc >= T - tol) and st in SUCCESS_STATUSES:
                cls = "optional"
            elif (
                absence_status_certifies(st)
                or (st == "optimal" and (inc is None or inc < T - tol))
                or (bb is not None and bb < T - tol)
            ):
                cls = "always_absent" if nu_star == 1 else "always_present"
            else:
                cls = "undefined"
                logger.debug(
                    "[%s-WORKER-%d] %s: inconclusive single-pass "
                    "(st=%s, inc=%s, bb=%s | T=%.6f)",
                    scan_label,
                    pid,
                    rid,
                    st,
                    str(inc),
                    str(bb),
                    T,
                )

            counts[cls] += 1
            results_chunk.append((rid, cls))

            _remove_per_probe_activity_witness(solver, _wit_names)
            remove_constraint_or_report(solver, cname)
            continue

        # =============================================================
        # TWO PASS (legacy default).
        # =============================================================
        # -------- PASS 1: existence (BestObjStop = T, no Cutoff) --------
        #
        # Per-probe TimeLimit gap (2026-05-17 audit): the legacy two_pass
        # branch did not set TimeLimit before `solver.optimize()`, so each
        # probe could inherit a 7200 s default (DEFAULT_MILP_CONFIG) or, in the
        # presence of LP-relaxation pathologies, run effectively unbounded
        # — observed: individual probes stalling for 15+ hours during a
        # 2375-reaction scan on iML1515, while the proof_first / concurrent
        # branches (which DO set TimeLimit) finished cleanly. Apply the same
        # per-phase TimeLimit semantics here so the default strategy is
        # safe: Pass 1 is "existence" (incumbent search) → use
        # ``incumbent_phase_time_limit_sec``; Pass 2 is "proof" (cutoff /
        # infeasibility) → use ``proof_phase_time_limit_sec``.
        try:
            solver.set_parameter("TimeLimit", float(incumbent_phase_time_limit_sec))
        except Exception:
            pass

        dump_probe_state(solver, label=scan_label, pid=pid, rid=rid,
                         phase="two_pass_p1_before", probe_index=idx,
                         witness_value=nu_star, forced_to=force_val, T=T,
                         tol=tol, chunk=chunk_id)

        try:
            sol1 = solver.optimize()
            st1 = (getattr(sol1, "status", "") or "").lower()
            inc1 = getattr(sol1, "objective_value", None)  # incumbent
            bb1 = _get_best_bound_safe(solver, sol1)  # best bound (upper bound for MAX)
        except Exception as e:
            logger.debug(
                "[%s-WORKER-%d] Solve(Pass1) failed for %s: %s", scan_label, pid, rid, e
            )
            st1, inc1, bb1 = "error", None, None
        dump_probe_state(solver, label=scan_label, pid=pid, rid=rid,
                         phase="two_pass_p1_after", probe_index=idx,
                         status=st1, incumbent=inc1, best_bound=bb1)

        # --- Classification after PASS 1 ---
        if (inc1 is not None) and (inc1 >= T - tol) and st1 in SUCCESS_STATUSES:
            # Found a qualifying incumbent inside the optimal set → optional
            cls = "optional"
            counts[cls] += 1
            results_chunk.append((rid, cls))

            # Remove the temporary constraint and continue
            _remove_per_probe_activity_witness(solver, _wit_names)
            remove_constraint_or_report(solver, cname)
            continue

        # Immediate negative proof cases already after pass 1
        immediate_negative = (
            absence_status_certifies(st1)
            or (st1 == "optimal" and (inc1 is None or inc1 < T - tol))
            or (bb1 is not None and bb1 < T - tol)
        )
        if immediate_negative:
            cls = "always_absent" if nu_star == 1 else "always_present"
            counts[cls] += 1
            results_chunk.append((rid, cls))

            _remove_per_probe_activity_witness(solver, _wit_names)
            remove_constraint_or_report(solver, cname)
            continue

        # -------- PASS 2: proof attempt (Cutoff = T, MIPFocus=3) --------
        try:
            # Tighten for proof: focus on bounds, reduce heuristics; add Cutoff
            solver.set_parameter("TimeLimit", float(proof_phase_time_limit_sec))
            solver.set_parameter("MIPFocus", 3)
            solver.set_parameter("Heuristics", 0.1)
            solver.set_parameter("Cutoff", T)  # prune nodes that can't reach T
            # BestObjStop = T can stay set

            dump_probe_state(solver, label=scan_label, pid=pid, rid=rid,
                             phase="two_pass_p2_before", probe_index=idx,
                             witness_value=nu_star, forced_to=force_val, T=T,
                             tol=tol, chunk=chunk_id)
            sol2 = solver.optimize()
            st2 = (getattr(sol2, "status", "") or "").lower()
            inc2 = getattr(sol2, "objective_value", None)
            bb2 = _get_best_bound_safe(solver, sol2)
        except Exception as e:
            logger.debug(
                "[%s-WORKER-%d] Solve(Pass2) failed for %s: %s", scan_label, pid, rid, e
            )
            st2, inc2, bb2 = "error", None, None
        finally:
            # Restore Pass-1 params for the next reaction's Pass 1 (we want
            # MIPFocus=1 / Heuristics=0.5 — the existence-search defaults
            # configured at the top of this function — NOT the global
            # Gurobi defaults of MIPFocus=0 / Heuristics=0.05 which would
            # negate the tuning).
            try:
                solver.set_parameter("Cutoff", -1)
                solver.set_parameter("MIPFocus", 1)
                solver.set_parameter("Heuristics", 0.5)
            except Exception:
                pass

        # --- Classification after PASS 2 ---
        #
        # This is the site where a CUTOFF was previously accepted as an
        # absence certificate.  Pass 2 sets Cutoff = T (:2552 in the
        # pre-2026-09-14 file) while the acceptance test below is
        # ``inc2 >= T - tol``, so a witness in [T - tol, T) was pruned by the
        # cutoff and would have been accepted by the classifier.  The verdict
        # now rests on a real certificate, and a pruned status triggers one
        # clean re-solve with the cutoff removed.  The Pass-2 ``finally`` above
        # has already restored the model's parameters, so the re-solve poses
        # the same query with the same constraints still attached.
        _v2 = negative_verdict(
            solver, status=st2, incumbent=inc2, best_bound=bb2, T=T, tol=tol,
            time_limit=float(proof_phase_time_limit_sec),
            get_bound=_get_best_bound_safe, label=scan_label, pid=pid,
            rid=rid, success_statuses=SUCCESS_STATUSES)
        if _v2 == "negative":
            cls = "always_absent" if nu_star == 1 else "always_present"
        elif _v2 == "positive" or (
                (inc2 is not None) and (inc2 >= T - tol)
                and st2 in SUCCESS_STATUSES):
            # Either pass-2 heuristics stumbled on a qualifying incumbent, or
            # the clean re-solve found one that the cutoff had pruned.
            cls = "optional"
        else:
            cls = "undefined"
            logger.debug(
                "[%s-WORKER-%d] %s: still inconclusive after Pass2 "
                "(st1=%s, inc1=%s, bb1=%s | st2=%s, inc2=%s, bb2=%s | T=%.6f)",
                scan_label,
                pid,
                rid,
                st1,
                str(inc1),
                str(bb1),
                st2,
                str(inc2),
                str(bb2),
                T,
            )

        counts[cls] += 1
        results_chunk.append((rid, cls))

        # Remove the temporary constraint
        _remove_per_probe_activity_witness(solver, _wit_names)
        remove_constraint_or_report(solver, cname)

    # Final summary
    elapsed = time.time() - start_time
    rate = chunk_size / elapsed if elapsed > 0 else 0.0

    logger.info("[%s-WORKER-%d] ===== COMPLETED %s =====", scan_label, pid, chunk_id)
    logger.info(
        "[%s-WORKER-%d] Time: %.2fs (%.2f rxn/s) | "
        "Present=%d Absent=%d Optional=%d Undefined=%d",
        scan_label,
        pid,
        elapsed,
        rate,
        counts["always_present"],
        counts["always_absent"],
        counts["optional"],
        counts["undefined"],
    )

    # Safety: clear BestObjStop so it doesn't leak into future solves in this process
    try:
        solver.set_parameter("BestObjStop", None)
    except Exception:
        pass

    return results_chunk


def _run_pool_prepass(
    *,
    model_filepath: str,
    solver_name: str,
    solver_config: SolverConfig,
    nu_witness: dict[str, int],
    z_star: float,
    optimality_slack: float,
    fixed_present_ids: set[str],
    fixed_absent_ids: set[str],
    undefined_ids: set[str],
    pool_size: int = 100,
    pool_time_limit_sec: float = 120.0,
    log_level: int = logging.WARNING,
    scan_label: str = "MIN",
) -> dict[str, str]:
    """
    Pool-mining prepass: classify undefined reactions via solution-pool witnesses.

    Runs **one** MILP with Gurobi's solution-pool features
    (``PoolSearchMode=2``, ``PoolSolutions=N``, ``PoolGap=1e-4``,
    ``MIPGap=0``) to systematically enumerate up to N cardinality-optimal
    MOPHU witnesses, then mines the pool: any undefined reaction `r`
    whose `NU_r` takes both 0 and 1 across pool solutions is provably
    **optional** (each pool entry is a valid MOPHU witness at Σ NU = Z*,
    and we have a witness for each NU value).

    Empirically very effective on iML1515-class TFBA: a single 60–120 s pool
    solve typically classifies 30–80 % of the undefined set without a
    single per-reaction MILP. Reactions not classified here remain
    undefined and are passed through to the per-reaction probe loop.

    Pool-completeness diagnostic
    ----------------------------
    After the solve, we log ``SolCount``, ``PoolObjBound`` and a derived
    ``pool_complete`` flag. Per Gurobi docs, ``PoolObjBound`` is the
    objective bound on UNDISCOVERED solutions; for a maximisation the
    pool is complete (= the entries we have are the n-best) iff
    ``PoolObjBound <= Z*`` (modulo float epsilon). ``pool_complete=False``
    is OK for our use case — every retained entry is still a valid Σ NU
    = Z* witness — but it's surfaced in the log so the caller can decide
    whether to rerun with larger ``PoolSolutions``.

    Returns
    -------
    dict[str, str]
        ``{reaction_id: "optional"}`` for reactions classified via pool
        mining. Reactions not in this dict still need the per-reaction
        probe.

    Notes
    -----
    - Gurobi-only. Falls back to empty dict for other solvers (CPLEX has
      a similar pool API but isn't wired here yet — add later if needed).
    - Pool mining is a **witness-only** classifier. It can prove a
      reaction is `optional` (witnesses for both states found) but cannot
      prove `always_present` / `always_absent` (absence of opposite-state
      witness in the pool isn't proof — even with PoolSearchMode=2 we may
      have stopped at PoolSolutions or TimeLimit before exhausting the
      space).
    - The cardinality MILP retains its full hardness; pool mode just
      asks Gurobi to retain more incumbent solutions during search,
      which is cheap.

    """
    _configure_child_process_logging(log_level)

    if solver_name.lower() != "gurobi":
        logger.warning(
            "[POOL-PREPASS] Skipping: pool mining is gurobi-only (got "
            "solver=%s); per-reaction probe will run on the full "
            "undefined set.",
            solver_name,
        )
        return {}
    if not GUROBI_AVAILABLE:
        logger.warning("[POOL-PREPASS] gurobipy not available; skipping.")
        return {}
    if not undefined_ids:
        return {}

    import gurobipy as gp
    from gurobipy import GRB

    pid = os.getpid()
    t0 = time.time()
    T = float(z_star) - float(optimality_slack)

    logger.info(
        "[%s-POOL-PREPASS-%d] Mining %d optimal-witness solutions over %d "
        "undefined reactions (T=%.2f, time_limit=%.0fs)...",
        scan_label,
        pid,
        pool_size,
        len(undefined_ids),
        T,
        pool_time_limit_sec,
    )

    try:
        with gp.Env(empty=True) as env:
            env.setParam("OutputFlag", 0)
            env.setParam("NodefileStart", 0.5)
            env.setParam("NodefileDir", "/tmp")
            env.start()

            m = gp.read(model_filepath, env=env)

            # Apply ALL config fields (both agnostic + gurobi-specific)
            # via SolverConfig.get_solver_params, NOT just the
            # solver_specific_params dict. The agnostic fields
            # (lp_feasibility_tolerance, milp_integer_feasibility_tolerance,
            # numeric_emphasis_level, milp_gap_relative, etc.) translate
            # to Gurobi params (FeasibilityTol, IntFeasTol, NumericFocus,
            # MIPGap, etc.) and matter for parity with the master witness
            # solve. Iterating over only solver_specific_params drops
            # those translations and lets Gurobi's defaults take over —
            # which is exactly the divergence we hit.
            try:
                _params_to_set = solver_config.get_solver_params(
                    solver_name="gurobi", is_milp=True
                )
            except Exception:
                _params_to_set = (solver_config.solver_specific_params or {}).get(
                    "gurobi", {}
                )
            for k, v in _params_to_set.items():
                if k == "OutputFlag":
                    continue
                try:
                    m.setParam(k, v)
                except gp.GurobiError as e:
                    logger.warning(
                        "[%s-POOL-PREPASS-%d] Could not set param %s=%r: %s",
                        scan_label,
                        pid,
                        k,
                        v,
                        e,
                    )

            # Pool-specific Threads override: pool prepass is sequential
            # (one MILP, all available cores), independent of the
            # parallel-pool per-worker quota the caller's config might
            # have pinned. Use the full machine budget regardless.
            try:
                from stoika.utils.threads import (
                    get_sequential_thread_budget,
                )

                m.setParam("Threads", int(get_sequential_thread_budget()))
            except Exception:
                pass

            # Globally fix already-classified reactions so pool only
            # explores the optimal-set polytope on the remaining choices.
            for rid in fixed_present_ids:
                v = m.getVarByName(f"NU_{rid}")
                if v is not None:
                    v.lb = 0.0
                    v.ub = 0.0
            for rid in fixed_absent_ids:
                v = m.getVarByName(f"NU_{rid}")
                if v is not None:
                    v.lb = 1.0
                    v.ub = 1.0

            # Objective: max Σ NU (cardinality) — same as the master
            # MILP. Pool will only retain solutions at this optimum
            # (PoolGap below).
            nu_vars = []
            for k in nu_witness:
                v = m.getVarByName(f"NU_{k}")
                if v is not None:
                    nu_vars.append(v)
            if not nu_vars:
                logger.warning(
                    "[%s-POOL-PREPASS-%d] No NU_ variables found in model; "
                    "skipping prepass.",
                    scan_label,
                    pid,
                )
                return {}
            m.setObjective(gp.LinExpr([1.0] * len(nu_vars), nu_vars), GRB.MAXIMIZE)

            # Diagnostic: log the active Gurobi parameters so we can
            # compare against the master witness solve's parameter
            # snapshot in the persistent_scan log. Two different Gurobi
            # configs solving "the same" MILP can produce different
            # optimal values when one config exploits aggressive
            # presolve / numeric focus / cutting-plane settings that
            # interact badly with the activity-witness epsilon
            # constraints (ε = 1e-8 with FeasibilityTol = 1e-9 — only
            # 10× of margin, tight enough that heuristic params
            # matter).
            try:
                _params_snapshot = {
                    k: m.getParamInfo(k)[2]
                    for k in (
                        "Presolve",
                        "NumericFocus",
                        "MIPFocus",
                        "Cuts",
                        "FeasibilityTol",
                        "IntFeasTol",
                        "OptimalityTol",
                        "MIPGap",
                        "Threads",
                        "Seed",
                        "IntegralityFocus",
                    )
                }
                logger.info(
                    "[%s-POOL-PREPASS-%d] Gurobi params: %s",
                    scan_label,
                    pid,
                    _params_snapshot,
                )
            except Exception:
                pass

            # Pool config:
            #   PoolSearchMode=2 — *systematic* search for the n best
            #     distinct solutions. Mode 1 only retains incumbents
            #     Gurobi happens to find during the regular B&B walk;
            #     when the master MILP solves to optimality fast (e.g.
            #     0.9 s on the iML1515 perturbation case), mode 1
            #     terminates with just 2-3 retained solutions and no
            #     witnesses to mine. Mode 2 keeps searching after
            #     proving optimality to enumerate up to PoolSolutions
            #     distinct optimal alternatives — much more useful for
            #     witness mining at the cost of additional wall time.
            #   PoolGap=1e-4    — keep only solutions within numerical
            #     tolerance of the optimum; on integer cardinality this
            #     means same Z*.
            #   PoolSolutions=N — cap on how many pool entries are kept.
            m.setParam("PoolSearchMode", 2)
            m.setParam("PoolSolutions", int(pool_size))
            m.setParam("PoolGap", 1e-4)
            # MIPGap=0 explicitly for PoolSearchMode=2 — see the
            # equivalent comment in persistent_scan.py's master+pool
            # block. Gurobi best practice for unambiguous n-best
            # semantics; on integer-cardinality MIPs the integer step
            # gap dominates so this is effectively without effect vs 1e-6,
            # but the explicit pin matches the documented contract.
            m.setParam("MIPGap", 0.0)
            m.setParam("TimeLimit", float(pool_time_limit_sec))

            # Warm start from witness — gives the pool a head start.
            for k, v in nu_witness.items():
                gv = m.getVarByName(f"NU_{k}")
                if gv is not None:
                    try:
                        gv.Start = float(v)
                    except gp.GurobiError:
                        pass

            m.update()
            m.optimize()

            n_sols = m.SolCount
            best_obj = m.ObjVal if n_sols > 0 else None
            # PoolObjBound diagnostic — see persistent_scan.py for the
            # full rationale. Tells us whether the pool enumeration is
            # complete (pool_complete=True iff every undiscovered
            # solution is no better than Z*).
            try:
                _pool_obj_bound = float(m.PoolObjBound)
            except gp.GurobiError:
                _pool_obj_bound = float("nan")
            _z = float(best_obj) if best_obj is not None else float("nan")
            _pool_complete = best_obj is not None and _pool_obj_bound <= _z + 1e-9
            logger.info(
                "[%s-POOL-PREPASS-%d] Search done in %.1fs | status=%d | "
                "SolCount=%d | best_obj=%s | PoolObjBound=%.4f | "
                "pool_complete=%s",
                scan_label,
                pid,
                time.time() - t0,
                m.Status,
                n_sols,
                f"{best_obj:.4f}" if best_obj is not None else "None",
                _pool_obj_bound,
                _pool_complete,
            )

            if n_sols == 0:
                return {}

            # Mine each retained solution: for each undefined reaction,
            # collect the set of NU values seen across pool entries.
            # An optimal pool entry has Σ NU >= T; keep only those.
            states_per_rid: dict[str, set[int]] = {rid: set() for rid in undefined_ids}
            kept = 0
            for s_idx in range(n_sols):
                m.Params.SolutionNumber = s_idx
                pool_obj = m.PoolObjVal
                if pool_obj < T - 0.5:
                    continue
                kept += 1
                for rid in undefined_ids:
                    v = m.getVarByName(f"NU_{rid}")
                    if v is None:
                        continue
                    try:
                        states_per_rid[rid].add(int(round(v.Xn)))
                    except gp.GurobiError:
                        pass

            results: dict[str, str] = {}
            for rid, states in states_per_rid.items():
                if 0 in states and 1 in states:
                    results[rid] = "optional"

            logger.info(
                "[%s-POOL-PREPASS-%d] Mined %d / %d optimal pool entries; "
                "classified %d / %d undefined → optional. "
                "(%d still need per-reaction probe.)",
                scan_label,
                pid,
                kept,
                n_sols,
                len(results),
                len(undefined_ids),
                len(undefined_ids) - len(results),
            )
            return results
    except gp.GurobiError as e:
        logger.warning(
            "[%s-POOL-PREPASS-%d] Gurobi error (%s); skipping prepass.",
            scan_label,
            pid,
            e,
        )
        return {}
    except Exception as e:
        logger.warning(
            "[%s-POOL-PREPASS-%d] Unexpected error (%s); skipping prepass.",
            scan_label,
            pid,
            e,
            exc_info=True,
        )
        return {}


def _run_directed_batch_witness(
    *,
    model_filepath: str,
    solver_name: str,
    solver_config: SolverConfig,
    nu_witness: dict[str, int],
    z_star: float,
    optimality_slack: float,
    fixed_present_ids: set[str],
    fixed_absent_ids: set[str],
    undefined_ids: set[str],
    time_limit_per_direction_sec: float = 60.0,
    log_level: int = logging.WARNING,
    scan_label: str = "MIN",
) -> dict[str, str]:
    """
    Directed batch-witness sub-phase for Phase 1-REFINE.

    Runs **two** MOPHU MILPs (one per direction) over the *undefined* set
    to mine optional classifications without per-reaction probing:

      * Solve A — secondary objective ``max Σ_{r ∈ undefined} NU_r``,
        constrained to the optimal-cardinality polytope (``Σ NU ≥ T``).
        Any undefined reaction with ``NU_r = 1`` in the resulting witness
        has an "absent witness".

      * Solve B — secondary objective ``max Σ_{r ∈ undefined} (1 − NU_r)``
        (equivalently ``min Σ_{r ∈ undefined} NU_r``), same polytope.
        Any undefined reaction with ``NU_r = 0`` here has a "present
        witness".

    Reactions with **both** witnesses are provably ``optional`` (a valid
    optimal-cardinality MOPHU exists with that reaction inactive AND
    another with it active — the definition of optional).

    Complementary to the pool prepass (``_run_pool_prepass``):

      * Pool prepass mines **enumerated** alternative optima — wide net
        but no targeting; if Gurobi happens not to flip a particular
        reaction across pool entries, it stays undefined.
      * Directed batch witness **explicitly maximises diversity** on the
        undefined set — guaranteed to flip every reaction that *can* be
        flipped while staying optimal.

    Empirically the directed solves classify the long tail of
    LP-relaxation-loose reactions (lipid combinatorics, alternative
    carbon entry points) that the pool happens to miss because Gurobi
    converges on a "favourite" sub-region of the optimal polytope.
    Two MILPs is far cheaper than per-reaction probes for the same
    classifications.

    Returns
    -------
    dict[str, str]
        ``{reaction_id: "optional"}`` for reactions classified via
        directed witnesses (intersection of NU=1 in Solve A and NU=0 in
        Solve B). Reactions not in this dict still need the per-reaction
        probe.

    Notes
    -----
    - Gurobi-only (mirrors ``_run_pool_prepass``).
    - The objective is ONLY over the undefined-set NU variables —
      restricting the secondary objective to the unresolved subset keeps
      Gurobi's effort focused where it matters and avoids fighting
      already-classified reactions.
    - A solve that hits the time limit without provable optimality is
      still useful: any feasible MOPHU witness it returns is on the
      optimal-cardinality polytope (enforced by ``Σ NU ≥ T``), so
      flips it produces are valid classifications.

    """
    _configure_child_process_logging(log_level)

    if solver_name.lower() != "gurobi":
        logger.warning(
            "[BATCH-WITNESS] Skipping: directed batch witness is gurobi-only "
            "(got solver=%s); per-reaction probe will run on the full "
            "undefined set.",
            solver_name,
        )
        return {}
    if not GUROBI_AVAILABLE:
        logger.warning("[BATCH-WITNESS] gurobipy not available; skipping.")
        return {}
    if not undefined_ids:
        return {}

    import gurobipy as gp
    from gurobipy import GRB

    pid = os.getpid()
    t0 = time.time()
    T = float(z_star) - float(optimality_slack)

    logger.info(
        "[%s-BATCH-WITNESS-%d] Two-direction witness mining over %d undefined "
        "reactions (T=%.2f, time_limit=%.0fs/direction)...",
        scan_label,
        pid,
        len(undefined_ids),
        T,
        time_limit_per_direction_sec,
    )

    try:
        with gp.Env(empty=True) as env:
            env.setParam("OutputFlag", 0)
            env.setParam("NodefileStart", 0.5)
            env.setParam("NodefileDir", "/tmp")
            env.start()

            m = gp.read(model_filepath, env=env)

            # Apply ALL config fields (agnostic + gurobi-specific) via
            # SolverConfig.get_solver_params, mirroring _run_pool_prepass
            # so the master / pool / batch-witness solves share identical
            # tolerance and Big-M handling.
            try:
                _params_to_set = solver_config.get_solver_params(
                    solver_name="gurobi", is_milp=True
                )
            except Exception:
                _params_to_set = (solver_config.solver_specific_params or {}).get(
                    "gurobi", {}
                )
            for k, v in _params_to_set.items():
                if k == "OutputFlag":
                    continue
                try:
                    m.setParam(k, v)
                except gp.GurobiError as e:
                    logger.warning(
                        "[%s-BATCH-WITNESS-%d] Could not set param %s=%r: %s",
                        scan_label,
                        pid,
                        k,
                        v,
                        e,
                    )

            # Sequential single-MILP — full machine thread budget.
            try:
                from stoika.utils.threads import (
                    get_sequential_thread_budget,
                )

                m.setParam("Threads", int(get_sequential_thread_budget()))
            except Exception:
                pass

            # Pin already-classified reactions so we explore only the
            # optimal-set polytope on the unresolved choices.
            for rid in fixed_present_ids:
                v = m.getVarByName(f"NU_{rid}")
                if v is not None:
                    v.lb = 0.0
                    v.ub = 0.0
            for rid in fixed_absent_ids:
                v = m.getVarByName(f"NU_{rid}")
                if v is not None:
                    v.lb = 1.0
                    v.ub = 1.0

            # Collect ALL NU vars (for the cardinality constraint) and
            # the undefined-set NU vars (for the directed objective).
            all_nu_vars = []
            for k in nu_witness:
                v = m.getVarByName(f"NU_{k}")
                if v is not None:
                    all_nu_vars.append(v)
            undef_nu_vars: list = []
            undef_rid_list: list[str] = []
            for rid in sorted(undefined_ids):
                v = m.getVarByName(f"NU_{rid}")
                if v is not None:
                    undef_nu_vars.append(v)
                    undef_rid_list.append(rid)

            if not all_nu_vars or not undef_nu_vars:
                logger.warning(
                    "[%s-BATCH-WITNESS-%d] No NU_ variables found for "
                    "undefined set; skipping batch witness.",
                    scan_label,
                    pid,
                )
                return {}

            # Hard constraint: the witness must lie on the
            # optimal-cardinality polytope. Σ NU ≥ T-0.5 (integer-cleavage
            # form). Same convention as _run_pool_prepass and the
            # feasibility_first probe in the refine worker.
            m.addConstr(
                gp.LinExpr([1.0] * len(all_nu_vars), all_nu_vars) >= T - 0.5,
                name="CARD_GE_T",
            )

            # Diagnostic snapshot — match _run_pool_prepass for log parity.
            try:
                _params_snapshot = {
                    k: m.getParamInfo(k)[2]
                    for k in (
                        "Presolve",
                        "NumericFocus",
                        "MIPFocus",
                        "Cuts",
                        "FeasibilityTol",
                        "IntFeasTol",
                        "OptimalityTol",
                        "MIPGap",
                        "Threads",
                        "Seed",
                        "IntegralityFocus",
                    )
                }
                logger.info(
                    "[%s-BATCH-WITNESS-%d] Gurobi params: %s",
                    scan_label,
                    pid,
                    _params_snapshot,
                )
            except Exception:
                pass

            # ----- Solve A: max Σ_{undefined} NU_r → mines absent witnesses -----
            m.setParam("TimeLimit", float(time_limit_per_direction_sec))
            m.setObjective(
                gp.LinExpr([1.0] * len(undef_nu_vars), undef_nu_vars),
                GRB.MAXIMIZE,
            )

            # Warm start from witness (only the all-NU vars; the dummy
            # values give Gurobi a feasible point on the polytope).
            for k, v in nu_witness.items():
                gv = m.getVarByName(f"NU_{k}")
                if gv is not None:
                    try:
                        gv.Start = float(v)
                    except gp.GurobiError:
                        pass

            sA_t0 = time.time()
            m.update()
            m.optimize()
            sA_dt = time.time() - sA_t0
            sA_status = m.Status
            sA_solcount = m.SolCount
            sA_obj = m.ObjVal if sA_solcount > 0 else None

            absent_witness_rids: set[str] = set()
            if sA_solcount > 0:
                for rid, v in zip(undef_rid_list, undef_nu_vars, strict=False):
                    try:
                        if int(round(v.X)) == 1:
                            absent_witness_rids.add(rid)
                    except gp.GurobiError:
                        pass

            logger.info(
                "[%s-BATCH-WITNESS-%d] Solve A (max Σ NU undef): "
                "%.1fs | status=%d | SolCount=%d | obj=%s | "
                "absent_witnesses=%d / %d",
                scan_label,
                pid,
                sA_dt,
                sA_status,
                sA_solcount,
                f"{sA_obj:.4f}" if sA_obj is not None else "None",
                len(absent_witness_rids),
                len(undef_rid_list),
            )

            # ----- Solve B: min Σ_{undefined} NU_r → mines present witnesses -----
            m.setObjective(
                gp.LinExpr([1.0] * len(undef_nu_vars), undef_nu_vars),
                GRB.MINIMIZE,
            )
            sB_t0 = time.time()
            m.update()
            m.optimize()
            sB_dt = time.time() - sB_t0
            sB_status = m.Status
            sB_solcount = m.SolCount
            sB_obj = m.ObjVal if sB_solcount > 0 else None

            present_witness_rids: set[str] = set()
            if sB_solcount > 0:
                for rid, v in zip(undef_rid_list, undef_nu_vars, strict=False):
                    try:
                        if int(round(v.X)) == 0:
                            present_witness_rids.add(rid)
                    except gp.GurobiError:
                        pass

            logger.info(
                "[%s-BATCH-WITNESS-%d] Solve B (min Σ NU undef): "
                "%.1fs | status=%d | SolCount=%d | obj=%s | "
                "present_witnesses=%d / %d",
                scan_label,
                pid,
                sB_dt,
                sB_status,
                sB_solcount,
                f"{sB_obj:.4f}" if sB_obj is not None else "None",
                len(present_witness_rids),
                len(undef_rid_list),
            )

            # Mine: a reaction is OPTIONAL iff it has both an absent
            # witness (Solve A) AND a present witness (Solve B).
            optional_rids = absent_witness_rids & present_witness_rids
            results: dict[str, str] = dict.fromkeys(optional_rids, "optional")

            logger.info(
                "[%s-BATCH-WITNESS-%d] Total %.1fs | classified %d / %d "
                "undefined → optional (intersection of A∩B). "
                "(%d still need per-reaction probe.)",
                scan_label,
                pid,
                time.time() - t0,
                len(results),
                len(undefined_ids),
                len(undefined_ids) - len(results),
            )
            return results
    except gp.GurobiError as e:
        logger.warning(
            "[%s-BATCH-WITNESS-%d] Gurobi error (%s); skipping batch witness.",
            scan_label,
            pid,
            e,
        )
        return {}
    except Exception as e:
        logger.warning(
            "[%s-BATCH-WITNESS-%d] Unexpected error (%s); skipping batch witness.",
            scan_label,
            pid,
            e,
            exc_info=True,
        )
        return {}


def _run_aggregate_certificate(
    *,
    model_filepath: str,
    solver_name: str,
    solver_config: SolverConfig,
    nu_witness: dict[str, int],
    z_star: float,
    optimality_slack: float,
    fixed_present_ids: set[str],
    fixed_absent_ids: set[str],
    undefined_ids: set[str],
    chunk_size: int = 50,
    time_limit_sec: float = 1200.0,
    max_witness_iterations: int = 4,
    log_level: int = logging.WARNING,
    scan_label: str = "MIN",
) -> dict[str, str]:
    """
    Aggregate absence/presence certificate — Phase 1-REFINE sub-phase C.

    Classifies a GROUP of undefined reactions with ONE MILP instead of one probe
    per reaction, and — unlike the pool prepass and the batch witness — it can
    prove the *negative* (always_absent / always_present), not only `optional`.

    WHY THIS EXISTS. The per-reaction probe pins ``NU_r`` to the opposite of its
    witness value and asks whether ``Σ NU ≥ T`` is still attainable. Answering
    "no" means proving infeasibility, and branch-and-bound can only do that by
    pruning against the dual bound. On the E. coli LB compile at η = 0.80 that
    bound sits FLAT at 1100.000 against T = 1099 — one unit on the wrong side —
    so no subtree is ever prunable. Measured: 31.7 M nodes, 5400 s, 72 threads,
    bound unmoved. The probe is a cliff: either the proof lands or there is no
    partial progress to bank.

    The aggregate asks a *counting* question over a group A instead, and pins
    nothing:

        max  Σ_{r ∈ A} (1 − NU_r)          "how many of A can be switched ON"
        s.t. Σ_k NU_k ≥ T                  stay on the cardinality-optimal face
             NU_i = 0  ∀ i proven always_present
             NU_i = 1  ∀ i proven always_absent
             Cutoff = 0.5,  BestObjStop = 1

    Now the solver has an objective to descend, so every node banks a partial
    fact: the bound falls 50 → 14.8 → 4.8 → 2.8 → below 0.5. Two outcomes, both
    decisive:

      * ``CUTOFF`` with no incumbent — the optimum cannot reach 1 and is an
        integer, hence 0: EVERY member of A is certified, in one program.
      * any incumbent — an explicit witness that its support CAN be flipped
        while remaining cardinality-optimal, i.e. those reactions are proven
        `optional`. They are removed and the group re-solved (that iteration is
        what ``max_witness_iterations`` bounds).

    Note that ``feasibility_first`` already imposes ``Σ NU ≥ T`` as a hard
    constraint and still fails, so the constraint form is not what rescues this
    — dropping the per-reaction PIN and switching to a count is.

    Direction is taken from the witness: members with ``nu_witness = 1`` are OFF
    in the certified-optimal solution, so certifying "none can be switched on"
    proves them ``always_absent``; members with ``nu_witness = 0`` are ON, and
    the mirror objective proves them ``always_present``. The two directions are
    solved as separate groups.

    **Pin feedback — the ingredient that decides tractability.** On the optimal
    face ``Σ NU = z_star`` *exactly*, so switching one reaction off forces
    another on. Every certification therefore eliminates a candidate swap
    partner, and the pin set is grown in place as groups certify rather than
    being fixed at entry. The absent direction runs first because it is the
    larger and cheaper population and its proofs are precisely the pins the
    mirror direction needs. Measured on the E. coli LB η=0.80 compile: the 33
    present-candidates stalled for 2400 s with no conclusion against the entry
    pin set, and certified in **1.9 s** once the 714 already-proven absences
    were pinned. Proven ``optional`` reactions are never pinned — they are
    genuinely free on the face.

    Groups that time out are retried once after the sweep, since they were
    solved against a much smaller pin set than the one eventually available.

    Soundness. The pins remove no point of ``{Σ NU ≥ T}`` because those
    variables are already proven constant on it, and ``T = z_star −
    optimality_slack`` is the proven optimum. So the certificate is exact, not a
    heuristic — which matters because its whole purpose is to replace a
    classification that was previously being *guessed* on timeout.

    A CUTOFF must not be trusted blind: an over-aggressive pin can make the model
    infeasible, and Gurobi may then report CUTOFF — a *false* certificate. The
    check that settles it is that the certified-optimal witness satisfies every
    pin; that holds by construction here, because a pin only ever fixes a
    variable to the value the witness already carries.

    Returns
    -------
    dict[str, str]
        ``{reaction_id: "always_absent" | "always_present" | "optional"}`` for
        every reaction this pass could decide. Reactions absent from the dict
        remain undefined and fall through to the per-reaction probe.

    """
    _configure_child_process_logging(log_level)
    pid = os.getpid()
    out: dict[str, str] = {}

    if solver_name.lower() != "gurobi":
        logger.warning(
            "[%s-AGG-CERT-%d] Aggregate certificate requires Gurobi (got %s); "
            "skipping.",
            scan_label,
            pid,
            solver_name,
        )
        return out
    if not undefined_ids:
        return out

    import gurobipy as gp
    from gurobipy import GRB

    T = float(z_star) - float(optimality_slack)

    # Split by witness direction: absent-candidates (OFF in the witness) and
    # present-candidates (ON). They need mirrored objectives.
    absent_cand = sorted(r for r in undefined_ids if int(nu_witness.get(r, 1)) == 1)
    present_cand = sorted(r for r in undefined_ids if int(nu_witness.get(r, 1)) == 0)

    logger.info(
        "[%s-AGG-CERT-%d] %d undefined -> %d absent-candidates + %d "
        "present-candidates | chunk=%d, TL=%.0fs/group, max %d witness "
        "iterations",
        scan_label,
        pid,
        len(undefined_ids),
        len(absent_cand),
        len(present_cand),
        chunk_size,
        time_limit_sec,
        max_witness_iterations,
    )

    # ---- Ingredient (4): the pin set ACCUMULATES ----------------------------
    # On the cardinality-optimal face Sigma NU = z* EXACTLY, so switching one reaction off
    # forces another on. Every certification therefore eliminates a possible swap partner,
    # and a reaction proven constant on the face can be fixed without removing any point of
    # it. Feeding certifications back is not an optimisation — it is the difference between
    # tractable and not: measured on the LB eta=0.80 present-direction, 33 reactions went
    # from 2400 s with no conclusion to 1.9 s certified once the 714 already-proven absences
    # were pinned. Proven `optional` reactions are NEVER pinned (they are genuinely free).
    pins_present: set[str] = set(fixed_present_ids)
    pins_absent: set[str] = set(fixed_absent_ids)
    _pins_at_start = len(pins_present) + len(pins_absent)

    def _certify_group(group: list[str], verdict: str) -> bool:
        """
        Solve one group to CUTOFF, iterating away any optional witnesses.

        Returns True if the whole group was certified, False if it remains undecided
        (so the caller can retry it later, once the pin set has grown).
        """
        remaining = list(group)
        for it in range(max_witness_iterations):
            if not remaining:
                return True
            try:
                with gp.Env(empty=True) as env:
                    env.setParam("OutputFlag", 0)
                    env.setParam("NodefileStart", 0.5)
                    env.setParam("NodefileDir", "/tmp")
                    env.start()
                    m = gp.read(model_filepath, env=env)
                    try:
                        params = solver_config.get_solver_params(
                            solver_name="gurobi", is_milp=True
                        )
                    except Exception:
                        params = (solver_config.solver_specific_params or {}).get(
                            "gurobi", {}
                        )
                    for k, v in (params or {}).items():
                        if v is not None:
                            try:
                                m.setParam(k, v)
                            except gp.GurobiError:
                                pass
                    m.setParam("TimeLimit", float(time_limit_sec))

                    # Ingredient (4): pins_present/pins_absent GROW as groups certify.
                    # Reading the accumulating sets rather than the immutable arguments is
                    # what makes later groups cheap — see the note above the driver loop.
                    for rid in pins_present:
                        v = m.getVarByName(f"NU_{rid}")
                        if v is not None:
                            v.lb = v.ub = 0.0
                    for rid in pins_absent:
                        v = m.getVarByName(f"NU_{rid}")
                        if v is not None:
                            v.lb = v.ub = 1.0

                    all_nu = [
                        v
                        for k in nu_witness
                        if (v := m.getVarByName(f"NU_{k}")) is not None
                    ]
                    grp = [
                        (r, v)
                        for r in remaining
                        if (v := m.getVarByName(f"NU_{r}")) is not None
                    ]
                    if not all_nu or not grp:
                        return False

                    m.addConstr(
                        gp.LinExpr([1.0] * len(all_nu), all_nu) >= T - 0.5,
                        name="CARD_GE_T",
                    )
                    gvars = [v for _, v in grp]
                    if verdict == "always_absent":
                        # count how many of the group can be switched ON (NU -> 0)
                        obj = len(gvars) - gp.LinExpr([1.0] * len(gvars), gvars)
                    else:
                        # mirror: count how many can be switched OFF (NU -> 1)
                        obj = gp.LinExpr([1.0] * len(gvars), gvars)
                    m.setObjective(obj, GRB.MAXIMIZE)
                    m.setParam("Cutoff", 0.5)
                    m.setParam("BestObjStop", 1.0)
                    m.optimize()

                    if m.Status == GRB.CUTOFF and m.SolCount == 0:
                        # The optimum cannot reach 1 and is an integer, hence 0: no solution
                        # on the face activates (resp. deactivates) any member of the group.
                        newly = [r for r, _ in grp]
                        for r in newly:
                            out[r] = verdict
                        # Ingredient (4): feed the proofs straight back into the pin set so
                        # every later group solves over a strictly smaller search space.
                        if verdict == "always_absent":
                            pins_absent.update(newly)
                        else:
                            pins_present.update(newly)
                        logger.info(
                            "[%s-AGG-CERT-%d] CERTIFIED %d reaction(s) as %s "
                            "(iteration %d, bound %.4f) | pins now %d present / %d absent",
                            scan_label,
                            pid,
                            len(newly),
                            verdict,
                            it,
                            m.ObjBound,
                            len(pins_present),
                            len(pins_absent),
                        )
                        return True
                    if m.SolCount > 0:
                        # explicit witnesses: those members are provably optional
                        flipped = [
                            r
                            for r, v in grp
                            if (v.X < 0.5) == (verdict == "always_absent")
                        ]
                        if not flipped:
                            return False
                        for r in flipped:
                            out[r] = "optional"
                        logger.info(
                            "[%s-AGG-CERT-%d] witness -> %d optional %s; "
                            "re-solving the remaining %d",
                            scan_label,
                            pid,
                            len(flipped),
                            flipped[:5],
                            len(remaining) - len(flipped),
                        )
                        remaining = [r for r in remaining if r not in set(flipped)]
                        continue
                    # TIME_LIMIT without an incumbent: undecided FOR NOW. The bound is a
                    # valid upper bound on how many members could flip SIMULTANEOUSLY; it
                    # says nothing about how many are individually optional, so it cannot be
                    # turned into a partial verdict. The group is retried once the pin set
                    # has grown, then falls through to the per-reaction probes.
                    logger.info(
                        "[%s-AGG-CERT-%d] group of %d undecided (status=%s, bound %.4f) "
                        "— will retry after the pin set grows",
                        scan_label,
                        pid,
                        len(grp),
                        m.Status,
                        m.ObjBound,
                    )
                    return False
            except gp.GurobiError as e:
                logger.warning(
                    "[%s-AGG-CERT-%d] Gurobi error (%s); skipping group.",
                    scan_label,
                    pid,
                    e,
                )
                return False
            except Exception as e:  # noqa: BLE001 — never let a prepass kill the scan
                logger.warning(
                    "[%s-AGG-CERT-%d] Unexpected error (%s); skipping group.",
                    scan_label,
                    pid,
                    e,
                    exc_info=True,
                )
                return False
        # witness iterations exhausted without a CUTOFF
        return False

    # ---- driver: absent direction first, then present, then a retry sweep ----
    # ORDER MATTERS. The absent direction is both the larger population and the cheaper
    # one, and every absence it certifies becomes a pin that the present direction needs:
    # a present-candidate can only be switched off if some other reaction switches on, so
    # pinning the proven-never-on reactions is exactly what collapses the mirror search.
    # Running present-first would forfeit that (measured: 33 present-candidates stalled for
    # 2400 s without the absent pins, certified in 1.9 s with them).
    def _sweep(cand: list[str], verdict: str) -> list[tuple[list[str], str]]:
        failed: list[tuple[list[str], str]] = []
        step = max(1, chunk_size)
        for i in range(0, len(cand), step):
            grp = cand[i : i + step]
            if not _certify_group(grp, verdict):
                # keep only the members still unresolved (witnesses were classified)
                left = [r for r in grp if r not in out]
                if left:
                    failed.append((left, verdict))
        return failed

    pending = _sweep(absent_cand, "always_absent")
    pending += _sweep(present_cand, "always_present")

    # Retry sweep: groups that timed out early were solved against a much smaller pin set
    # than the one now available. Only worth doing if the pin set actually grew.
    if pending and (len(pins_present) + len(pins_absent)) > _pins_at_start:
        logger.info(
            "[%s-AGG-CERT-%d] retry sweep: %d undecided group(s), pin set grew "
            "%d -> %d",
            scan_label,
            pid,
            len(pending),
            _pins_at_start,
            len(pins_present) + len(pins_absent),
        )
        still: list[tuple[list[str], str]] = []
        for grp, verdict in pending:
            left = [r for r in grp if r not in out]
            if left and not _certify_group(left, verdict):
                still.append((left, verdict))
        pending = still

    if pending:
        n_left = sum(len(g) for g, _ in pending)
        logger.info(
            "[%s-AGG-CERT-%d] %d reaction(s) in %d group(s) remain undecided; "
            "they fall through to the per-reaction probes",
            scan_label,
            pid,
            n_left,
            len(pending),
        )

    n_abs = sum(1 for v in out.values() if v == "always_absent")
    n_pre = sum(1 for v in out.values() if v == "always_present")
    n_opt = sum(1 for v in out.values() if v == "optional")
    logger.info(
        "[%s-AGG-CERT-%d] done: %d certified always_absent, %d always_present, "
        "%d optional (%d of %d undefined resolved)",
        scan_label,
        pid,
        n_abs,
        n_pre,
        n_opt,
        len(out),
        len(undefined_ids),
    )
    return out


def _min_refine_undefined_chunk_worker(
    reaction_id_chunk: list[str],
    *,
    model_filepath: str,
    solver_name: str,
    solver_config: SolverConfig,
    nu_witness: dict[str, int],
    z_star: float,
    optimality_slack: float,
    fixed_present_ids: set[str],
    fixed_absent_ids: set[str],
    proof_phase_time_limit_sec: float = 400.0,
    incumbent_phase_time_limit_sec: float = 200.0,
    # CANONICAL DEFAULT IS False (plan P1.2). A timeout is an ABSENCE of
    # evidence; relabelling it `optional` asserts the reaction was proven
    # to vary, which no solve established. This was True until 2026-08-12
    # and is the deepest of five layers declaring this flag -- the other
    # four already defaulted False, so this default silently won whenever
    # a caller did not pass the flag explicitly.
    treat_undefined_as_optional: bool = False,
    strategy: str = "proof_first",
    log_level: int = logging.WARNING,
    chunk_index: int = 0,
    total_chunks: int = 1,
    scan_label: str = "MIN",
) -> list[tuple[str, str]]:
    """
    Refinement pass for 'undefined' reactions.

    Strategies (controlled by ``strategy``):

    "proof_first" (default — original two-pass)
      • Pass 1 = PROOF      (Cutoff=T-0.5, MIPFocus=3, low heuristics)
      • Pass 2 = INCUMBENT  (Cutoff=-1, MIPFocus=1, high heuristics)
      Mirrors the main scan's ``proof_first``. Best when most undefined
      reactions are genuine backbone (proof exits fast on those).

    "feasibility_first" (Task C — colleague's brainstorm)
      Reformulates each probe as a *pure feasibility* search:
        * Add Σ NU ≥ T as a hard constraint (T = Z* − slack).
        * Set objective to 0 (no optimisation).
        * SolutionLimit=1, MIPFocus=1.
        * Pin NU_r = 1 − witness, solve.
        * Outcomes:
            - Any feasible point found → witness exists → ``optional``.
            - INFEASIBLE → no witness → backbone.
            - Time limit with no incumbent → ``undefined``
              (or ``optional`` if ``treat_undefined_as_optional``).
      For optional-classification this is dramatically faster than
      proof_first because Gurobi terminates at the first feasible
      integer leaf — no LP-relaxation tightening pressure, no
      objective drift, no over-search. Recommended when the undefined
      set is dominated by lipid combinatorics / alternative-carbon
      reactions.

    Common to both strategies:
      • Fix known classes globally: NU=0 for always-present, NU=1 for always-absent.
      • One MILP at full thread power per reaction (refine is sequential).
      • ``treat_undefined_as_optional=True`` defaults the timeout class
        to ``optional`` with a ``[TIMEOUT-DEFAULTED]`` log marker.
    """
    _configure_child_process_logging(log_level)

    pid = os.getpid()
    chunk_id = f"Chunk-{chunk_index + 1}/{total_chunks}"
    chunk_size = len(reaction_id_chunk)
    start_time = time.time()
    last_log_time = start_time
    log_interval = max(1, chunk_size // 10)
    counts = {"always_present": 0, "always_absent": 0, "optional": 0, "undefined": 0}

    results_chunk: list[tuple[str, str]] = []
    T = float(z_star) - float(optimality_slack)
    tol = 1e-6

    logger.info(
        "[%s-REFINE-WORKER-%d] ===== STARTING %s ===== First: %s, Size: %d",
        scan_label,
        pid,
        chunk_id,
        reaction_id_chunk[0] if reaction_id_chunk else "<none>",
        chunk_size,
    )
    logger.info(
        "[%s-REFINE-WORKER-%d] Z*=%.4f, Slack=%.4f, T=Z*-Slack=%.6f",
        scan_label,
        pid,
        float(z_star),
        float(optimality_slack),
        T,
    )

    # Only Gurobi supported here (consistent with your feasibility worker)
    solver_name_lower = solver_name.lower()
    if solver_name_lower != "gurobi":
        raise ValueError("Refinement worker currently supports gurobi only.")
    if not GUROBI_AVAILABLE:
        raise SolverError("Gurobi worker not available.", solver_name="gurobi")

    solver = GurobiInterface()
    solver.build_problem_from_file(model_filepath, config=solver_config)
    # Threads per worker: same logic as the optimal-set scan worker —
    # honor solver_config.solver_specific_params["gurobi"]["Threads"] if set,
    # else default to 1 for the parallel-workers safety case.
    _gp = (solver_config.solver_specific_params or {}).get("gurobi", {})
    _worker_threads = max(1, int(_gp.get("Threads", 1)))
    solver.set_threads(_worker_threads)
    logger.info(
        "[%s-REFINE-WORKER-%d] Threads per worker = %d (from solver_config).",
        scan_label,
        pid,
        _worker_threads,
    )

    strategy_lower = str(strategy).lower()
    if strategy_lower not in ("proof_first", "feasibility_first"):
        logger.warning(
            "[%s-REFINE-WORKER-%d] Unknown strategy=%r, falling back to proof_first.",
            scan_label,
            pid,
            strategy,
        )
        strategy_lower = "proof_first"
    logger.info(
        "[%s-REFINE-WORKER-%d] Strategy = %s.",
        scan_label,
        pid,
        strategy_lower,
    )

    try:
        solver.set_parameter("LogToConsole", 0)
        if strategy_lower == "proof_first":
            # Init = PROOF params (same as the main scan's proof_first init).
            # Pass 1 of every reaction inherits these directly; Pass 2 swaps
            # to incumbent params and the `finally` block restores these so
            # the next reaction's Pass 1 is back in proof mode.
            solver.set_parameter("MIPFocus", 3)  # bound tightening / proof
            solver.set_parameter("Heuristics", 0.1)  # low — proof phase
            solver.set_parameter("Cuts", 1)
            # Existence early-stop on ΣNU ≥ T stays on for both phases —
            # if the proof phase happens to stumble into a witness, we take it.
            solver.set_parameter("BestObjStop", T)
            # Cutoff = T-0.5 prunes subtrees with relaxation < T, the proof lever.
            solver.set_parameter("Cutoff", T - 0.5)
        else:
            # feasibility_first: convert each probe to a pure feasibility
            # search. The cardinality threshold is added as a hard
            # constraint (Σ NU ≥ T-0.5, integer-cleavage), the objective
            # is wiped, and Gurobi terminates at the first feasible leaf
            # via SolutionLimit=1.
            solver.set_parameter("MIPFocus", 1)  # incumbent emphasis
            solver.set_parameter("Heuristics", 0.5)
            solver.set_parameter("Cuts", 1)
            solver.set_parameter("SolutionLimit", 1)
            # No BestObjStop / Cutoff in feasibility mode — irrelevant
            # since the objective is constant. The cardinality
            # constraint added below replaces them as the witness gate.
    except Exception:
        pass

    # Warm start from witness if helpful
    try:
        solver.set_warm_start({f"NU_{k}": float(v) for k, v in nu_witness.items()})
    except Exception:
        pass

    if strategy_lower == "proof_first":
        # Objective: MAX Σ NU — BestObjStop terminates when a witness ≥ T
        # is hit; Cutoff prunes when the LP relaxation says no witness.
        solver.set_objective_from_dict(
            {f"NU_{k}": 1.0 for k in nu_witness}, direction="max"
        )
    else:
        # feasibility_first: dummy minimisation objective, plus the
        # cardinality threshold as a hard linear constraint. Together
        # these reformulate the probe as: "find any integer point with
        # NU_r pinned and Σ NU ≥ T". Faster on problems where the LP
        # relaxation is loose — Gurobi just bumps into any leaf.
        solver.set_objective_from_dict({}, direction="min")
        try:
            # v8 (2026-05-11): explicit ub=inf required by
            # GurobiInterface.add_constraint signature; absence caused
            # silent fallback to proof_first (2026-05-11 tolerance
            # investigation).
            solver.add_constraint(
                name="CARD_GE_T",
                expression_map={f"NU_{k}": 1.0 for k in nu_witness},
                lb=T - 0.5,  # integer Σ NU ≥ T equivalent
                ub=float("inf"),
                update_problem=True,
            )
        except Exception as e:
            logger.warning(
                "[%s-REFINE-WORKER-%d] feasibility_first: failed to add "
                "CARD_GE_T constraint (%s); falling back to proof_first.",
                scan_label,
                pid,
                e,
            )
            strategy_lower = "proof_first"
            # Restore proof-first params so the loop below behaves correctly.
            try:
                solver.set_parameter("MIPFocus", 3)
                solver.set_parameter("Heuristics", 0.1)
                solver.set_parameter("BestObjStop", T)
                solver.set_parameter("Cutoff", T - 0.5)
                solver.set_parameter("SolutionLimit", 2_000_000_000)
                solver.set_objective_from_dict(
                    {f"NU_{k}": 1.0 for k in nu_witness}, direction="max"
                )
            except Exception:
                pass

    # (A) Fix global NU values for known classes
    for rid in fixed_present_ids:
        solver.add_constraint(
            name=f"FIX_NU0_{rid}",
            expression_map={f"NU_{rid}": 1.0},
            lb=0.0,
            ub=0.0,
            update_problem=False,
        )
    for rid in fixed_absent_ids:
        solver.add_constraint(
            name=f"FIX_NU1_{rid}",
            expression_map={f"NU_{rid}": 1.0},
            lb=1.0,
            ub=1.0,
            update_problem=False,
        )
    # solver.update_problem()

    # See analysis/utils.py:31-37 — "time_limit_feasible" is the post-2026-05-13
    # relabel for TimeLimit-with-incumbent; bare "time_limit" means no incumbent.
    SUCCESS = (
        "optimal",
        "feasible",
        "suboptimal",
        "time_limit_feasible",
        "objective_limit",
    )

    def _get_best_bound_safe(solver_obj, sol_obj) -> float | None:
        try:
            bb = getattr(sol_obj, "best_bound", None)
            if bb is not None:
                return float(bb)
        except Exception:
            pass
        try:
            if hasattr(solver_obj, "get_best_bound"):
                return float(solver_obj.get_best_bound())
        except Exception:
            pass
        return None

    for idx, rid in enumerate(reaction_id_chunk, 1):
        rxn_t0 = time.time()
        # Periodic progress log — same cadence as _min_check_chunk_worker.
        current_time = time.time()
        if (idx - 1) % log_interval == 0 or (current_time - last_log_time) >= 5.0:
            elapsed = current_time - start_time
            done = idx - 1
            rate = done / elapsed if elapsed > 0 else 0.0
            eta = (chunk_size - done) / rate if rate > 0 else 0.0
            logger.info(
                "[%s-REFINE-WORKER-%d] %s: %d/%d (%.1f%%) | %.2f rxn/s | ETA: %.1fs | "
                "Present:%d Absent:%d Optional:%d Undefined:%d | next=%s",
                scan_label,
                pid,
                chunk_id,
                done,
                chunk_size,
                (done / chunk_size) * 100.0 if chunk_size else 0.0,
                rate,
                eta,
                counts["always_present"],
                counts["always_absent"],
                counts["optional"],
                counts["undefined"],
                rid,
            )
            last_log_time = current_time

        # As in your main worker: pin NU_rid to the opposite of witness and test existence
        nu_star = int(nu_witness.get(rid, 0))
        force_val = 1 - nu_star
        cname = f"REFINE_FIX_{rid}"

        solver.add_constraint(
            name=cname,
            expression_map={f"NU_{rid}": 1.0},
            lb=float(force_val),
            ub=float(force_val),
            update_problem=True,
        )

        # ----- Add the per-probe activity-witness for THIS reaction -----
        # Master MILP no longer carries activity-witness globally; it's
        # added per-probe to keep the ε=1e-8 coefficient out of the
        # MILP's main LP relaxation. Two constraints at most per probe,
        # cleaned up in every exit path below.
        _wit_names = _add_per_probe_activity_witness(solver, rid)

        # ===================================================================
        # feasibility_first: chained probe (PASS A feasibility, then PASS B
        # proof if Pass A is inconclusive). Pass A catches easy optionals
        # fast (heuristic feasibility pump → first feasible leaf wins).
        # Pass B catches easy backbones fast (Cutoff + MIPFocus=3 → tree
        # pruning proves no witness ≥ T). Together they handle both
        # outcomes faster than either alone, which is why "AND" beats
        # "XOR" — the two strategies are complementary, not redundant.
        #
        # Σ NU ≥ T is enforced as a hard constraint at solver init
        # (above the loop), so both passes ask the same feasibility
        # question; only the search params change between them.
        # ===================================================================
        if strategy_lower == "feasibility_first":
            # ----- PASS A: FEASIBILITY (≤ proof_tl seconds) -----
            # Heuristic feasibility pump + SolutionLimit=1: Gurobi
            # terminates at the first feasible integer leaf. Wins fast on
            # easy optionals; rarely wins on backbones (no proof tooling).
            try:
                solver.set_parameter("TimeLimit", float(proof_phase_time_limit_sec))
                solver.set_parameter("MIPFocus", 1)
                solver.set_parameter("Heuristics", 0.5)
                solver.set_parameter("SolutionLimit", 1)
                # Set Cutoff explicitly rather than inheriting whatever the previous
                # reaction's Pass B left behind: Pass A is a pure feasibility question
                # (constant objective) and any finite Cutoff can only corrupt it. See
                # the note in the Pass B restore block below for the failure this
                # caused when the inherited value was -1.
                solver.set_parameter("Cutoff", 1e100)  # GRB.INFINITY — truly disabled
            except Exception:
                pass

            pA_t0 = time.time()
            try:
                solA = solver.optimize()
                stA = (getattr(solA, "status", "") or "").lower()
                has_witness_A = getattr(solA, "primals", None) is not None and stA in (
                    "optimal",
                    "feasible",
                    "suboptimal",
                    "solution_limit",
                    "user_obj_limit",
                    # See analysis/utils.py:31-37 — "time_limit_feasible" is the
                    # post-2026-05-13 relabel for TimeLimit-with-incumbent.
                    "time_limit_feasible",
                )
                if has_witness_A and getattr(solA, "primals", None):
                    sigma_nu = sum(solA.primals.get(f"NU_{k}", 0.0) for k in nu_witness)
                    if sigma_nu < T - tol:
                        has_witness_A = False
            except Exception as e:
                logger.warning(
                    "[%s-REFINE-WORKER-%d] Pass A solve raised %s for %s; "
                    "treating as time_limit.",
                    scan_label,
                    pid,
                    e,
                    rid,
                )
                stA, has_witness_A = "error", False
            pA_dt = time.time() - pA_t0

            # Pass A early-exit: feasible witness or provably infeasible.
            if has_witness_A:
                cls = "optional"
                counts[cls] += 1
                results_chunk.append((rid, cls))
                logger.info(
                    "[%s-REFINE-WORKER-%d] %s rid=%s -> %s (P-A feas %.1fs st=%s)",
                    scan_label,
                    pid,
                    chunk_id,
                    rid,
                    cls,
                    pA_dt,
                    stA,
                )
                _remove_per_probe_activity_witness(solver, _wit_names)
                solver.remove_constraint(cname)
                continue

            if stA in ("infeasible", "infeasible_or_unbounded"):
                cls = "always_absent" if nu_star == 1 else "always_present"
                counts[cls] += 1
                results_chunk.append((rid, cls))
                logger.info(
                    "[%s-REFINE-WORKER-%d] %s rid=%s -> %s (P-A infeasible %.1fs)",
                    scan_label,
                    pid,
                    chunk_id,
                    rid,
                    cls,
                    pA_dt,
                )
                _remove_per_probe_activity_witness(solver, _wit_names)
                solver.remove_constraint(cname)
                continue

            # ----- PASS B: PROOF (≤ incumbent_tl seconds) -----
            # Pass A timed out without finding a witness AND without
            # proving infeasibility. Switch to proof-search params:
            # max Σ NU + Cutoff=T-0.5 + MIPFocus=3 + low heuristics.
            # This mirrors proof_first's Pass 1 and is the right tool
            # for proving backbone via LP-relaxation pruning. The
            # CARD_GE_T constraint stays in place (redundant with
            # Cutoff but harmless; presolve handles the redundancy).
            try:
                solver.set_parameter("TimeLimit", float(incumbent_phase_time_limit_sec))
                solver.set_parameter("MIPFocus", 3)
                solver.set_parameter("Heuristics", 0.1)
                solver.set_parameter("Cutoff", T - 0.5)
                # Un-limit solutions so Gurobi can finish a proof rather
                # than terminating at the first feasible leaf. We don't
                # need the witness during proof — Pass A already failed
                # to find one — and SolutionLimit=1 from Pass A would
                # cap the proof prematurely.
                solver.set_parameter("SolutionLimit", 2_000_000_000)
            except Exception:
                pass
            # Switch objective from constant 0 to max Σ NU. With
            # CARD_GE_T forcing Σ NU ≥ T, this objective is mostly a
            # tie-breaker, but it lets Gurobi's LP relaxation push the
            # bound and gives the cutoff something to work against.
            solver.set_objective_from_dict(
                {f"NU_{k}": 1.0 for k in nu_witness}, direction="max"
            )

            pB_t0 = time.time()
            try:
                solB = solver.optimize()
                stB = (getattr(solB, "status", "") or "").lower()
                incB = getattr(solB, "objective_value", None)
                bbB = _get_best_bound_safe(solver, solB)
            except Exception as e:
                logger.warning(
                    "[%s-REFINE-WORKER-%d] Pass B solve raised %s for %s; "
                    "treating as time_limit.",
                    scan_label,
                    pid,
                    e,
                    rid,
                )
                stB, incB, bbB = "error", None, None
            pB_dt = time.time() - pB_t0

            # Restore Pass A params for the NEXT reaction's Pass A.
            try:
                solver.set_parameter("MIPFocus", 1)
                solver.set_parameter("Heuristics", 0.5)
                # Cutoff MUST be disabled here, and -1 does NOT disable it.
                # Gurobi's Cutoff is a real objective bound, not a sentinel: for a
                # MINIMISATION it prunes every node whose objective exceeds it. Pass A
                # minimises a CONSTANT 0 objective (set two lines below), so Cutoff=-1
                # prunes the entire tree — 0 > -1 — and Gurobi returns CUTOFF in ~0.1 s
                # without examining the constraints at all.
                #
                # Measured 2026-07-28 on the LB eta=0.80 refine set: the FIRST reaction
                # of a chunk ran its full 300 s Pass A (Cutoff still at the harmless
                # init value T-0.5, which prunes nothing under minimisation), while
                # every reaction after it returned `cutoff` in 0.1 s and fell through
                # to Pass B. Pass A was therefore dead for all but the first reaction
                # of every chunk, and `feasibility_first` has never actually been
                # exercised beyond it.
                #
                # -1 IS effectively harmless at the ~10 other Cutoff sites in this file
                # because those are MAXIMISATIONS (pruning below -1 removes nothing);
                # the "disabled (Gurobi sentinel)" comments there are wrong but inert.
                # This is the one site where the objective sense makes it fatal.
                solver.set_parameter("Cutoff", 1e100)  # GRB.INFINITY — truly disabled
                solver.set_parameter("SolutionLimit", 1)
            except Exception:
                pass
            # Switch objective back to dummy (constant 0) for Pass A.
            solver.set_objective_from_dict({}, direction="min")

            # Classify based on Pass B outcome.
            if (
                absence_status_certifies(stB)
                or (stB == "optimal" and (incB is None or incB < T - tol))
                or (bbB is not None and bbB < T - tol)
            ):
                cls = "always_absent" if nu_star == 1 else "always_present"
                cls_note = ""
            elif (incB is not None) and (incB >= T - tol) and stB in SUCCESS:
                # Rare: Pass B's optimization stumbled into a witness
                # that Pass A's heuristic feasibility pump missed.
                cls = "optional"
                cls_note = ""
            # Both Pass A and Pass B inconclusive — timeout class.
            elif treat_undefined_as_optional:
                cls = "optional"
                cls_note = " [TIMEOUT-DEFAULTED]"
            else:
                cls = "undefined"
                cls_note = ""

            counts[cls] += 1
            results_chunk.append((rid, cls))
            logger.info(
                "[%s-REFINE-WORKER-%d] %s rid=%s -> %s%s "
                "(P-A feas %.1fs st=%s | P-B proof %.1fs st=%s | "
                "total %.1fs)",
                scan_label,
                pid,
                chunk_id,
                rid,
                cls,
                cls_note,
                pA_dt,
                stA,
                pB_dt,
                stB,
                time.time() - rxn_t0,
            )
            _remove_per_probe_activity_witness(solver, _wit_names)
            solver.remove_constraint(cname)
            continue  # next reaction

        # ===================================================================
        # proof_first (default): two-phase probe (proof → incumbent)
        # ===================================================================
        # ----- PASS 1: PROOF (Cutoff=T-0.5, MIPFocus=3, low heuristics) -----
        # Init / restore-from-previous-iteration already left these set.
        try:
            solver.set_parameter("TimeLimit", float(proof_phase_time_limit_sec))
            solver.set_parameter("MIPFocus", 3)
            solver.set_parameter("Heuristics", 0.1)
            solver.set_parameter("Cutoff", T - 0.5)
        except Exception:
            pass

        p1_t0 = time.time()
        try:
            sol1 = solver.optimize()
            st1 = (getattr(sol1, "status", "") or "").lower()
            inc1 = getattr(sol1, "objective_value", None)
            bb1 = _get_best_bound_safe(solver, sol1)
        except Exception:
            st1, inc1, bb1 = "error", None, None
        p1_dt = time.time() - p1_t0

        # Backbone proof from Pass 1 — the common outcome on undefined-tail
        # reactions (those that the main scan couldn't witness in time).
        if (
            absence_status_certifies(st1)
            or (st1 == "optimal" and (inc1 is None or inc1 < T - tol))
            or (bb1 is not None and bb1 < T - tol)
        ):
            cls = "always_absent" if nu_star == 1 else "always_present"
            counts[cls] += 1
            results_chunk.append((rid, cls))
            logger.info(
                "[%s-REFINE-WORKER-%d] %s rid=%s -> %s (P1 proof, %.2fs, st=%s, bb=%s)",
                scan_label,
                pid,
                chunk_id,
                rid,
                cls,
                p1_dt,
                st1,
                f"{bb1:.4f}" if bb1 is not None else "None",
            )
            _remove_per_probe_activity_witness(solver, _wit_names)
            solver.remove_constraint(cname)
            continue

        # Rare: Pass 1 stumbled into a qualifying incumbent despite MIPFocus=3.
        if (inc1 is not None) and (inc1 >= T - tol) and st1 in SUCCESS:
            cls = "optional"
            counts[cls] += 1
            results_chunk.append((rid, cls))
            logger.info(
                "[%s-REFINE-WORKER-%d] %s rid=%s -> %s (P1 incidental witness, "
                "%.2fs, st=%s, inc=%s)",
                scan_label,
                pid,
                chunk_id,
                rid,
                cls,
                p1_dt,
                st1,
                f"{inc1:.4f}" if inc1 is not None else "None",
            )
            _remove_per_probe_activity_witness(solver, _wit_names)
            solver.remove_constraint(cname)
            continue

        # ----- PASS 2: INCUMBENT (Cutoff=-1, MIPFocus=1, high heuristics) -----
        try:
            solver.set_parameter("TimeLimit", float(incumbent_phase_time_limit_sec))
            solver.set_parameter("MIPFocus", 1)
            solver.set_parameter("Heuristics", 0.5)
            solver.set_parameter("Cutoff", -1)
            # BestObjStop = T stays set from init.
        except Exception:
            pass

        p2_t0 = time.time()
        try:
            sol2 = solver.optimize()
            st2 = (getattr(sol2, "status", "") or "").lower()
            inc2 = getattr(sol2, "objective_value", None)
            bb2 = _get_best_bound_safe(solver, sol2)
        except Exception:
            st2, inc2, bb2 = "error", None, None
        finally:
            # Restore Pass 1 (proof) params for the NEXT reaction.
            try:
                solver.set_parameter("MIPFocus", 3)
                solver.set_parameter("Heuristics", 0.1)
                solver.set_parameter("Cutoff", T - 0.5)
            except Exception:
                pass
        p2_dt = time.time() - p2_t0

        if (inc2 is not None) and (inc2 >= T - tol) and st2 in SUCCESS:
            cls = "optional"
            cls_note = ""
        elif (
            absence_status_certifies(st2)
            or (st2 == "optimal" and (inc2 is None or inc2 < T - tol))
            or (bb2 is not None and bb2 < T - tol)
        ):
            cls = "always_absent" if nu_star == 1 else "always_present"
            cls_note = ""
        # Both passes timed out without proving < T or finding ≥ T.
        # On iML1515-class TFBA these reactions are almost always
        # the LP-relaxation-loose ones (lipid combinatorics,
        # alternative-carbon entry points) and the heuristic
        # default to `optional` is biologically correct in nearly
        # all observed cases. The flag lets callers opt out.
        elif treat_undefined_as_optional:
            cls = "optional"
            cls_note = " [TIMEOUT-DEFAULTED]"
        else:
            cls = "undefined"
            cls_note = ""

        counts[cls] += 1
        results_chunk.append((rid, cls))
        logger.info(
            "[%s-REFINE-WORKER-%d] %s rid=%s -> %s%s "
            "(P1 proof %.1fs st=%s | P2 incumbent %.1fs st=%s | total %.1fs)",
            scan_label,
            pid,
            chunk_id,
            rid,
            cls,
            cls_note,
            p1_dt,
            st1,
            p2_dt,
            st2,
            time.time() - rxn_t0,
        )
        _remove_per_probe_activity_witness(solver, _wit_names)
        solver.remove_constraint(cname)

    # clear BestObjStop
    try:
        solver.set_parameter("BestObjStop", None)
    except Exception:
        pass

    total_dt = time.time() - start_time
    rate = chunk_size / total_dt if total_dt > 0 else 0.0
    logger.info(
        "[%s-REFINE-WORKER-%d] ===== COMPLETED %s =====", scan_label, pid, chunk_id
    )
    logger.info(
        "[%s-REFINE-WORKER-%d] Time: %.2fs (%.2f rxn/s) | "
        "Present=%d Absent=%d Optional=%d Undefined=%d",
        scan_label,
        pid,
        total_dt,
        rate,
        counts["always_present"],
        counts["always_absent"],
        counts["optional"],
        counts["undefined"],
    )

    return results_chunk


# ============================================================================
# Strict last-resort classifier: one reaction at a time, full threads,
# ConcurrentMIP-seeded races, hard wall-clock cap.
# ============================================================================
def _min_strict_classify_undefined_sequential(
    undefined_ids: list[str],
    *,
    model_filepath: str,
    solver_name: str,
    base_solver_config: SolverConfig,
    nu_witness: dict[str, int],
    z_star: float,
    optimality_slack: float,
    fixed_present_ids: set[str],
    fixed_absent_ids: set[str],
    time_limit_sec: float = 1800.0,
    threads: int = 0,
    concurrent_mip: int = 2,
    raise_on_undefined: bool = True,
    log_level: int = logging.INFO,
    scan_label: str = "MIN",
) -> dict[str, str]:
    """
    Strict last-resort MIN classification for reactions still undefined
    after Phase 1 + refinement.

    Differs from ``_min_refine_undefined_chunk_worker`` in three ways:

    1. **Sequential** — one reaction at a time, no process pool. Each probe
       gets the full thread budget, not a fraction split across workers.
    2. **ConcurrentMIP-seeded races** — Gurobi runs ``concurrent_mip`` seeded
       MIP solves in parallel within each probe, dividing the threads. This
       bounds the worst-case seed variance that already produced an
       ``undefined`` verdict under the refinement settings.
    3. **Strict** — by default raises ``RuntimeError`` listing every reaction
       that is still undefined after the probe budget. Paper-grade runs
       should never produce a half-classified MOPhU.

    Parameters
    ----------
    undefined_ids
        Reactions to classify. Order matters: probed sequentially in this order.
    model_filepath
        Path to the LP/MPS file the solver should load. Same file the refine
        pass used.
    solver_name
        Currently only ``"gurobi"`` is supported (mirrors the refine worker).
    base_solver_config
        Tolerance + numeric settings to inherit. Strict pass overrides
        ``time_limit_sec``, ``Threads``, and adds ``ConcurrentMIP``.
    nu_witness
        ``{rxn_id: 0|1}`` from the master solve — provides the fix-opposite
        target value per probe.
    z_star, optimality_slack
        Optimal-set threshold ``T = z* − slack``. The probe asks whether
        flipping the witness value can still achieve ``Σ NU ≥ T``.
    fixed_present_ids, fixed_absent_ids
        Reactions whose classification is already known. Pinned globally
        (NU=0 for present, NU=1 for absent) to shrink the search space.
    time_limit_sec
        Hard wall-clock cap per reaction. Default 1800 s (30 min).
    threads
        Per-probe thread count. ``0`` (default) lets Gurobi use all cores
        the process can see — appropriate for sequential mode.
    concurrent_mip
        Number of Gurobi seeded MIP races to run in parallel within each
        probe. ``2`` is the empirical sweet spot on iML1515-scale TFBA:
        bounds seed variance ~2× while keeping ~half-thread parallel B&B.
        Set to ``1`` to disable racing (single all-threads strategy);
        ``3`` or ``4`` if seed variance dominates.
    raise_on_undefined
        If True (default) raise ``RuntimeError`` if any reaction is still
        undefined after the strict pass. If False, returns the dict with
        any remaining undefined entries — caller decides what to do.

    """
    _configure_child_process_logging(log_level)
    if solver_name.lower() != "gurobi":
        raise ValueError("Strict sequential classifier supports gurobi only.")
    if not GUROBI_AVAILABLE:
        raise SolverError("Gurobi worker not available.", solver_name="gurobi")

    T = float(z_star) - float(optimality_slack)
    tol = 1e-6
    n_total = len(undefined_ids)
    if n_total == 0:
        return {}

    logger.warning(
        "[%s-STRICT] Starting strict sequential classification of %d "
        "still-undefined reactions. Per-probe budget: %.0f s, threads=%s, "
        "ConcurrentMIP=%d. Raising on residual undefined: %s.",
        scan_label,
        n_total,
        time_limit_sec,
        "all" if threads == 0 else str(threads),
        concurrent_mip,
        raise_on_undefined,
    )

    # Build a fresh solver with strict-pass settings
    strict_cfg = SolverConfig(
        time_limit_sec=time_limit_sec,
        milp_gap_relative=base_solver_config.milp_gap_relative,
        lp_feasibility_tolerance=base_solver_config.lp_feasibility_tolerance,
        lp_optimality_tolerance=base_solver_config.lp_optimality_tolerance,
        milp_integer_feasibility_tolerance=base_solver_config.milp_integer_feasibility_tolerance,
        solver_specific_params={
            "gurobi": {
                **(base_solver_config.solver_specific_params or {}).get("gurobi", {}),
                "MIPFocus": 3,
                "Heuristics": 0.05,
                "Cuts": 2,
                "Presolve": 2,
                "NumericFocus": 2,
                "IntegralityFocus": 1,
                "ConcurrentMIP": int(concurrent_mip),
                "MIPGap": 1e-6,
                "FeasibilityTol": 1e-9,
                "IntFeasTol": 1e-9,
                "OptimalityTol": 1e-9,
            }
        },
    )

    solver = GurobiInterface()
    solver.build_problem_from_file(model_filepath, config=strict_cfg)
    if threads > 0:
        solver.set_threads(int(threads))
    try:
        solver.set_parameter("LogToConsole", 0)
        solver.set_parameter("BestObjStop", T)
        solver.set_parameter("Cutoff", -1)
    except Exception:
        pass

    try:
        solver.set_warm_start({f"NU_{k}": float(v) for k, v in nu_witness.items()})
    except Exception:
        pass

    solver.set_objective_from_dict(
        {f"NU_{k}": 1.0 for k in nu_witness}, direction="max"
    )

    # Globally pin the already-classified reactions (shrinks the search space)
    for rid in fixed_present_ids:
        solver.add_constraint(
            name=f"STRICT_FIX_NU0_{rid}",
            expression_map={f"NU_{rid}": 1.0},
            lb=0.0,
            ub=0.0,
            update_problem=False,
        )
    for rid in fixed_absent_ids:
        solver.add_constraint(
            name=f"STRICT_FIX_NU1_{rid}",
            expression_map={f"NU_{rid}": 1.0},
            lb=1.0,
            ub=1.0,
            update_problem=False,
        )

    # See analysis/utils.py:31-37 — "time_limit_feasible" is the post-2026-05-13
    # relabel for TimeLimit-with-incumbent; bare "time_limit" means no incumbent.
    SUCCESS = (
        "optimal",
        "feasible",
        "suboptimal",
        "time_limit_feasible",
        "objective_limit",
    )

    def _get_best_bound_safe(solver_obj, sol_obj) -> float | None:
        try:
            bb = getattr(sol_obj, "best_bound", None)
            if bb is not None:
                return float(bb)
        except Exception:
            pass
        try:
            if hasattr(solver_obj, "get_best_bound"):
                return float(solver_obj.get_best_bound())
        except Exception:
            pass
        return None

    results: dict[str, str] = {}
    still_undefined: list[tuple[str, float]] = []
    overall_start = time.time()

    for i, rid in enumerate(undefined_ids, start=1):
        nu_star = int(nu_witness.get(rid, 0))
        force_val = 1 - nu_star
        cname = f"STRICT_FIX_{rid}"
        probe_start = time.time()

        solver.add_constraint(
            name=cname,
            expression_map={f"NU_{rid}": 1.0},
            lb=float(force_val),
            ub=float(force_val),
            update_problem=True,
        )

        # Pass 1: existence (BestObjStop=T, no Cutoff)
        try:
            sol1 = solver.optimize()
            st1 = (getattr(sol1, "status", "") or "").lower()
            inc1 = getattr(sol1, "objective_value", None)
            bb1 = _get_best_bound_safe(solver, sol1)
        except Exception as e:
            logger.error("[%s-STRICT] %s pass-1 raised: %s", scan_label, rid, e)
            st1, inc1, bb1 = "error", None, None

        if (inc1 is not None) and (inc1 >= T - tol) and st1 in SUCCESS:
            results[rid] = "optional"
            solver.remove_constraint(cname)
            logger.warning(
                "[%s-STRICT] %d/%d %s → optional (existence, %.1fs)",
                scan_label,
                i,
                n_total,
                rid,
                time.time() - probe_start,
            )
            continue

        immediate_negative = (
            absence_status_certifies(st1)
            or (st1 == "optimal" and (inc1 is None or inc1 < T - tol))
            or (bb1 is not None and bb1 < T - tol)
        )
        if immediate_negative:
            cls = "always_absent" if nu_star == 1 else "always_present"
            results[rid] = cls
            solver.remove_constraint(cname)
            logger.warning(
                "[%s-STRICT] %d/%d %s → %s (proof from pass-1, %.1fs)",
                scan_label,
                i,
                n_total,
                rid,
                cls,
                time.time() - probe_start,
            )
            continue

        # Pass 2: proof (Cutoff=T)
        try:
            solver.set_parameter("Cutoff", T)
            sol2 = solver.optimize()
            st2 = (getattr(sol2, "status", "") or "").lower()
            inc2 = getattr(sol2, "objective_value", None)
            bb2 = _get_best_bound_safe(solver, sol2)
        except Exception as e:
            logger.error("[%s-STRICT] %s pass-2 raised: %s", scan_label, rid, e)
            st2, inc2, bb2 = "error", None, None
        finally:
            try:
                solver.set_parameter("Cutoff", -1)
            except Exception:
                pass

        elapsed_probe = time.time() - probe_start
        if (
            absence_status_certifies(st2)
            or (st2 == "optimal" and (inc2 is None or inc2 < T - tol))
            or (bb2 is not None and bb2 < T - tol)
        ):
            cls = "always_absent" if nu_star == 1 else "always_present"
            results[rid] = cls
            logger.warning(
                "[%s-STRICT] %d/%d %s → %s (proof from pass-2, %.1fs)",
                scan_label,
                i,
                n_total,
                rid,
                cls,
                elapsed_probe,
            )
        elif (inc2 is not None) and (inc2 >= T - tol) and st2 in SUCCESS:
            results[rid] = "optional"
            logger.warning(
                "[%s-STRICT] %d/%d %s → optional (existence from pass-2, %.1fs)",
                scan_label,
                i,
                n_total,
                rid,
                elapsed_probe,
            )
        else:
            # Strict pass exhausted budget without verdict.
            results[rid] = "undefined"
            still_undefined.append((rid, elapsed_probe))
            logger.error(
                "[%s-STRICT] %d/%d %s → STILL UNDEFINED after %.1fs "
                "(pass-2 status=%s, incumbent=%s, best_bound=%s, T=%.6f)",
                scan_label,
                i,
                n_total,
                rid,
                elapsed_probe,
                st2,
                inc2,
                bb2,
                T,
            )

        solver.remove_constraint(cname)

    elapsed_total = time.time() - overall_start
    logger.warning(
        "[%s-STRICT] Strict pass complete in %.1fs. Resolved: %d, still undefined: %d.",
        scan_label,
        elapsed_total,
        n_total - len(still_undefined),
        len(still_undefined),
    )

    if still_undefined and raise_on_undefined:
        details = ", ".join(f"{rid} ({t:.0f}s)" for rid, t in still_undefined)
        raise RuntimeError(
            f"MIN strict classification failed for {len(still_undefined)} "
            f"reaction(s) within the {time_limit_sec:.0f} s per-probe budget: "
            f"{details}. Bump `min_strict_time_limit_sec` in the config, or "
            "set `min_strict_classification: false` to accept undefined "
            "(not recommended for paper runs)."
        )

    return results
