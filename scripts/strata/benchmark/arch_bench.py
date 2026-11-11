#!/usr/bin/env python
"""Timing on the frozen registry: construction, then update-solve-return.

TWO OUTPUT CONTRACTS, named for the information delivered rather than for any
one API method, and identical in every arm:

    E0_ENDPOINT        objective, status, termination, and -- where the problem
                       class defines them -- the bound and gap. Native-reported
                       optimality is recorded SEPARATELY from independently
                       audited evidence; they are not the same claim.

    E1_AUDITED_PRIMAL  every required primal coordinate, thermodynamic
                       auxiliaries included, over the complete variable
                       registry; plus objective, status and termination; plus
                       the SAME independent row-residual, bound-violation,
                       integrality and objective-recomputation checks run in
                       every arm from the returned assignment.

E1 requires INFORMATION, not a particular container. Each route retrieves it
through its own efficient documented path -- optlang's batch ``primal_values``,
STRATA's ``Solution.primals``, gurobipy's batch ``getAttr("X", ...)``. No route
is forced to construct a convenience object it would not normally build, and
none is denied one it normally would.

The audit is the same code on every arm, so it is a constant additive term; it
is timed separately (``audit_s``) and can be removed from any interface
comparison without re-running anything.
"""

from __future__ import annotations

import argparse
import gc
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
#: ARCH_OUT redirects a whole campaign (registries read, artefacts written) to
#: another directory; unset, every path is the published v1 one.
OUT = ROOT / os.environ.get("ARCH_OUT", "results/strata/benchmark/run")

import arch_ledger as LED       # noqa: E402
import arch_registry as REG     # noqa: E402
import arch_routes as RT        # noqa: E402
import arch_provenance as PROV  # noqa: E402

unfx = float.fromhex
RUN_ID = "arch_bench"

#: frozen BEFORE the first outcome was seen
ACCEPT = {
    "row_residual_abs": 1e-6,
    "bound_violation_abs": 1e-6,
    "integrality_abs": 1e-6,
    "objective_recompute_rel": 1e-6,
    "accepted_status": "native OPTIMAL (Gurobi status code 2)",
    "lp_complementary_slackness_abs": 1e-6,
    "lp_stationarity_abs": 1e-6,
    "meaning": ("a numerical qualification under these stated allowances; NOT "
                "a proof of exact arithmetic and not a claim about the "
                "biology of the underlying model"),
}

#: LP and MILP are separate declared problem classes. Lumping them hides three
#: things at once: an LP solve returns duals and reduced costs that a MILP does
#: not have, half these parameters are meaningless on one side, and an LP solves
#: one to two orders of magnitude faster -- so the SAME absolute interface cost
#: is a completely different fraction of the total. A conclusion measured on
#: MILP does not transfer to LP, and must not be stated as if it did.
COMMON_PROFILE = {"Presolve": 0, "Method": 0, "Threads": 1, "Seed": 0,
                  "FeasibilityTol": 1e-7, "OptimalityTol": 1e-7,
                  "NumericFocus": 1, "ScaleFlag": -1, "LPWarmStart": 1,
                  "OutputFlag": 0}
#: only meaningful once there is a branch-and-bound tree
MILP_ONLY_PROFILE = {"MIPGap": 1e-6, "MIPGapAbs": 1e-8, "IntFeasTol": 1e-9,
                     "IntegralityFocus": 1, "MIPFocus": 0, "Cuts": -1,
                     "Heuristics": 0.05, "Symmetry": -1}
#: only meaningful when a continuous relaxation is what is being solved
LP_ONLY_PROFILE = {"Crossover": -1}
PROFILES = {"lp": {**COMMON_PROFILE, **LP_ONLY_PROFILE},
            "milp": {**COMMON_PROFILE, **MILP_ONLY_PROFILE}}
PROBLEM_CLASS = "milp"
PROFILE = PROFILES["milp"]

#: which of those each interface can express through its OWN public surface.
#: Recorded as a capability finding, not worked around silently.
EXPRESSIBLE = {
    "O": {"Presolve": "configuration.presolve (False->0, True->2, other->-1)",
          "Method": "configuration.lp_method / qp_method (both write Method)",
          "OutputFlag": "configuration.verbosity",
          "Threads": "not exposed",
          "MIPGap": "NOT EXPOSED -- optlang's gurobi Configuration has no "
                    "MIP-gap knob at all",
          "MIPGapAbs": "not exposed", "IntFeasTol": "configuration.tolerances.integrality",
          "FeasibilityTol": "configuration.tolerances.feasibility",
          "OptimalityTol": "configuration.tolerances.optimality",
          "_other": "not exposed"},
    "S": {"_all": "set_parameter(name, value) passes any Gurobi parameter"},
    "G": {"_all": "setParam -- the native surface itself"},
    "M": {"_all": "setParam -- the native surface itself"},
}


# --------------------------------------------------------------- audit
class Auditor:
    """One compiled copy of the row structure; identical checks in every arm."""

    def __init__(self, reg: dict) -> None:
        self.rows = [(r["sense"], unfx(r["rhs"]),
                      [(i, unfx(c)) for i, c in r["terms"]]) for r in reg["rows"]]
        self.lb = [unfx(v["lb"]) for v in reg["variables"]]
        self.ub = [unfx(v["ub"]) for v in reg["variables"]]
        self.obj = [unfx(v["obj"]) for v in reg["variables"]]
        self.disc = [i for i, v in enumerate(reg["variables"])
                     if v["vtype"] in ("B", "I")]
        #: column view of A, for the LP stationarity residual
        self.cols: list[list[tuple[int, float]]] = [[] for _ in reg["variables"]]
        for j, r in enumerate(reg["rows"]):
            for i, c in r["terms"]:
                self.cols[i].append((j, unfx(c)))
        self.senses = [r["sense"] for r in reg["rows"]]
        self.rhs = [unfx(r["rhs"]) for r in reg["rows"]]
        self.names = [v["name"] for v in reg["variables"]]
        self.const = unfx(reg["objective_constant"])

    def check(self, x: list[float], endpoint_obj: dict[int, float]) -> dict:
        worst_row = 0.0
        for sense, rhs, terms in self.rows:
            act = 0.0
            for i, c in terms:
                act += c * x[i]
            if sense == "<":
                worst_row = max(worst_row, act - rhs)
            elif sense == ">":
                worst_row = max(worst_row, rhs - act)
            else:
                worst_row = max(worst_row, abs(act - rhs))
        worst_b = 0.0
        for i, xi in enumerate(x):
            d = self.lb[i] - xi
            if d > worst_b:
                worst_b = d
            d = xi - self.ub[i]
            if d > worst_b:
                worst_b = d
        worst_i = 0.0
        for i in self.disc:
            d = abs(x[i] - round(x[i]))
            if d > worst_i:
                worst_i = d
        recomputed = sum(c * x[i] for i, c in endpoint_obj.items())
        return {"worst_row_residual": worst_row,
                "worst_bound_violation": worst_b,
                "worst_integrality": worst_i,
                "integrality_scope": len(self.disc),
                "coordinates_returned": len(x),
                "coordinates_required": len(self.names),
                "objective_recomputed": recomputed}

    def check_lp(self, x, y, rc, endpoint_obj, tol=1e-6):
        """The LP-only optimality evidence a MILP cannot supply.

        Two conditions are checked, both free of any sign convention:

        * complementary slackness on variables -- a nonzero reduced cost
          requires the variable to sit at one of its bounds;
        * complementary slackness on rows -- a nonzero dual requires the row
          to be tight.

        Stationarity IS sign-convention dependent (Gurobi's Pi sign follows
        ModelSense), so rather than assume one, both are evaluated and the
        better-fitting one is reported by name together with its residual. If
        neither fits, that is itself the finding.
        """
        viol_v = viol_r = 0
        worst_v = worst_r = 0.0
        for i, r_i in enumerate(rc):
            if abs(r_i) > tol:
                d = min(abs(x[i] - self.lb[i]), abs(x[i] - self.ub[i]))
                if d > tol:
                    viol_v += 1
                worst_v = max(worst_v, d)
        for j, y_j in enumerate(y):
            if abs(y_j) > tol and self.senses[j] != "=":
                act = 0.0
                for i, c in self.rows[j][2]:
                    act += c * x[i]
                d = abs(act - self.rhs[j])
                if d > tol:
                    viol_r += 1
                worst_r = max(worst_r, d)
        best = None
        for sign in (1.0, -1.0):
            worst = 0.0
            for i, terms in enumerate(self.cols):
                aty = 0.0
                for j, c in terms:
                    aty += c * y[j]
                worst = max(worst, abs(endpoint_obj.get(i, 0.0)
                                       - sign * aty - rc[i]))
            if best is None or worst < best[1]:
                best = ("c - A^T y - rc" if sign > 0 else "c + A^T y - rc", worst)
        return {"duals_returned": len(y), "reduced_costs_returned": len(rc),
                "cs_variable_violations": viol_v,
                "cs_worst_distance_to_a_bound": worst_v,
                "cs_row_violations": viol_r,
                "cs_worst_row_slack": worst_r,
                "stationarity_convention": best[0],
                "stationarity_residual": best[1]}


# --------------------------------------------------------------- drivers
class DriverG:
    """Direct native control. No framework between the caller and gurobipy."""

    route = "G"

    def __init__(self, handle):
        self.m = handle
        self.vars = self.m.getVars()

    def native(self):
        return self.m

    def set_objective(self, pairs, direction):
        for i, c in pairs:
            self.vars[i].Obj = c
        self.m.ModelSense = 1 if direction == "min" else -1
        self.m.update()

    def solve_E0(self):
        self.m.optimize()
        st = int(self.m.Status)
        ok = st == 2
        return {"status_native": st,
                "objective": self.m.ObjVal if ok else None,
                "bound": self.m.ObjBound if self.m.IsMIP else None,
                "gap": self.m.MIPGap if self.m.IsMIP else None,
                "native_reported_optimal": ok}, None

    def duals(self):
        t0 = time.monotonic()
        y = list(self.m.getAttr("Pi", self.m.getConstrs()))
        rc = list(self.m.getAttr("RC", self.vars))
        return y, rc, time.monotonic() - t0

    def solve_E1(self):
        f, _ = self.solve_E0()
        t0 = time.monotonic()
        x = list(self.m.getAttr("X", self.vars))
        t_get = time.monotonic() - t0
        # this route was built in registry order, so positional identity is
        # already registry identity: the alignment step is genuinely free here
        # and is recorded as zero rather than omitted.
        return f, x, {"retrieve_s": t_get, "align_s": 0.0}


class DriverS:
    """STRATA's own solver interface, driven by its documented operations."""

    route = "S"

    def __init__(self, handle):
        self.si, self.m = handle
        self._last = None

    def native(self):
        return self.m

    def set_objective(self, pairs, direction):
        for i, c in pairs:
            self.si.change_objective_coefficient(
                self._name[i], c, update_problem=False)
        self.si.change_objective_direction(direction)

    def bind_names(self, names, rownames=()):
        self._name = names
        self._rows = list(rownames)

    def duals(self):
        """STRATA's optimize() already fetched these, so the marginal cost here
        is the name alignment only. That is recorded, not hidden: the retrieval
        itself is inside solve_E1's retrieve_s for this route and outside it for
        the other two, and the report says so."""
        t0 = time.monotonic()
        if self._last is not None:
            d, r = self._last.duals, self._last.reduced_costs
        else:
            # extraction-only: read them the way a caller who did not go
            # through optimize() would, the same as get_primal_values there
            d, r = self.si.get_dual_values(), self.si.get_reduced_costs()
        y = [d.get(n, 0.0) for n in self._rows]
        rc = [r.get(n, 0.0) for n in self._name]
        return y, rc, time.monotonic() - t0

    def solve_E0(self):
        val = self.si.slim_optimize()
        st = int(self.m.Status)
        ok = st == 2
        return {"status_native": st, "status_framework": self.si.get_status(),
                "objective": val,
                "bound": self.m.ObjBound if self.m.IsMIP else None,
                "gap": self.m.MIPGap if self.m.IsMIP else None,
                "native_reported_optimal": ok}, None

    def solve_E1(self):
        t0 = time.monotonic()
        sol = self.si.optimize()
        t_get = time.monotonic() - t0
        self._last = sol
        st = int(self.m.Status)
        t0 = time.monotonic()
        x = [sol.primals[n] for n in self._name]
        t_align = time.monotonic() - t0
        return ({"status_native": st, "status_framework": sol.status,
                 "objective": sol.objective_value,
                 "bound": sol.best_bound,
                 "gap": self.m.MIPGap if self.m.IsMIP else None,
                 "native_reported_optimal": st == 2},
                x, {"retrieve_s": t_get, "align_s": t_align})


class DriverO:
    """optlang, driven only through operations optlang itself supports."""

    route = "O"

    def __init__(self, handle):
        self.mo = handle
        self.m = handle.problem

    def native(self):
        return self.m

    def bind_vars(self, order):
        self._v = order          # optlang Variable objects, registry order

    def set_objective(self, pairs, direction):
        self.mo.objective.direction = direction
        self.mo.objective.set_linear_coefficients(
            {self._v[i]: c for i, c in pairs})

    def solve_E0(self):
        status = self.mo.optimize()
        st = int(self.m.Status)
        return {"status_native": st, "status_framework": status,
                "objective": self.mo.objective.value,
                # optlang exposes no bound/gap accessor; read natively and
                # recorded as an interface capability gap, not a route defect.
                "bound": self.m.ObjBound if self.m.IsMIP else None,
                "gap": self.m.MIPGap if self.m.IsMIP else None,
                "native_reported_optimal": st == 2}, None

    def solve_E1(self):
        f, _ = self.solve_E0()
        t0 = time.monotonic()
        prim = self.mo.primal_values          # optlang's own batch retrieval
        t_get = time.monotonic() - t0
        t0 = time.monotonic()
        x = [prim[n] for n in self._names]
        t_align = time.monotonic() - t0
        return f, x, {"retrieve_s": t_get, "align_s": t_align}

    def bind_names(self, names, rownames=()):
        self._names = names
        self._rows = list(rownames)

    def duals(self):
        t0 = time.monotonic()
        sp = self.mo.shadow_prices          # optlang's own batch accessors
        rcs = self.mo.reduced_costs
        y = [sp[n] for n in self._rows]
        rc = [rcs[n] for n in self._names]
        return y, rc, time.monotonic() - t0


#: route P is optlang too -- the same driver, a different way of BUILDING
#: route M is gurobipy too -- the same driver, built through the matrix API
DRIVERS = {"G": DriverG, "M": DriverG, "S": DriverS, "O": DriverO, "P": DriverO}


def make_driver(route, handle, reg):
    d = DRIVERS[route](handle)
    names = [v["name"] for v in reg["variables"]]
    rownames = [r["name"] for r in reg["rows"]]
    if route == "S":
        d.bind_names(names, rownames)
    if route in ("O", "P"):
        d.bind_names(names, rownames)
        d.bind_vars([handle.variables[n] for n in names])
    return d


def read_back(gm) -> dict:
    return {k: gm.getParamInfo(k)[2] for k in list(PROFILE) + ["TimeLimit"]}


def condition(route, driver, reg, time_limit):
    """Apply the profile through the route's own surface where it exists, and
    natively where the interface cannot express it. Then read every value back
    off the native model so the settings table states what was ACTUALLY in
    force, not what was requested."""
    gm = driver.native()
    if route in ("O", "P"):
        cfg = driver.mo.configuration
        cfg.presolve = False               # -> Presolve 0; also disables the
        cfg.verbosity = 0                  # silent Presolve=2 retry in optimize
        cfg.tolerances.feasibility = PROFILE["FeasibilityTol"]
        cfg.tolerances.optimality = PROFILE["OptimalityTol"]
        if "IntFeasTol" in PROFILE:        # MILP class only
            cfg.tolerances.integrality = PROFILE["IntFeasTol"]
        cfg.lp_method = "primal"           # -> Method 0
    elif route == "S":
        for k, v in PROFILE.items():
            driver.si.set_parameter(k, v)
    for k, v in PROFILE.items():           # everything the interface cannot say
        gm.setParam(k, v)
    gm.setParam("TimeLimit", time_limit)
    gm.update()
    return read_back(gm)


# --------------------------------------------------------------- sections
#: The three measurement phases, named for what they measure. They were
#: numbered 6.1 / 6.2 / 6.3 after the sections of the work order that
#: commissioned them, which means nothing to a reader of a figure caption.
#: The old numbers are still accepted on the command line so existing scripts
#: do not silently select NOTHING, but they are not written anywhere new.
SECTIONS = ("construction", "solve_loop", "extraction")
SECTION_ALIASES = {"61": "construction", "62": "solve_loop", "63": "extraction"}


#: ticks per second of the per-process CPU counters in /proc/<pid>/stat
_CLK_TCK = os.sysconf("SC_CLK_TCK") if hasattr(os, "sysconf") else 100


def _proc_cpu_ticks() -> dict:
    """{pid: (comm, utime+stime ticks)} for every process, read from /proc.

    The same counters ``ps`` reads, but read in-process: no child is forked
    from the benchmark next to a timed build. Empty where /proc is absent.
    """
    out = {}
    try:
        pids = [n for n in os.listdir("/proc") if n.isdigit()]
    except OSError:
        return out
    for name in pids:
        try:
            with open(f"/proc/{name}/stat", "rb") as fh:
                raw = fh.read()
        except OSError:
            continue                      # the process exited meanwhile
        lo, hi = raw.find(b"("), raw.rfind(b")")
        f = raw[hi + 2:].split()
        try:                              # fields 14/15 = utime/stime
            out[int(name)] = (raw[lo + 1:hi].decode(errors="replace"),
                              int(f[11]) + int(f[12]))
        except (IndexError, ValueError):
            continue
    return out


def machine_snapshot() -> dict:
    """Load average and per-process CPU counters, taken OUTSIDE a timed region."""
    ticks = _proc_cpu_ticks()
    return {"t": time.monotonic(), "load": list(os.getloadavg()),
            "ticks": ticks}


def machine_interval(a: dict, b: dict, top: int = 5,
                     own_pid: int | None = None) -> dict:
    """What the rest of the machine did between two snapshots.

    ``busiest_others`` ranks every OTHER process by the CPU it used inside the
    interval (percent of one core; a multi-threaded process can exceed 100).
    Unlike ``ps``'s %CPU, which averages over a process's whole lifetime, this
    is the load that actually competed with the build being timed.
    """
    own = os.getpid() if own_pid is None else own_pid
    dt = max(b["t"] - a["t"], 1e-9)
    used = []
    for pid, (comm, t1) in b["ticks"].items():
        if pid == own or pid not in a["ticks"]:
            continue
        d = t1 - a["ticks"][pid][1]
        if d > 0:
            used.append((100.0 * d / _CLK_TCK / dt, pid, comm))
    used.sort(reverse=True)
    return {"interval_s": dt,
            "load1_start": a["load"][0], "load1_end": b["load"][0],
            "load5_start": a["load"][1], "load5_end": b["load"][1],
            "others_cpu_pct_total": sum((u[0] for u in used), 0.0),
            "busiest_others": [{"pid": pid, "comm": comm, "cpu_pct": round(pct, 1)}
                               for pct, pid, comm in used[:top]]}


#: collections per generation since the last reset; written by _count_gc, a
#: gc.callbacks hook registered outside every timed region
_GC_COUNTS = [0, 0, 0]


def _count_gc(phase, info):
    if phase == "start":
        _GC_COUNTS[info["generation"]] += 1


def settle_heap():
    """Collect, then move every surviving object to the permanent generation.

    A frozen object is never traversed again by a collection, so the
    registry (and whatever the warm-up imported) stops being re-walked by the
    generation-2 collections that the quiet-window construction re-run found inside timed builds.
    """
    gc.collect()
    gc.freeze()


def load_registry(case, problem_class, gc_control=True):
    reg = REG.load(REG.registry_path(case, problem_class))
    if gc_control:
        settle_heap()
    return reg


def _timed_build(route, reg, gc_control=True):
    """One build, with the machine recorded before and after the timed region.

    With ``gc_control`` a full collection runs just before the clock starts,
    so no garbage left by the previous build is collected inside this one.
    ``gc_collections`` counts the collections per generation (0, 1, 2) that
    started inside the timed region; it is recorded with gc_control off too.
    """
    m0 = machine_snapshot()
    if gc_control:
        gc.collect()
    _GC_COUNTS[:] = [0, 0, 0]
    t0 = time.monotonic()
    handle, t = RT.BUILDERS[route](reg)
    wall = time.monotonic() - t0
    counts = list(_GC_COUNTS)
    return handle, t, wall, machine_interval(m0, machine_snapshot()), counts


def section_construction(reg, case, builds, records, routes=("G", "S", "O"),
                         warmup_builds=1, gc_control=True):
    """Construction, with the build ORDER counterbalanced and every route warmed.

    The solve loop rotates route order between blocks; this phase did not, and
    always built in the listed order. Whichever route went first therefore
    absorbed every per-repetition warm-up -- allocator state, page cache, CPU
    frequency ramp -- and that cost was then read as a property of the route.
    It showed: Yeast8.3.4's LP construction made the direct-native control look
    SLOWER than STRATA, which is backwards, because its first-position builds
    were bimodal and the n=5 median landed on the slow mode.

    Position is now rotated cyclically, so over n repetitions each route takes
    each position an equal number of times (and as equal as the count allows
    when repetitions are not a multiple of the number of routes). This is the
    phase Figure 2 is built from, so the bias had to go before it is rendered.

    Rotation alone did not remove a FIRST-CALL cost. ``build_S`` imports
    STRATA's optimization and solver modules inside the timed call, while the
    optlang route's imports had already happened before timing (the provenance
    collector imports optlang). In the solve-and-extraction benchmark that put a constant 0.55-0.62 s
    on STRATA's repetition 0 in all six problems. Each route therefore gets
    ``warmup_builds`` untimed constructions before repetition 0, every route
    the same number, so no route pays a once-per-process cost inside a timed
    repetition. They are kept as ``construction_warmup`` records -- visible,
    never pooled with ``construction``. ``warmup_builds=0`` reproduces v2.

    Every build, warm-up included, records the 1-min and 5-min load average at
    its start and end and the busiest OTHER processes over its interval
    (``machine``), all sampled outside the timed region.

    GARBAGE COLLECTION. The quiet-window construction re-run found full collections,
    which walk the registry the harness keeps alive, landing inside some timed
    builds (+0.05-0.14 s), so a median of 5 fell on fast or slow builds by
    chance. With ``gc_control`` (the default) the heap is frozen after the
    warm-up (and, in ``main``, after the registry loads) and a full
    collection runs just before every timed build, outside the clock; every
    route is treated identically. Each record carries ``gc_collections``, the
    per-generation count of collections inside its timed region.
    ``gc_control=False`` reproduces the quiet-window construction re-run (the counts are still kept).
    """
    order = list(routes)
    gc.callbacks.append(_count_gc)
    try:
        _construction_builds(reg, builds, records, order, warmup_builds,
                             gc_control)
    finally:
        gc.callbacks.remove(_count_gc)


def _construction_builds(reg, builds, records, order, warmup_builds,
                         gc_control):
    for w in range(warmup_builds):
        for route in order:
            if not LED.may_launch():
                return
            handle, t, wall, machine, gcn = _timed_build(route, reg, gc_control)
            records.append({"kind": "construction_warmup", "route": route,
                            "label": RT.ROUTE_LABELS[route], "warmup": w,
                            "wall_s": wall,
                            "components_total_s": t["total_s"],
                            "gc_collections": gcn,
                            "machine": machine})
            print(f"  construction warm-up {w} {route}: wall {wall:8.3f} s "
                  f"(components {t['total_s']:.3f})", flush=True)
            del handle
    if gc_control:
        settle_heap()
    for b in range(builds):
        seq = order[b % len(order):] + order[:b % len(order)]
        for route in seq:
            if not LED.may_launch():
                return
            handle, t, wall, machine, gcn = _timed_build(route, reg, gc_control)
            records.append({"kind": "construction", "route": route,
                            "label": RT.ROUTE_LABELS[route], "rep": b,
                            "build_position": seq.index(route),
                            "wall_s": wall,
                            "gc_collections": gcn,
                            "gc_control": gc_control,
                            "machine": machine,
                            "interface_objects_s": t.get("interface_objects_s"),
                            "rows_s": t.get("rows_s") or t.get("native_emit_s"),
                            "rows_phase_name": ("native_emit_s" if route == "S"
                                                else "rows_s"),
                            "native_flush_s": t.get("native_flush_s"),
                            "components_total_s": t["total_s"]})
            print(f"  construction rep {b} {route}: {t['total_s']:8.3f} s "
                  f"(objects {t.get('interface_objects_s', 0):.3f} / "
                  f"rows {(t.get('rows_s') or t.get('native_emit_s', 0)):.3f} / "
                  f"flush {t.get('native_flush_s', 0):.3f})", flush=True)
            del handle


def section_solve_loop(reg, case, blocks, n_end, records, auditor,
               routes=("G", "S", "O")):
    names = [v["name"] for v in reg["variables"]]
    vidx = {n: i for i, n in enumerate(names)}
    flux = reg["flux_map"]
    #: documented registry order, NOT fastest-first
    targets = [rid for rid in list(flux)[: n_end]]
    base_obj = [(i, unfx(v["obj"])) for i, v in enumerate(reg["variables"])
                if unfx(v["obj"]) != 0.0]
    order = list(routes)

    for block in range(blocks):
        routes = order if block % 2 == 0 else list(reversed(order))
        for route in routes:
            if not LED.may_launch():
                return targets
            handle, bt = RT.BUILDERS[route](reg)
            driver = make_driver(route, handle, reg)
            eff = condition(route, driver, reg, LED.time_limit_for(PROBLEM_CLASS))
            mismatched = {k: (PROFILE[k], eff[k]) for k in PROFILE
                          if abs(float(eff[k]) - float(PROFILE[k])) > 1e-12}

            # conditioning solve on the registry's OWN objective, charged to
            # the setup budget and never reported as a measurement
            aid = LED.reserve("setup", PROBLEM_CLASS, route=route, case_id=case,
                              operation="conditioning", block=block,
                              run_id=RUN_ID)
            LED.native_started(aid)
            driver.set_objective(base_obj, "max" if reg["model_sense"] == -1 else "min")
            gm = driver.native()          # bound HERE, not later in the loop
            f0, _ = driver.solve_E0()
            LED.finish(aid, "completed", str(f0["status_native"]))
            # status alone is not enough: a MILP that terminates at the time
            # limit reports a usable-looking objective, so the bound and gap
            # are recorded too and optimality is stated explicitly rather than
            # left to be inferred from the objective's plausibility.
            records.append({"kind": "conditioning", "route": route,
                            "block": block, "label": RT.ROUTE_LABELS[route],
                            "objective": f0["objective"],
                            "status_native": f0["status_native"],
                            "native_reported_optimal":
                                f0["status_native"] == 2,
                            "bound": (float(gm.ObjBound)
                                      if gm.IsMIP and gm.SolCount else None),
                            "gap": (float(gm.MIPGap)
                                    if gm.IsMIP and gm.SolCount else None),
                            "solver_runtime_s": float(gm.Runtime),
                            "effective_params": eff,
                            "params_not_in_force": mismatched,
                            "build_total_s": bt["total_s"]})
            print(f"  solve_loop block {block} {route}: conditioned obj="
                  f"{f0['objective']} status={f0['status_native']}"
                  f"{'' if f0['status_native'] == 2 else ' <<< NOT OPTIMAL'} "
                  f"unmatched={list(mismatched)}", flush=True)

            zero = [(i, 0.0) for i, _ in base_obj]
            for contract in ("E0_ENDPOINT", "E1_AUDITED_PRIMAL"):
                for rid in targets:
                    fi, ri = vidx[flux[rid]["forward"]], vidx[flux[rid]["reverse"]]
                    for direction in ("max", "min"):
                        if not LED.may_launch():
                            return targets
                        aid = LED.reserve(
                            "measured", PROBLEM_CLASS, route=route, case_id=case,
                            contract=contract, operation="update_solve_return",
                            block=block, endpoint=f"{rid}:{direction}",
                            run_id=RUN_ID)
                        pairs = zero + [(fi, 1.0), (ri, -1.0)]
                        t0 = time.monotonic()
                        driver.set_objective(pairs, direction)
                        update_s = time.monotonic() - t0
                        LED.native_started(aid)
                        t0 = time.monotonic()
                        if contract == "E0_ENDPOINT":
                            fields, x = driver.solve_E0()
                            split, y, rcv = {}, None, None
                        else:
                            fields, x, split = driver.solve_E1()
                            y = rcv = None
                            if PROBLEM_CLASS == "lp":
                                # an LP caller receives duals and reduced costs;
                                # a MILP caller has neither, so this is part of
                                # the CONTRACT for this class, not an extra
                                y, rcv, t_d = driver.duals()
                                split["duals_s"] = t_d
                        return_s = time.monotonic() - t0
                        gm = driver.native()
                        rec = {"kind": "endpoint", "route": route,
                               "label": RT.ROUTE_LABELS[route], "block": block,
                               "contract": contract, "endpoint": rid,
                               "direction": direction,
                               "update_s": update_s,
                               "solve_and_return_s": return_s,
                               "solver_runtime_s": float(gm.Runtime),
                               "iterations": float(gm.IterCount),
                               "nodes": float(gm.NodeCount),
                               "ready_result_s": update_s + return_s,
                               **{f"ret_{k}": v for k, v in split.items()},
                               **{f"f_{k}": v for k, v in fields.items()}}
                        if x is not None:
                            t0 = time.monotonic()
                            rec["audit"] = auditor.check(
                                x, {fi: 1.0, ri: -1.0})
                            if y is not None:
                                rec["audit"].update(auditor.check_lp(
                                    x, y, rcv, {fi: 1.0, ri: -1.0},
                                    tol=ACCEPT["lp_complementary_slackness_abs"]))
                            rec["audit_s"] = time.monotonic() - t0
                            rec["ready_result_minus_audit_s"] = rec["ready_result_s"]
                        LED.finish(aid, "completed", str(fields["status_native"]))
                        records.append(rec)
                        # restore, so the next cell starts from the same state
                        driver.set_objective([(fi, 0.0), (ri, 0.0)], direction)
                n = sum(1 for r in records if r["kind"] == "endpoint"
                        and r["route"] == route and r["block"] == block
                        and r["contract"] == contract)
                print(f"      {contract}: {n} cells", flush=True)
            del handle, driver
    return targets


def section_extraction(reg, case, records, auditor, reps,
               routes=("G", "S", "O")):
    """Extraction ONLY, on an already-solved state. Nothing re-optimises.

    Logged to the ledger's separate extraction table; these consume no part of
    the native-call budget, because they issue no native call.
    """
    names = [v["name"] for v in reg["variables"]]
    vidx = {n: i for i, n in enumerate(names)}
    flux = reg["flux_map"]
    rid = list(flux)[0]
    fi, ri = vidx[flux[rid]["forward"]], vidx[flux[rid]["reverse"]]
    for route in routes:
        if not LED.may_launch():
            return
        handle, _ = RT.BUILDERS[route](reg)
        driver = make_driver(route, handle, reg)
        condition(route, driver, reg, LED.time_limit_for(PROBLEM_CLASS))
        aid = LED.reserve("setup", PROBLEM_CLASS, route=route, case_id=case,
                          operation="extraction_base_solve", run_id=RUN_ID)
        LED.native_started(aid)
        driver.set_objective([(fi, 1.0), (ri, -1.0)], "max")
        driver.solve_E0()
        LED.finish(aid, "completed", "solved once for extraction")
        gm = driver.native()
        runtime_before = float(gm.Runtime)
        for rep in range(reps):
            t0 = time.monotonic()
            if route in ("G", "M"):
                x = list(gm.getAttr("X", gm.getVars()))
                t_get = time.monotonic() - t0
                t_align = 0.0
            elif route == "S":
                p = driver.si.get_primal_values()
                t_get = time.monotonic() - t0
                t0 = time.monotonic()
                x = [p[n] for n in names]
                t_align = time.monotonic() - t0
            else:
                p = driver.mo.primal_values
                t_get = time.monotonic() - t0
                t0 = time.monotonic()
                x = [p[n] for n in names]
                t_align = time.monotonic() - t0
            t_dual = 0.0
            if PROBLEM_CLASS == "lp":
                _, _, t_dual = driver.duals()
            el = t_get + t_align + t_dual
            LED.log_extraction(route, case, f"E1_AUDITED_PRIMAL[{PROBLEM_CLASS}]",
                               el, note="no native call issued")
            records.append({"kind": "extraction_only", "route": route,
                            "label": RT.ROUTE_LABELS[route], "rep": rep,
                            "retrieval_s": el, "retrieve_s": t_get,
                            "align_s": t_align, "duals_s": t_dual,
                            "problem_class": PROBLEM_CLASS,
                            "coordinates": len(x),
                            "solver_runtime_unchanged": float(gm.Runtime) == runtime_before})
        print(f"  extraction {route}: {reps} extractions, "
              f"median {sorted(r['retrieval_s'] for r in records if r['kind']=='extraction_only' and r['route']==route)[reps//2]:.4f} s, "
              f"solver Runtime unchanged={float(gm.Runtime) == runtime_before}",
              flush=True)
        del handle, driver


def refuse_if_cannot_launch(what: str) -> None:
    """A run that cannot launch must FAIL, not quietly produce nothing.

    Every measurement loop here is guarded by ``may_launch()``. When the phase
    window has expired or the call budget is spent, those guards break out of
    the loop -- and without this check the script then writes a results file
    with zero records and exits 0. That happened: a full re-run "completed" six
    seconds per cell, wrote empty benches over good ones, and reported success,
    because phase v4's launch window had closed overnight.

    Silence is the one outcome a measurement harness must never produce.
    """
    t = LED.totals()
    if not LED.may_launch():
        left = LED.seconds_left()
        raise SystemExit(
            f"REFUSING TO START {what}: phase {LED.PHASE_ID} cannot launch. "
            f"{t['reserved']}/{LED.MAX_NATIVE_CALLS} calls reserved "
            f"({t['remaining']} left), {left / 3600:.1f} h of the "
            f"{LED.WINDOW_HOURS} h window remain and launching stops at "
            f"{LED.STOP_LAUNCHING_HOURS} h. Open a new phase rather than "
            f"writing empty results over good ones.")
    if t["remaining"] <= 0:
        raise SystemExit(
            f"REFUSING TO START {what}: native-call budget exhausted "
            f"({t['reserved']}/{LED.MAX_NATIVE_CALLS}).")


def refuse_if_nothing_measured(records: list, what: str,
                               sections: set | None = None) -> None:
    """Never write a results file that measured nothing it was asked to.

    The check has to be relative to what was REQUESTED. An earlier version
    demanded endpoint records unconditionally, which refused a perfectly valid
    ``--sections construction,extraction`` run -- the guard against silence
    became a guard against a legitimate partial run. What it must catch is a
    phase that was asked for and produced nothing.
    """
    sections = sections or {"solve_loop"}
    produced = {r.get("kind") for r in records}
    expected = {"construction": "construction", "solve_loop": "endpoint",
                "extraction": "extraction_only"}
    missing = [sec for sec in sections
               if expected.get(sec) and expected[sec] not in produced]
    if missing:
        raise SystemExit(
            f"REFUSING TO WRITE {what}: section(s) {missing} were requested "
            f"but produced no records (got kinds {sorted(k for k in produced if k)}). "
            f"This is the silent-skip failure; check the ledger.")
    if not records:
        raise SystemExit(f"REFUSING TO WRITE {what}: no records at all.")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="PUB_EC")
    ap.add_argument("--sections", default=",".join(SECTIONS))
    ap.add_argument("--endpoints", type=int, default=8)
    ap.add_argument("--blocks", type=int, default=3)
    ap.add_argument("--builds", type=int, default=11)
    ap.add_argument("--warmup-builds", type=int, default=1,
                    help="untimed constructions per route before repetition 0 "
                         "(0 reproduces the harness of the solve-and-extraction benchmark)")
    ap.add_argument("--no-gc-control", dest="gc_control", action="store_false",
                    help="no gc.freeze after load/warm-up and no gc.collect "
                         "before each timed build (reproduces the quiet-window construction re-run)")
    ap.add_argument("--extraction-reps", type=int, default=5)
    ap.add_argument("--routes", default="G,S,O")
    ap.add_argument("--tag", default="")
    ap.add_argument("--run-id", default="arch_bench")
    ap.add_argument("--problem-class", default="milp", choices=["lp", "milp"])
    a = ap.parse_args()
    want = {SECTION_ALIASES.get(x.strip(), x.strip())
            for x in a.sections.split(",")}
    unknown = want - set(SECTIONS)
    if unknown:
        raise SystemExit(f"unknown section(s) {sorted(unknown)}; "
                         f"expected any of {list(SECTIONS)}")
    routes = tuple(a.routes.split(","))

    global RUN_ID, PROBLEM_CLASS, PROFILE
    RUN_ID = a.run_id
    PROBLEM_CLASS = a.problem_class
    PROFILE = PROFILES[PROBLEM_CLASS]
    LED.start()
    refuse_if_cannot_launch("arch_bench")
    provenance = PROV.collect()          # at START: the load the run began under
    t_run0 = time.monotonic()
    reg = load_registry(a.case, PROBLEM_CLASS, a.gc_control)
    declared = reg.get("problem_class", "milp")
    if declared != PROBLEM_CLASS:
        raise SystemExit(f"registry declares problem_class={declared!r} but "
                         f"--problem-class={PROBLEM_CLASS!r} was requested")
    auditor = Auditor(reg)
    records, targets = [], []
    if "construction" in want:
        section_construction(reg, a.case, a.builds, records, routes,
                             warmup_builds=a.warmup_builds,
                             gc_control=a.gc_control)
    if "solve_loop" in want:
        targets = section_solve_loop(reg, a.case, a.blocks, a.endpoints,
                                     records, auditor, routes)
    if "extraction" in want:
        section_extraction(reg, a.case, records, auditor,
                           a.extraction_reps, routes)

    refuse_if_nothing_measured(records, "arch_bench", want)
    # A full run gets a plain, stable name; a partial run says which phases
    # it holds, so a subset can never be mistaken for a complete cell.
    suffix = "" if want == set(SECTIONS) else "_" + "_".join(
        s for s in SECTIONS if s in want)
    dest = OUT / f"bench_{a.case}_{PROBLEM_CLASS}{suffix}{a.tag}.json"
    dest.write_text(json.dumps(
        {"case": a.case, "problem_class": PROBLEM_CLASS,
         "registry_hashes": reg["hashes"], "routes": routes,
         "sections": sorted(want),
         "construction_warmup_builds": a.warmup_builds,
         "construction_gc_control": a.gc_control,
         "acceptance": ACCEPT, "profile_requested": PROFILE,
         "profiles_by_class": PROFILES,
         "interface_capability": EXPRESSIBLE, "targets": targets,
         "provenance": provenance,
         "run_wall_s": time.monotonic() - t_run0,
         "load_at_end": list(os.getloadavg()),
         "records": records}, indent=2, default=str) + "\n")
    print(f"  wrote {os.path.relpath(dest, ROOT)} records={len(records)}", flush=True)
    print(f"  ledger {json.dumps(LED.totals())}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
