#!/usr/bin/env python3
"""How often were numerical negative decisions wrong when checked independently?

Solver-free reanalysis of recorded CENSUS evidence (2026-09-11 .. 2026-10-05).
Standard library only; run with ``python3 -I -B``. Starts no optimiser.

A *numerical negative decision* is a floating-point solver verdict that implies
absence: a reaction excluded from a union at an absolute ceiling, a closed
union, an "optimal" minimum or certified lower bound on k*, or an infeasible
query/task. For every such decision found in the parsed records, this script
looks for a later independent check (exact rational SMT refutation, exact
rational point, analytical truth of a constructed family, independent
floating-point reference or fully audited point, a second solver, a
presolve-off re-solve, or a partial audit) and classifies the decision as
CONFIRMED, CONTRADICTED, UNRESOLVED (check attempted but inconclusive) or
NOT-CHECKED.

Transfer rules (no family is assumed equal without a recorded digest match):
* an exact refutation at (ceiling C, activity floor e) confirms a numerical
  exclusion at (C' <= C, e' >= e) on the same physical problem;
* a point with support size s and smallest active |flux| f contradicts an
  exclusion of any of its support reactions at (C' >= s, e' <= f), and any
  minimum lower bound L > s, and any infeasibility of the corresponding query.

Outputs (new directory only): results/census/numerical_reliability/
summary.json, table.tsv, README.md.

Options (release copy): ``--data-root DIR`` is the folder that holds
``results/census/`` (default: this checkout; ``data/archive`` for the unpacked
data archive) and ``--out-dir DIR`` the folder the three outputs go to
(default: ``results/census/numerical_reliability/`` under the data
root, where the recorded outputs are). The one configuration file it reads
(``configs/census/soundness_replay/REPLAY_CONTRACT.md``) comes from
this checkout. Input paths are recorded relative to the data root; paths
named inside the records are read through ``scripts/census/recorded_names.json``
where a release renames the record folders. The analysis itself is the
recorded one (``a46c3547``).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path

_AP = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
_AP.add_argument("--data-root", type=Path, default=None,
                 help="folder holding results/census/ (default: this checkout)")
_AP.add_argument("--out-dir", type=Path, default=None,
                 help="output folder (default: results/census/numerical_reliability/ under the data root)")
_AP.add_argument("--questions", action="store_true",
                 help="also write questions.tsv, one row per question with its outcome per evidence route "
                      "(read by summarise_numerical_reliability.py: the S1 5.9 populations and tables)")
_ARGS = _AP.parse_args()
CODE_ROOT = Path(__file__).resolve().parents[2]
REPO = _ARGS.data_root.resolve() if _ARGS.data_root else CODE_ROOT
RC = "results/census/"
OUT = _ARGS.out_dir.resolve() if _ARGS.out_dir else REPO / RC / "numerical_reliability"

INPUTS: dict[str, str] = {}
_CACHE: dict[str, object] = {}
# A release snapshot renames the record folders and ships the map (recorded name -> folder);
# paths taken from inside the records keep the recorded names and are read through it.
# The working repository has no such file, so nothing is renamed there.
try:
    _FOLDERS = json.loads((CODE_ROOT / "scripts/census/recorded_names.json").read_bytes())["folders"]
except FileNotFoundError:
    _FOLDERS = {}


_RECORDED = {folder: name for name, folder in _FOLDERS.items()}


def _here(rel: str) -> str:
    parts = rel.split("/")
    if len(parts) > 2 and parts[:2] == ["results", "census"] and parts[2] in _FOLDERS:
        parts[2] = _FOLDERS[parts[2]]
    return "/".join(parts)


_RELOC = json.loads((REPO / RC / "artifact_relocations.json").read_bytes())
OLD_PATHS = set(_RELOC["relocations"]) | {_here(p) for p in _RELOC["relocations"]}
INPUTS[RC + "artifact_relocations.json"] = hashlib.sha256(
    (REPO / RC / "artifact_relocations.json").read_bytes()).hexdigest()
FORBIDDEN = ("/release/", "/extract/", "numerical_reliability_", "/numerical_reliability/")


def _deposited_inventory():
    """In a release layout, the paths of the deposited records (the data archive manifest);
    an input that is not one of them (a copy, a review or working file) is refused."""
    if not _FOLDERS:
        return None
    try:
        manifest = json.loads((CODE_ROOT / "scripts/census/data_archive_manifest.json").read_bytes())
    except FileNotFoundError:
        return None
    return {m["path"] for m in manifest.get("members", [])} or None


DEPOSITED = _deposited_inventory()


def _check_input(rel: str) -> None:
    if any(f in rel for f in FORBIDDEN):
        raise ValueError(f"non-canonical copy refused: {rel}")
    if DEPOSITED is not None and rel not in DEPOSITED:
        raise ValueError(f"not a deposited record (scripts/census/data_archive_manifest.json): {rel}")

GUROBI = "Gurobi 12.0.3"
SCIP = "SCIP (PySCIPOpt 6.2.1)"
OUTCOMES = ("CONFIRMED", "CONTRADICTED", "UNRESOLVED", "NOT-CHECKED")
STRENGTH_ORDER = ["exact", "analytic", "float_reference", "second_solver",
                  "presolve_resolve", "partial_audit", "none"]


def load(rel: str):
    """Read one canonical evidence file once; refuse relocated/duplicate copies."""
    rel = str(rel)
    if rel.startswith(str(REPO)):
        rel = str(Path(rel).relative_to(REPO))
    rel = _here(rel)
    if rel in OLD_PATHS:
        raise ValueError(f"pre-relocation path {rel}; resolve via artifact_relocations.json")
    _check_input(rel)
    if rel in _CACHE:
        return _CACHE[rel]
    raw = (REPO / rel).read_bytes()
    INPUTS[rel] = hashlib.sha256(raw).hexdigest()
    data = json.loads(gzip.decompress(raw) if rel.endswith(".gz") else raw)
    _CACHE[rel] = data
    return data


def read_text(rel: str) -> str:
    # configs/ ship with the code; results/ come from the data root
    rel = _here(rel)
    if not rel.startswith("configs/"):
        _check_input(rel)
    raw = ((CODE_ROOT if rel.startswith("configs/") else REPO) / rel).read_bytes()
    INPUTS[rel] = hashlib.sha256(raw).hexdigest()
    return raw.decode()


def h(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()[:12]


def floor_class(eps) -> str:
    if eps is None:
        return "other"
    for label, v in (("1e-7", 1e-7), ("1e-6", 1e-6), ("1e-5", 1e-5)):
        if abs(float(eps) - v) <= v * 1e-9:
            return label
    return "other"


def gparams(policy: dict | None, extra: str = "") -> str:
    if not policy:
        return extra
    keys = (("presolve", "Presolve"), ("numeric_focus", "NumericFocus"),
            ("feasibility_tol", "FeasTol"), ("integrality_tol", "IntFeasTol"),
            ("optimality_tol", "OptTol"), ("mip_gap", "MIPGap"),
            ("mip_gap_abs", "MIPGapAbs"), ("scale_flag", "ScaleFlag"),
            ("cuts", "Cuts"), ("method", "Method"), ("threads", "Threads"))
    parts = [f"{n}={policy[k]}" for k, n in keys if k in policy]
    s = ", ".join(parts)
    return s + (("; " + extra) if extra else "")


# --------------------------------------------------------------------------
# Rows and distinct questions
# --------------------------------------------------------------------------
ROWS: list[dict] = []
QUESTIONS: dict[tuple, dict] = {}


def question(key: tuple, route: str, outcome: str, evidence: str, record_id: str,
             decision_type: str, floor: str, text_only: bool = False) -> None:
    q = QUESTIONS.setdefault(key, {"key": key, "decision_type": decision_type,
                                   "floor_class": floor, "checks": {},
                                   "records": set(), "text_only": True})
    q["records"].add(record_id)
    q["text_only"] = q["text_only"] and text_only
    if outcome != "NOT-CHECKED":
        prev = q["checks"].get(route)
        rank = {"CONTRADICTED": 3, "CONFIRMED": 2, "UNRESOLVED": 1}
        if prev is None or rank[outcome] > rank[prev[0]]:
            q["checks"][route] = (outcome, evidence)


def add_row(**kw) -> dict:
    row = {
        "record_id": f"R{len(ROWS) + 1:04d}", "episode": "", "phase": "", "date": "",
        "family": "", "problem_id": "", "task": "", "arm": "", "ceiling": "",
        "floor": "", "floor_class": "", "solver": GUROBI, "params": "",
        "decision_type": "", "numerical_decision": "", "method": "", "seed": "",
        "instances": 0, "confirmed": 0, "contradicted": 0, "unresolved": 0,
        "not_checked": 0, "outcome": "", "check_route": "", "check_strength": "none",
        "contradicting_items": "", "selection": "", "evidence": "", "check_evidence": "",
        "note": "", "text_only": False, "run_flagged_invalid": False, "by_route": None, "unresolved_items": "",
    }
    row.update(kw)
    if row["by_route"] is None:
        route = row["check_strength"] or "none"
        br = Counter()
        for oc, k in (("CONFIRMED", "confirmed"), ("CONTRADICTED", "contradicted"),
                      ("UNRESOLVED", "unresolved")):
            if row[k]:
                br[(oc, route)] += row[k]
        rest = row["instances"] - row["confirmed"] - row["contradicted"] - row["unresolved"]
        if rest:
            br[("NOT-CHECKED", "none")] += rest
        row["by_route"] = dict(br)
    row["floor_class"] = row["floor_class"] or floor_class(
        row["floor"] if row["floor"] not in ("", None) else None)
    n = row["instances"]
    c, x, u = row["confirmed"], row["contradicted"], row["unresolved"]
    row["not_checked"] = n - c - x - u
    if row["not_checked"] < 0:
        raise ValueError(f"inconsistent counts in {row}")
    if not row["outcome"]:
        if x:
            row["outcome"] = "CONTRADICTED"
        elif u:
            row["outcome"] = "UNRESOLVED"
        elif n and c == n:
            row["outcome"] = "CONFIRMED"
        elif c:
            row["outcome"] = "PARTLY-CONFIRMED"
        else:
            row["outcome"] = "NOT-CHECKED"
    ROWS.append(row)
    return row


# --------------------------------------------------------------------------
# Independent evidence: points and exact refutations
# --------------------------------------------------------------------------
class Point:
    def __init__(self, problem, arm, support, minflux, strength, label, evidence):
        self.problem, self.arm = problem, arm
        self.support = frozenset(support)
        self.size = len(self.support)
        self.minflux = minflux  # float or None (None: valid only at recorded floor)
        self.strength, self.label, self.evidence = strength, label, evidence
        self.floor = None


POINTS: list[Point] = []


def min_abs(values) -> float | None:
    vals = []
    for v in values:
        try:
            vals.append(abs(float(Fraction(str(v)))))
        except (ValueError, ZeroDivisionError):
            return None
    vals = [v for v in vals if v > 0]
    return min(vals) if vals else None


def contradicting_points(problem, arm, ceiling, eps, reaction=None, below=None):
    """Points contradicting an exclusion (reaction at ceiling) or a lower bound."""
    out = []
    for p in POINTS:
        if p.problem != problem or p.arm != arm:
            continue
        if p.minflux is not None and eps is not None and p.minflux < float(eps) * (1 - 1e-12):
            continue
        if p.minflux is None and eps is not None and p.floor is not None and float(eps) > p.floor:
            continue
        if reaction is not None:
            if reaction in p.support and ceiling is not None and p.size <= ceiling:
                out.append(p)
        elif below is not None and p.size < below:
            out.append(p)
    return sorted(out, key=lambda p: STRENGTH_ORDER.index(p.strength))


EXACT_UNSAT: list[dict] = []   # {problem, arm, ceiling, eps, reactions(set) or None, state, evidence}


def exact_status(problem, arm, ceiling, eps, reaction):
    """Return (outcome, evidence) from exact refutations transferable to this decision."""
    best = None
    for e in EXACT_UNSAT:
        if e["problem"] != problem or e["arm"] != arm:
            continue
        if ceiling is None or ceiling > e["ceiling"] or float(eps) < e["eps"] * (1 - 1e-12):
            continue
        if e["reactions"] is not None and reaction not in e["reactions"]:
            continue
        if e["state"] == "qualified":
            return "CONFIRMED", e["evidence"]
        best = ("UNRESOLVED", e["evidence"])
    return best if best else (None, None)


def classify_exclusion(problem, arm, ceiling, eps, reaction, analytic_union=None,
                       float_reference_union=None):
    """Return (outcome, route, evidence) for one reaction exclusion."""
    if analytic_union is not None:
        if reaction in analytic_union:
            return "CONTRADICTED", "analytic", "analytical truth"
        return "CONFIRMED", "analytic", "analytical truth"
    pts = contradicting_points(problem, arm, ceiling, eps, reaction=reaction)
    if pts:
        p = pts[0]
        return "CONTRADICTED", p.strength, f"{p.label} ({p.evidence})"
    st, ev = exact_status(problem, arm, ceiling, eps, reaction)
    if st:
        return st, "exact", ev
    if float_reference_union is not None:
        if reaction in float_reference_union:
            return "CONTRADICTED", "float_reference", "LP subset reference"
        return "CONFIRMED", "float_reference", "LP subset reference"
    return "NOT-CHECKED", "none", ""


def exclusion_row(*, excluded, problem, arm, ceiling, eps, qprefix, analytic_union=None,
                  float_reference_union=None, extra_checks=None, **kw):
    """One decision record for a run's exclusions; registers each reaction question."""
    counts = Counter()
    routes = Counter()
    by_route = Counter()
    contra = []
    unres = []
    rid = f"R{len(ROWS) + 1:04d}"
    for r in sorted(excluded):
        outcome, route, ev = classify_exclusion(problem, arm, ceiling, eps, r,
                                                analytic_union, float_reference_union)
        if extra_checks and r in extra_checks and outcome == "NOT-CHECKED":
            outcome, route, ev = extra_checks[r]
        counts[outcome] += 1
        by_route[(outcome, route if outcome != "NOT-CHECKED" else "none")] += 1
        if outcome != "NOT-CHECKED":
            routes[route] += 1
        if outcome == "CONTRADICTED":
            contra.append(f"{r} [{route}: {ev}]")
        if outcome == "UNRESOLVED":
            unres.append(r)
        question(qprefix + (r,), route, outcome, ev, rid, "reaction_exclusion",
                 floor_class(eps), kw.get("text_only", False))
        if extra_checks and r in extra_checks and route != extra_checks[r][1]:
            o2, rt2, ev2 = extra_checks[r]
            question(qprefix + (r,), rt2, o2, ev2, rid, "reaction_exclusion", floor_class(eps))
    strength = min(routes, key=STRENGTH_ORDER.index) if routes else "none"
    return add_row(decision_type="reaction_exclusion", instances=len(excluded),
                   confirmed=counts["CONFIRMED"], contradicted=counts["CONTRADICTED"],
                   unresolved=counts["UNRESOLVED"], check_strength=strength, by_route=dict(by_route),
                   check_route="; ".join(f"{k}:{v}" for k, v in sorted(routes.items())),
                   contradicting_items="; ".join(contra[:12]) + (" ..." if len(contra) > 12 else ""),
                   unresolved_items=",".join(unres),
                   problem_id=problem, arm=arm, ceiling=ceiling, floor=eps, **kw)


def closure_row(excl_row: dict, qkey: tuple, **kw) -> dict:
    """Closed-union claim derived from an exclusion record."""
    n = excl_row["instances"]
    if excl_row["contradicted"]:
        outcome, conf, con, unr = "CONTRADICTED", 0, 1, 0
    elif excl_row["confirmed"] == n and n:
        outcome, conf, con, unr = "CONFIRMED", 1, 0, 0
    elif excl_row["confirmed"] or excl_row["unresolved"]:
        outcome, conf, con, unr = "UNRESOLVED", 0, 0, 1
    else:
        outcome, conf, con, unr = "NOT-CHECKED", 0, 0, 0
    fields = {k: excl_row[k] for k in ("episode", "phase", "date", "family", "problem_id", "task",
                                       "arm", "ceiling", "floor", "solver", "params", "method",
                                       "seed", "selection", "evidence", "run_flagged_invalid")}
    fields.update(kw)
    route = excl_row["check_strength"] if outcome != "NOT-CHECKED" else "none"
    if outcome == "CONTRADICTED":
        route = min((rt for (oc, rt) in excl_row["by_route"] if oc == "CONTRADICTED"),
                    key=STRENGTH_ORDER.index)
    row = add_row(decision_type="union_closure", instances=1, confirmed=conf, contradicted=con,
                  unresolved=unr, outcome=outcome, by_route={(outcome, route): 1},
                  check_strength=excl_row["check_strength"], check_route=excl_row["check_route"],
                  contradicting_items=excl_row["contradicting_items"],
                  numerical_decision=f"closed union; {n} counted reactions excluded",
                  note=("partially checked: some exclusions confirmed or inconclusive, none contradicted, "
                        "not all checked" if outcome == "UNRESOLVED" else ""),
                  **fields)
    question(qkey, route, outcome, excl_row["contradicting_items"][:200], row["record_id"],
             "union_closure", floor_class(excl_row["floor"] or None))
    return row


def simple_row(*, qkey, decision_type, outcome, route, check_evidence="", **kw) -> dict:
    cnt = {"CONFIRMED": (1, 0, 0), "CONTRADICTED": (0, 1, 0), "UNRESOLVED": (0, 0, 1),
           "NOT-CHECKED": (0, 0, 0)}[outcome]
    row = add_row(decision_type=decision_type, instances=1, confirmed=cnt[0],
                  contradicted=cnt[1], unresolved=cnt[2], outcome=outcome,
                  by_route={(outcome, route if outcome != "NOT-CHECKED" else "none"): 1},
                  check_strength=route if outcome != "NOT-CHECKED" else "none",
                  check_route=route if outcome != "NOT-CHECKED" else "",
                  check_evidence=check_evidence, **kw)
    question(qkey, route, outcome, check_evidence, row["record_id"], decision_type,
             row["floor_class"], kw.get("text_only", False))
    return row


# ==========================================================================
# 0. Independent evidence (exact and audited) used by later collectors
# ==========================================================================
def frozen_problem(rel: str) -> str:
    return h(load(rel)["problem"])


VAL = RC + "validation_campaign/"
VT = RC + "validation_targeted/"
PUB = RC + "participation_study/"
LIN = RC + "participation_linear/"
CON = RC + "participation_conditioned/"

CORE_FBA = frozen_problem(PUB + "frozen/robustness_floor_1e-06_fba.json.gz")
CORE_TFA = frozen_problem(PUB + "frozen/robustness_floor_1e-06_tfa.json.gz")
assert h(load(VAL + "frozen/core_fba.json.gz")["original_data"]) == CORE_FBA
assert h(load(VAL + "frozen/core_tfa.json.gz")["original_data"]) == CORE_TFA
TASK_PROBLEM = {}
for _t in ("iJN1462_glucose_atp_fba", "iML1515_acetate_atp_fba", "iML1515_acetate_lysine_fba",
           "iML1515_glucose_atp_fba", "iML1515_glucose_atp_tfa", "iML1515_glucose_lysine_fba",
           "iML1515_glucose_lysine_tfa"):
    _a = frozen_problem(CON + f"frozen/tasks_{_t}.json.gz")
    _b = frozen_problem(LIN + f"frozen/tasks_{_t}.json.gz")
    assert _a == _b, _t  # conditioned and linear phases share the physical family
    TASK_PROBLEM[_t] = _a
assert h(load(VAL + "frozen/lysine_full.json.gz")["original_data"]) == TASK_PROBLEM["iML1515_glucose_lysine_fba"]
assert h(load(VAL + "frozen/atp_full.json.gz")["original_data"]) == TASK_PROBLEM["iML1515_glucose_atp_fba"]
assert frozen_problem(RC + "cofactor_union/frozen/native.json.gz") == TASK_PROBLEM["iML1515_glucose_atp_fba"]
FAMILY_NOTES = {
    "core_fba": f"E. coli core glucose FBA, problem {CORE_FBA} (union_thermo frozen source; identical rows in "
                "robustness, benchmark and validation families)",
    "core_tfa": f"E. coli core glucose TFA, problem {CORE_TFA}",
}

# --- exact refutations (dual exact UNSAT + Ethos-checked CPC) ------------
_q = load(VT + "queries/core_fba_C34_residual.json.gz")
assert _q["qualified_negative"] and _q["proof_check"]["qualified"]
EPS6 = 1e-6
assert abs(float(Fraction(_q["spec"]["query"]["epsilon"])) - EPS6) < 1e-15
EXACT_UNSAT.append({"problem": CORE_FBA, "arm": "fba", "ceiling": 34, "eps": EPS6,
                    "reactions": set(_q["spec"]["query"]["unseen"]), "state": "qualified",
                    "evidence": VT + "queries/core_fba_C34_residual.json.gz (z3+cvc5 UNSAT, Ethos correct)"})
CORE_C34_RESIDUAL = set(_q["spec"]["query"]["unseen"])
for _r in ("FRD7", "FUM", "SUCDi", "PFK"):
    _q = load(VT + f"queries/core_tfa_C37_{_r}.json.gz")
    _eps = float(Fraction(_q["spec"]["query"]["epsilon"]))
    if _q["qualified_negative"]:
        state = "qualified"
    elif _q["first"]["status"] == "sat" or _q["positives"]:
        state = "sat"
    else:
        state = "unresolved"
    if state != "sat":
        EXACT_UNSAT.append({"problem": CORE_TFA, "arm": "tfa", "ceiling": 37, "eps": _eps,
                            "reactions": {_r}, "state": state,
                            "evidence": VT + f"queries/core_tfa_C37_{_r}.json.gz (z3 {_q['first']['status']}, "
                                             f"cvc5 {(_q.get('second') or {}).get('status')}, "
                                             f"qualified={_q['qualified_negative']})"})

# --- exact points -----------------------------------------------------------
for _f in sorted((REPO / VAL / "targets").glob("core_fba_C*.json.gz")):
    _d = load(str(_f.relative_to(REPO)))
    for _i, _w in enumerate(_d["witnesses"]):
        if _w["native_audit"]["valid"] and _w["audit"]["valid"]:
            p = Point(CORE_FBA, "fba", _w["support"], min_abs(_w["point"][j] for j in _w["support"]),
                      "exact", f"exact core point |S|={len(_w['support'])}",
                      str(_f.relative_to(REPO)) + f":witnesses[{_i}]")
            POINTS.append(p)
for _r in ("FRD7", "FUM", "SUCDi", "PFK"):
    _q = load(VT + f"queries/core_fba_C37_{_r}.json.gz")
    for _p in _q["positives"]:
        if all(a["valid"] for a in _p["audits"].values()):
            POINTS.append(Point(CORE_FBA, "fba", _p["support"],
                                min_abs(_p["point"][j] for j in _p["support"]), "exact",
                                f"exact core point with {_r} |S|={len(_p['support'])}",
                                VT + f"queries/core_fba_C37_{_r}.json.gz:positives"))
# acetate lysine: exact refined counterexample (support read from active[...] indicators)
_pt = load(RC + "exact_counterexample/refined/rational_point.json.gz")["point"]
_ver = load(RC + "exact_counterexample/refined/verification.json")
assert _ver["original_model_audit"]["valid"] and _ver["original_model_audit"]["tolerance"] == 0
_sup = sorted(k[7:-1] for k, v in _pt.items() if k.startswith("active[") and v == "1")
assert len(_sup) == _ver["support_size"] == 39 and "CYTBDpp" in _sup
POINTS.append(Point(TASK_PROBLEM["iML1515_acetate_lysine_fba"], "fba", _sup,
                    float(_ver["minimum_active_flux"]), "exact",
                    "exact 39-reaction CYTBDpp point",
                    RC + "exact_counterexample/refined/{rational_point.json.gz,verification.json}"))
# glucose lysine: exact 38-reaction point, audited against the unrestricted original rows
_q = load(VT + "queries/lysine_candidate_minimum_C38.json.gz")
for _p in _q["positives"]:
    if _p["audits"]["original_data"]["valid"]:
        POINTS.append(Point(TASK_PROBLEM["iML1515_glucose_lysine_fba"], "fba", _p["support"],
                            min_abs(_p["point"][j] for j in _p["support"] if j in _p["point"]),
                            "exact", f"exact {len(_p['support'])}-reaction glucose-lysine point",
                            VT + "queries/lysine_candidate_minimum_C38.json.gz:positives[0]"))
for _f in sorted((REPO / VAL / "targets").glob("lysine_*.json.gz")):
    _d = load(str(_f.relative_to(REPO)))
    for _i, _w in enumerate(_d["witnesses"]):
        if _w["native_audit"]["valid"]:
            POINTS.append(Point(TASK_PROBLEM["iML1515_glucose_lysine_fba"], "fba", _w["support"],
                                min_abs(_w["point"][j] for j in _w["support"] if j in _w["point"]),
                                "exact", f"exact glucose-lysine point |S|={len(_w['support'])}",
                                str(_f.relative_to(REPO)) + f":witnesses[{_i}]"))
# glucose ATP (GLCDpp available): exact points of restricted families keep every native row
for _f in sorted((REPO / RC / "exact_biology_reduced").glob("native_C*.json")):
    _d = load(str(_f.relative_to(REPO)))
    for _i, _w in enumerate(_d["witnesses"]):
        if _w["full_native_audit"]["valid"]:
            POINTS.append(Point(TASK_PROBLEM["iML1515_glucose_atp_fba"], "fba", _w["support"],
                                min_abs(_w["point"][j] for j in _w["support"] if j in _w["point"]),
                                "exact", f"exact glucose-ATP point |S|={len(_w['support'])}",
                                str(_f.relative_to(REPO)) + f":witnesses[{_i}]"))
for _f in sorted((REPO / VAL / "targets").glob("atp_*.json.gz")):
    _d = load(str(_f.relative_to(REPO)))
    if _d["context"] not in ("atp_native", "atp_expanded", "atp_full"):
        continue  # loopless/TFA layers and GLCDpp-unavailable are different families
    for _i, _w in enumerate(_d["witnesses"]):
        if _w["native_audit"]["valid"]:
            POINTS.append(Point(TASK_PROBLEM["iML1515_glucose_atp_fba"], "fba", _w["support"],
                                min_abs(_w["point"][j] for j in _w["support"] if j in _w["point"]),
                                "exact", f"exact glucose-ATP point |S|={len(_w['support'])}",
                                str(_f.relative_to(REPO)) + f":witnesses[{_i}]"))

# --- fully audited floating-point points (independent route or formulation) ---
for _t in ("iJN1462_glucose_atp_fba", "iML1515_acetate_atp_fba", "iML1515_acetate_lysine_fba",
           "iML1515_glucose_atp_fba", "iML1515_glucose_lysine_fba"):
    _rel = PUB + f"raw/validation_scip_{_t}_minimum.json.gz"
    _w = load(_rel)["witness"]
    if _w and _w["audit"]["valid"]:
        p = Point(TASK_PROBLEM[_t], "fba", _w["support"],
                  min_abs(_w["flux"][j] for j in _w["support"] if j in _w["flux"]),
                  "float_reference", f"SCIP audited {len(_w['support'])}-reaction point", _rel)
        POINTS.append(p)
_w = load(PUB + "raw/validation_swap_CYTBDpp.json.gz")["witness"]
assert _w["audit"]["valid"]
POINTS.append(Point(TASK_PROBLEM["iML1515_acetate_lysine_fba"], "fba", _w["support"],
                    min_abs(_w["flux"][j] for j in _w["support"] if j in _w["flux"]),
                    "float_reference", "float-audited CYTBDpp swap point",
                    PUB + "raw/validation_swap_CYTBDpp.json.gz"))
_prog = load(PUB + "pruning_iML1515_glucose_atp_fba.progress.json")
_w = load(_prog["paired_minima"]["full"]["raw_file"])["witness"]
assert _w["audit"]["valid"]
POINTS.append(Point(TASK_PROBLEM["iML1515_glucose_atp_fba"], "fba", _w["support"],
                    min_abs(_w["flux"][j] for j in _w["support"] if j in _w["flux"]),
                    "float_reference", "float-audited 12-reaction full-model point",
                    _prog["paired_minima"]["full"]["raw_file"]))
for _name in ("fba_ACALD_fresh", "fba_ACALD_normalised_warm", "fba_FORt_normalised_warm"):
    _rec = load(PUB + f"numerics_{_name}.json")
    _w = load(_rec["raw_file"])["witness"]
    if _rec["full_audit_valid"] and _w and _w["audit"]["valid"]:
        POINTS.append(Point(CORE_FBA, "fba", _w["support"],
                            min_abs(_w["flux"][j] for j in _w["support"] if j in _w["flux"]),
                            "float_reference",
                            f"float-audited core point ({_name}, |S|={len(_w['support'])})",
                            _rec["raw_file"]))


# ==========================================================================
# 1. Engine-era controls (2026-09-11 .. 2026-09-25): analytic and LP references
# ==========================================================================
FF = RC + "first_figures/"
_ctrl = load(FF + "exact_reference/exact_controls.json")
assert _ctrl["all_controls_pass"]
REF = {}      # case -> (union, k*, kind)
for _fx in _ctrl["fixtures"]:
    if _fx["subset_reference"]["union"] is None:
        continue
    assert _fx["analytic_agreement_all"]
    REF[_fx["fixture"]] = (set(_fx["subset_reference"]["union"]), _fx["subset_reference"]["k_star"],
                           "analytic")
for _fn, _cid in (("ijn1462_subset_reference.json", "iJN1462_uptake_only"),
                  ("ijn1462_carbon_subset_reference.json", "iJN1462_carbon_uptake_only")):
    _v = load(FF + "exact_reference/" + _fn)["variants"]["uptake_only"]
    assert _v["n_unresolved_subsets"] == 0
    REF[_cid] = (set(_v["union"]), _v["k_star"], "float_reference")
REF_NOTE = ("fixtures: analytical truth (hand derivation, agrees with exhaustive subset LPs); "
            "iJN1462 cases: exhaustive subset-LP reference, Gurobi Presolve=0, NumericFocus=0, "
            "tolerances 1e-9, activity 1e-7")
ENGINE_FLOOR = 1e-8  # engine witness epsilon recorded in the per-arm logs/audits


def engine_pilot(rel, episode, phase, date, profile_note, selection):
    data = load(rel)
    for case in data["cases"]:
        if "counted" not in case:
            continue  # f5b: skipped without a recorded solve
        cid = case["case_id"]
        union, kstar, kind = REF[cid]
        for method, arm in (case.get("entries") or {}).items():
            if arm.get("state") != "ran":
                continue
            excl = set(case["counted"]) - set(arm["a_plus"] or [])
            if not excl:
                continue
            params = (arm.get("native_stats") or {}).get("requested_gurobi_params")
            row = exclusion_row(
                excluded=excl, problem=cid, arm="engine", ceiling=kstar, eps=ENGINE_FLOOR,
                qprefix=(cid, "engine", "k*"),
                analytic_union=union if kind == "analytic" else None,
                float_reference_union=union if kind == "float_reference" else None,
                episode=episode, phase=phase, date=date, family=cid,
                task="minimum-cardinality family (m=0)", method=method, seed=case["seed"],
                params="; ".join(x for x in (json.dumps(params, sort_keys=True) if params else "", profile_note) if x),
                numerical_decision=f"{len(excl)} counted components outside A+",
                selection=selection, evidence=f"{rel}:cases[{cid},seed={case['seed']}].entries[{method}]",
                check_evidence=REF_NOTE)
            if set(arm["a_minus"] or []) == set(arm["a_plus"] or []) and not arm.get("unresolved"):
                closure_row(row, (cid, "engine", "k*", "union"))


engine_pilot(FF + "runs/method_pilot_all.json", "E01 first-figures method pilot", "first_figures",
             "2026-09-11", "per-arm shipped defaults (Presolve=2, MIPGap=1e-6, IntegralityFocus=1); "
             "parsimony row gap=1e6 (RHS ~3.6e8 on iJN1462)",
             "all 12 executed arms x 7 reference cases x 3 seeds; designed controls, not outcome-selected")

_d = load(FF + "runs/scan_seed_dependence.json")
_carbon_union, _ck, _ = REF["iJN1462_carbon_uptake_only"]
for _r in _d["rows"]:
    _row = exclusion_row(
        excluded=set(_r["excluded"]), problem="iJN1462_carbon_uptake_only", arm="engine",
        ceiling=_ck, eps=ENGINE_FLOOR, qprefix=("iJN1462_carbon_uptake_only", "engine", "k*"),
        float_reference_union=_carbon_union,
        episode="E02 per-reaction scan seed sweep", phase="first_figures", date="2026-09-11",
        family="iJN1462_carbon_uptake_only", task="minimum-cardinality family (m=0)",
        method="superset.per_reaction_scan", seed=_r["seed"],
        params="shipped DEFAULT_MILP_CONFIG (Presolve=2, MIPGap=1e-6, IntegralityFocus=1); gap=1e6",
        numerical_decision=f"{len(_r['excluded'])} components excluded",
        selection="8-seed sweep run after one false exclusion was seen (outcome-triggered follow-up)",
        evidence=FF + f"runs/scan_seed_dependence.json:rows[seed={_r['seed']}]", check_evidence=REF_NOTE)
    if _r["n_a_minus"] == _r["n_a_plus"] and not _r["unresolved"]:
        closure_row(_row, ("iJN1462_carbon_uptake_only", "engine", "k*", "union"))

SR = RC + "soundness_replay/"
_d = load(SR + "runs/cutoff_repair_before_after.json")
for _r in _d["rows"]:
    _row = exclusion_row(
        excluded=set(_r["excluded"]), problem="iJN1462_carbon_uptake_only", arm="engine",
        ceiling=_ck, eps=ENGINE_FLOOR, qprefix=("iJN1462_carbon_uptake_only", "engine", "k*"),
        float_reference_union=_carbon_union,
        episode="E03 cutoff-guard before/after", phase="soundness_replay_20260914", date="2026-09-14",
        family="iJN1462_carbon_uptake_only", task="minimum-cardinality family (m=0)",
        method=f"superset.per_reaction_scan ({_r['guard']} status guard)", seed=_r["seed"],
        params="engine shipped profile; gap=inf (parsimony row omitted); pruned statuses re-solved "
               "at Presolve=0 when guard=repaired",
        numerical_decision=f"{len(_r['excluded'])} components excluded",
        selection="targeted reproducer of the known false exclusion (outcome-triggered)",
        evidence=SR + f"runs/cutoff_repair_before_after.json:rows[{_r['guard']},seed={_r['seed']}]",
        check_evidence=REF_NOTE)
    if _r["n_a_minus"] == _r["n_a_plus"] and not _r["unresolved"]:
        closure_row(_row, ("iJN1462_carbon_uptake_only", "engine", "k*", "union"))

engine_pilot(SR + "runs/replay_common_profile.json", "E04 soundness replay (252 arms)",
             "soundness_replay_20260914", "2026-09-14",
             "common profile: Presolve=2, NumericFocus=1, ScaleFlag=2, IntegralityFocus=1, "
             "tolerances 1e-9, MIPGap=0, Threads=1; gap=inf",
             "all 12 executed arms x 7 reference cases x 3 seeds (pre-declared replay contract)")

# Text-only record: NumericFocus=0 variant (stored JSON regenerated without the variant)
_contract = read_text("configs/census/soundness_replay/REPLAY_CONTRACT.md")
assert "one true member falsely excluded" in _contract
_disp = read_text(SR + "claim_disposition.md")
assert "A⁺ = 9 where the truth is 10" in _disp
simple_row(qkey=("iJN1462_carbon_uptake_only", "engine", "k*", "<unnamed member, NumericFocus=0>"),
           decision_type="reaction_exclusion", outcome="CONTRADICTED", route="float_reference",
           episode="E05 profile diagnosis (text-only)", phase="soundness_replay_20260914",
           date="2026-09-14", family="iJN1462_carbon_uptake_only", arm="engine", ceiling=1,
           floor=ENGINE_FLOOR, method="backbone.probing.two_pass",
           params="Presolve=2, NumericFocus=0, tolerances 1e-9",
           numerical_decision="A- = A+ = 9 (one true member excluded)",
           selection="one-parameter-at-a-time profile diagnosis",
           evidence="configs/census/soundness_replay/REPLAY_CONTRACT.md (section 5 table); "
                    + SR + "claim_disposition.md",
           check_evidence=REF_NOTE, text_only=True,
           note="TEXT ONLY: profile_failure_diagnosis.json was regenerated after the profile change "
                "and no longer contains this variant; reaction identity not recorded")

# Parsimony-row RHS sweep: infeasible statuses contradicted by feasible looser rows
for _comp, _seed in (("EX_glc__D_e", 1), ("EX_2dhglcn_e", 2)):
    _rel = SR + f"scan_probe_diagnosis_{_comp}_seed{_seed}.json"
    _v = load(_rel)["variants"]
    feas = [(k, v["parsimony_row_rhs"]) for k, v in _v.items() if v["status"] == "optimal" and v["reaches_T"]]
    for k, v in _v.items():
        if v["status"] != "infeasible":
            continue
        rhs = v["parsimony_row_rhs"]
        witness = [f for f, r in feas if r is None or (r is not None and r <= rhs)]
        simple_row(qkey=("iJN1462_carbon_probe", _comp, f"rhs={rhs}"), decision_type="infeasibility",
                   outcome="CONTRADICTED" if witness else "NOT-CHECKED", route="float_reference",
                   episode="E06 parsimony-row RHS sweep", phase="soundness_replay_20260914",
                   date="2026-09-14", family="iJN1462_carbon_uptake_only", arm="engine", ceiling=11,
                   floor=ENGINE_FLOOR, method=f"probe {_comp} pinned active, target T=11",
                   params=f"engine profile; parsimony row RHS={rhs:g}",
                   numerical_decision=f"probe infeasible at RHS {rhs:g}",
                   selection="diagnostic sweep of a known false exclusion",
                   evidence=f"{_rel}:variants.{k}",
                   check_evidence=f"same probe optimal and reaching T with a tighter/omitted row: {witness}",
                   note="a <=-row that admits a point at a smaller RHS cannot forbid it at a larger RHS")

# CENSUS pilot certified-control and calibration exclusions (2026-09-25)
CP = RC + "method_pilot/"
T8_COUNTED = {c["case_id"]: set(c["counted"]) for c in load(SR + "runs/replay_common_profile.json")["cases"]
              if "counted" in c}
_t8 = load(CP + "t8_certified_pilot.json")
for _i, _r in enumerate(_t8["rows"]):
    if _r["state"] != "ran" or not _r.get("n_excluded"):
        continue
    v = _r["verdict"]
    n = _r["n_excluded"]
    ok = v["valid"] and not v["violations"]
    ref_kind = "analytic" if _r["case_id"].startswith("f") else "float_reference"
    row = add_row(decision_type="reaction_exclusion", instances=n, confirmed=n if ok else 0,
                  contradicted=0 if ok else len(v["violations"]), check_strength=ref_kind,
                  check_route=f"{ref_kind}:{n}", episode="E07 census pilot certified controls",
                  phase="census_pilot_20260925", date="2026-09-25", family=_r["case_id"],
                  problem_id=_r["case_id"], arm="engine", ceiling=_r["k_star_reference"],
                  floor=ENGINE_FLOOR, method=_r["method_id"],
                  params=json.dumps((_r.get("native_stats") or {}).get("requested_gurobi_params"),
                                    sort_keys=True),
                  numerical_decision=f"{n} exclusions (A+={_r['n_a_plus']})",
                  selection="pre-declared certified on/off control on both reference cases",
                  evidence=CP + f"t8_certified_pilot.json:rows[{_i}]", check_evidence=REF_NOTE,
                  note="reaction identities not stored in the row; counts from n_excluded and verdict")
    _J = T8_COUNTED.get(_r["case_id"])
    _U = REF[_r["case_id"]][0] if _r["case_id"] in REF else None
    if ok and _J is not None and _r["n_a_plus"] == len(_U) and n == len(_J - _U):
        for _x in sorted(_J - _U):  # A+ equals the reference union, so the excluded set is J minus U
            question((_r["case_id"], "engine", "k*", _x), ref_kind, "CONFIRMED", REF_NOTE,
                     row["record_id"], "reaction_exclusion", "other")
    else:
        question((_r["case_id"], "engine", "k*", f"t8-count-{_i}"), ref_kind,
                 "CONFIRMED" if ok else "CONTRADICTED", REF_NOTE, row["record_id"],
                 "reaction_exclusion", "other")
_t3 = load(CP + "t3_calibration.json")
for _i, _r in enumerate(_t3["rows"]):
    if _r["state"] != "ran" or _r["n_a_plus"] is None:
        continue
    n = _r["n_counted"] - _r["n_a_plus"]
    if n <= 0:
        continue
    ok = _r["verdict"]["valid"] and not _r["verdict"]["violations"]
    row = add_row(decision_type="reaction_exclusion", instances=n, confirmed=n if ok else 0,
                  contradicted=0 if ok else 1, check_strength="analytic", check_route=f"analytic:{n}",
                  episode="E07 census pilot matched synthetic families", phase="census_pilot_20260925",
                  date="2026-09-25", family=f"matched q{_r['width']} {_r['fixture']}",
                  problem_id=f"t3:{_r['fixture']}:{_r['width']}:{_r['half']}", arm="engine",
                  ceiling=_r["k_star_reference"], floor=ENGINE_FLOOR, method=_r["method_id"],
                  numerical_decision=f"{n} exclusions", selection="all calibration cells",
                  evidence=CP + f"t3_calibration.json:rows[{_i}]", check_evidence="analytical truth")
    for _j in range(n):  # identities not stored; the excluded set is J minus the analytical union
        question((f"t3:{_r['fixture']}", "engine", "k*", f"nonmember-slot-{_j}"), "analytic",
                 "CONFIRMED" if ok else "CONTRADICTED", "analytical truth", row["record_id"],
                 "reaction_exclusion", "other")

# Shared conditioning minima in the replay (k* vs references)
for _rel, _ep, _ph, _dt in ((FF + "runs/method_pilot_all.json", "E01 first-figures method pilot",
                             "first_figures", "2026-09-11"),
                            (SR + "runs/replay_common_profile.json", "E04 soundness replay (252 arms)",
                             "soundness_replay_20260914", "2026-09-14")):
    for case in load(_rel)["cases"]:
        sc = case.get("shared_context")
        if not sc or sc.get("state") != "built":
            continue
        union, kstar, kind = REF[case["case_id"]]
        ok = sc["k_star_implied"] == kstar
        simple_row(qkey=(case["case_id"], "engine", "min"), decision_type="minimum_bound",
                   outcome="CONFIRMED" if ok else "CONTRADICTED", route=kind, episode=_ep, phase=_ph,
                   date=_dt, family=case["case_id"], arm="engine", floor=ENGINE_FLOOR,
                   seed=case["seed"], method="shared Stage-1 cardinality master",
                   numerical_decision=f"optimal k* = {sc['k_star_implied']}",
                   selection="every case and seed", evidence=f"{_rel}:cases[{case['case_id']},seed={case['seed']}].shared_context",
                   check_evidence=REF_NOTE)

# ==========================================================================
# 2. Cardinality masters, 2026-09-27/28 (Stages C, C2, S, O)
# ==========================================================================
ORG = RC + "organisms/"
SC = RC + "scale_calibration/"
SS = RC + "scale_series/"
STAGE_PARAMS = ("Presolve={p}, MIPGap=1e-9, MIPGapAbs=0.99, NumericFocus=1, IntegralityFocus=1, "
                "ScaleFlag=2, tolerances 1e-9, Threads=1; witness eps 1e-8")
_t11 = load(ORG + "t11_organism_calibration.json")
_rows = {(r["organism"], r["arm"], r["pool"], r["presolve"]): r for r in _t11["rows"]}
for _i, _p in enumerate(_t11["parity"]):
    if not _p["comparable"]:
        continue
    r2 = _rows[(_p["organism"], _p["arm"], _p["pool"], 2)]
    r0 = _rows[(_p["organism"], _p["arm"], _p["pool"], 0)]
    ok = (r2["z_star"], r2["k_star_implied"]) == (r0["z_star"], r0["k_star_implied"])
    simple_row(qkey=(f"{_p['organism']}_{_p['arm']}_poolA", "min"), decision_type="minimum_bound",
               outcome="CONFIRMED" if ok else "CONTRADICTED", route="presolve_resolve",
               episode="E08 Stage C2 presolve parity", phase="census_organisms_20260927",
               date="2026-09-27", family=f"{_p['organism']} {_p['arm']} pool A (uptake exchanges)",
               arm=_p["arm"], floor=1e-8, params=STAGE_PARAMS.format(p=2),
               numerical_decision=f"Presolve=2 optimum z*={r2['z_star']} (k*={r2['k_star_implied']})",
               selection="pre-registered parity on every cell where both routes finished",
               evidence=ORG + f"t11_organism_calibration.json:parity[{_i}]",
               check_evidence=f"Presolve=0 re-solve z*={r0['z_star']} (k*={r0['k_star_implied']})")
_t10 = load(SC + "t10_calibration.json")
_t15 = load(SS + "t15_scale_ladder.json")
assert _t15["presolve"] == 0
_tiers = {(t["arm"], t["tier"]): t for t in _t15["tiers"]}
TIER_BY_SIZE = {t["n_counted"]: t["tier"] for t in _t15["tiers"]}
TIER_BY_SIZE[2375] = "R4"  # whole non-exchange pool (not part of the Stage-S ladder)
assert len(TIER_BY_SIZE) == 4
for _i, _r in enumerate(_t10["rows"]):
    tier = TIER_BY_SIZE.get(_r["n_counted"])  # tier identified by its counted-pool size
    if _r["state"] != "ran" or tier == "R4":
        continue
    t = _tiers[(_r["arm"], tier)]
    ok = t["certified"] and t["k_star_exact"] == _r["k_star_implied"]
    simple_row(qkey=(f"iML1515_{_r['arm']}_{tier}", "min"), decision_type="minimum_bound",
               outcome="CONFIRMED" if ok else "CONTRADICTED", route="presolve_resolve",
               episode="E08 Stage C vs Stage S", phase="census_scale_20260927", date="2026-09-27",
               family=f"iML1515 {_r['arm']} subsystem tier {tier} ({_r['label']})", arm=_r["arm"],
               floor=1e-8, params=STAGE_PARAMS.format(p=2),
               numerical_decision=f"Presolve=2 optimum k*={_r['k_star_implied']}",
               selection="all tiers re-solved at Presolve=0 in Stage S",
               evidence=SC + f"t10_calibration.json:rows[{_i}]",
               check_evidence=SS + f"t15_scale_ladder.json:tiers[{_r['arm']},{tier}] k*={t['k_star_exact']}")
# Pool-B whole-network master: Presolve=2 'optimal' z*=2001 recorded three times
_t13 = load(ORG + "t13_gap_probe_iML1515_fba_B.json")
_t14a = load(ORG + "t14_zstar_audit_iML1515_fba_B.json")
_t14f = load(ORG + "t14_zstar_feasibility_iML1515_fba_B.json")
_aud = _t14a["rows"][0]
assert _aud["objective_value"] == 2002.0 and _aud["audit"]["audit_is_complete"]
assert _aud["audit"]["n_off_reactions_carrying_more_than_epsilon"] == 0
_p0 = [r for r in _t13["rows"] if r["presolve"] == 0][0]
POOLB_EV = (ORG + "t14_zstar_audit_iML1515_fba_B.json:rows[0] (Presolve=0 point, objective 2002; all 2002 "
            "declared-inactive fluxes exactly 0; audit does NOT recheck every row/bound/integrality) + "
            + ORG + "t13_gap_probe_iML1515_fba_B.json:rows[presolve=0]")
_decisions = []
_r4 = [r for r in _t10["rows"] if TIER_BY_SIZE.get(r["n_counted"]) == "R4" and r["arm"] == "fba"][0]
_decisions.append(("Stage C", SC + "t10_calibration.json:rows[R4,fba]", "census_scale_20260927", _r4["z_star"]))
_r = _rows[("iML1515", "fba", "B", 2)]
_decisions.append(("Stage C2", ORG + "t11_organism_calibration.json:rows[iML1515,fba,B,presolve=2]",
                   "census_organisms_20260927", _r["z_star"]))
_r = [r for r in _t13["rows"] if r["presolve"] == 2][0]
assert _r["master_status"] == "optimal" and _r["master_best_bound"] == 2001.0
_decisions.append(("gap probe", ORG + "t13_gap_probe_iML1515_fba_B.json:rows[presolve=2]",
                   "census_organisms_20260927", _r["z_star"]))
for _label, _ev, _ph, _z in _decisions:
    assert _z == 2001
    simple_row(qkey=("iML1515_fba_poolB", "min"), decision_type="minimum_bound",
               outcome="CONTRADICTED", route="partial_audit",
               episode="E09 whole-network k* (pool B)", phase=_ph, date="2026-09-27",
               family="iML1515 FBA, all 2,375 non-exchange reactions (pool B)", arm="fba", floor=1e-8,
               params=STAGE_PARAMS.format(p=2), numerical_decision=f"{_label}: OPTIMAL z*=2001, bound 2001.0 (k*=374)",
               selection="examined because the Presolve=0 route failed to certify the same optimum",
               evidence=_ev, check_evidence=POOLB_EV,
               note="contradicting point audited on inactive fluxes only (critical review item 4); "
                    "corrected statement 297 <= k* <= 373; same decision recorded in three runs")
for _i, _r in enumerate(_t14f["rows"]):
    if _r["status"] != "infeasible":
        continue
    simple_row(qkey=("iML1515_fba_poolB", f"sum NU >= {_r['target']} feasible"), decision_type="infeasibility",
               outcome="CONTRADICTED" if _r["target"] <= 2002 else "NOT-CHECKED", route="partial_audit",
               episode="E09 whole-network k* (pool B)", phase="census_organisms_20260927", date="2026-09-28",
               family="iML1515 FBA pool B", arm="fba", floor=1e-8,
               params=STAGE_PARAMS.format(p=_r["presolve"]),
               numerical_decision=f"target-feasibility probe sum NU >= {_r['target']}: infeasible in {_r['wall_sec']} s",
               selection="attainability probes run after the contradiction",
               evidence=ORG + f"t14_zstar_feasibility_iML1515_fba_B.json:rows[{_i}]", check_evidence=POOLB_EV,
               note="dense cardinality row with 2,375 unit coefficients; T=2001 also contradicts the "
                    "Presolve=2 incumbent")
# Unchecked bounds and closures of the same era
_t17 = load(RC + "organism_prediction/t17_organism_prediction_internal.json")
for _i, _r in enumerate(_t17["rows"]):
    simple_row(qkey=(f"{_r['organism']}_internal_1252", "min"), decision_type="minimum_bound",
               outcome="NOT-CHECKED", route="none", episode="E10 Stage O internal bounds",
               phase="census_organism_o_20260928", date="2026-09-28",
               family=f"{_r['organism']} 1,252 shared internal reactions", arm="fba", floor=1e-8,
               params=STAGE_PARAMS.format(p=0),
               numerical_decision=f"time-limited bound k* >= {_r['k_star_lo']}",
               selection="not checked", evidence=RC + f"organism_prediction/t17_organism_prediction_internal.json:rows[{_i}]")
_t17u = load(RC + "organism_prediction/t17_organism_prediction_uptake.json")
for _i, _r in enumerate(_t17u["rows"]):
    simple_row(qkey=(f"{_r['organism']}_uptake_19", "min"), decision_type="minimum_bound",
               outcome="NOT-CHECKED", route="none", episode="E10 Stage O uptake minima",
               phase="census_organism_o_20260928", date="2026-09-28",
               family=f"{_r['organism']} 19 shared uptake reactions", arm="fba", floor=1e-8,
               params=STAGE_PARAMS.format(p=0), numerical_decision=f"optimal k* = {_r['k_star']}",
               selection="not checked", evidence=RC + f"organism_prediction/t17_organism_prediction_uptake.json:rows[{_i}]")
for _i, _c in enumerate(_t15["cells"]):
    if not _c.get("union_closed"):
        continue
    n = _c["n_counted"] - _c["n_a_plus"]
    row = add_row(decision_type="reaction_exclusion", instances=n, episode="E10 Stage S closed unions",
                  phase="census_scale_s_20260928b", date="2026-09-28",
                  family=f"iML1515 {_c['arm']} tier {_c['tier']}", problem_id=f"iML1515_{_c['arm']}_{_c['tier']}",
                  arm=_c["arm"], ceiling=_c["k_star_reported"], floor=1e-8, method=_c["method"],
                  params=STAGE_PARAMS.format(p=0), numerical_decision=f"{n} exclusions (closed union {_c['n_a_plus']})",
                  selection="not checked", evidence=SS + f"t15_scale_ladder.json:cells[{_i}]",
                  note="identities not stored per cell; slots stand in for the excluded reactions of the tier")
    for _j in range(n):
        question((f"iML1515_{_c['arm']}_{_c['tier']}", "stageS", _c["k_star_reported"], f"nonmember-slot-{_j}"),
                 "none", "NOT-CHECKED", "", row["record_id"], "reaction_exclusion", "other")
    closure_row(row, (f"iML1515_{_c['arm']}_{_c['tier']}", "stageS", _c["k_star_reported"], "union"))

# ==========================================================================
# 3. Direct-union phases, 2026-09-30
# ==========================================================================
UD = RC + "union_direct/"
_qr = load(UD + "qualification_report.json")
UD_PARAMS = "Presolve=0, tolerances 1e-9, Threads=1 (activity floor 1e-5)"
for _st in ("smoke", "controls"):
    for _i, _r in enumerate(_qr["stages"][_st]["runs"]):
        excl = set(_r["excluded"])
        if not excl:
            continue
        truth = set(_r["truth_union"])
        assert set(_r["false_excluded"]) == excl & truth
        exclusion_row(excluded=excl, problem=f"ud:{_r['case_id']}", arm="fba",
                      ceiling=_r["k_star"] + _r["slack"] if _r["k_star"] is not None else None,
                      eps=1e-5, qprefix=(f"ud:{_r['case_id']}", "fba", _r["slack"]),
                      analytic_union=truth, episode=f"E11 union-direct {_st}",
                      phase="union_direct_20260930", date="2026-09-30", family=_r["case_id"],
                      task=f"slack m={_r['slack']}", method=_r["method"], seed=_r["seed"], params=UD_PARAMS,
                      numerical_decision=f"{len(excl)} exclusions", selection="all analytical control runs",
                      evidence=UD + f"qualification_report.json:stages.{_st}.runs[{_i}]",
                      check_evidence="analytical truth (after the documented reference-score correction, "
                                     "which changed no solver output)")
    for _i, _p in enumerate(_qr["stages"][_st]["preparations"]):
        if _p["status"] == "infeasible":
            simple_row(qkey=("ud:" + _p["case_id"], "task"), decision_type="infeasibility",
                       outcome="CONFIRMED", route="analytic", episode=f"E11 union-direct {_st}",
                       phase="union_direct_20260930", date="2026-09-30", family=_p["case_id"], arm="fba",
                       floor=1e-5, seed=_p["seed"], params=UD_PARAMS, numerical_decision="task infeasible",
                       selection="constructed infeasible control",
                       evidence=UD + f"qualification_report.json:stages.{_st}.preparations[{_i}]",
                       check_evidence="analytical truth (fixture f5b is infeasible by construction)")
for _i, _r in enumerate(_qr["stages"]["pilot"]["runs"]):
    excl = set(_r["excluded"])
    if not excl:
        continue
    row = exclusion_row(excluded=excl, problem=f"ud_pilot:{_r['case_id']}", arm="fba",
                        ceiling=_r["k_star"] + _r["slack"], eps=1e-5,
                        qprefix=(f"ud_pilot:{_r['case_id']}", "fba", _r["slack"]),
                        episode="E11 union-direct core pilot", phase="union_direct_20260930",
                        date="2026-09-30", family=_r["case_id"] + " (native bounds; differs from later core family)",
                        task=f"slack m={_r['slack']}", method=_r["method"], seed=_r["seed"], params=UD_PARAMS,
                        numerical_decision=f"{len(excl)} exclusions", selection="not independently checked "
                        "(cross-method agreement on one backend only)",
                        evidence=UD + f"qualification_report.json:stages.pilot.runs[{_i}]")
    if _r["union_closed"]:
        closure_row(row, (f"ud_pilot:{_r['case_id']}", "fba", _r["slack"], "union"))
for _i, _p in enumerate(_qr["stages"]["pilot"]["preparations"]):
    if _p["status"] == "infeasible":
        decision, dt = "task infeasible", "infeasibility"
    else:
        decision, dt = f"optimal k* = {_p['k_star']}", "minimum_bound"
    simple_row(qkey=("ud_pilot:" + _p["case_id"], "min" if dt == "minimum_bound" else "task"), decision_type=dt,
               outcome="NOT-CHECKED", route="none", episode="E11 union-direct core pilot",
               phase="union_direct_20260930", date="2026-09-30", family=_p["case_id"], arm="fba", floor=1e-5,
               params=UD_PARAMS, numerical_decision=decision, selection="not checked",
               evidence=UD + f"qualification_report.json:stages.pilot.preparations[{_i}]")

UT = RC + "union_thermo/"
_core = load(UT + "core_core_glucose_all.json")
_src_fba = frozen_problem(UT + "frozen/core_glucose_all_fba.json.gz")
_src_tfa = frozen_problem(UT + "frozen/core_glucose_all_tfa.json.gz")
assert (_src_fba, _src_tfa) == (CORE_FBA, CORE_TFA)
UT_PARAMS = gparams(_core["policy"])
for _i, _r in enumerate(_core["runs"]):
    raw = load(_r["raw_file"])
    excl = set(raw.get("excluded") or [])
    if not excl:
        continue
    prob = CORE_FBA if _r["arm"] == "fba" else CORE_TFA
    row = exclusion_row(excluded=excl, problem=prob, arm=_r["arm"], ceiling=_r["absolute_ceiling"],
                        eps=_core["policy"]["activity_eps"],
                        qprefix=(prob, _r["arm"], "1e-5", _r["absolute_ceiling"]),
                        episode="E12 union-thermo core", phase="union_thermo_20260930", date="2026-09-30",
                        family=FAMILY_NOTES["core_" + _r["arm"]], task=f"absolute ceiling {_r['absolute_ceiling']}",
                        method=_r["method"], seed=_r["seed"], params=UT_PARAMS,
                        numerical_decision=f"{len(excl)} exclusions",
                        selection="every core run; exact re-checks later targeted the C34 residual and "
                                  "FRD7/FUM/SUCDi/PFK at C37",
                        evidence=UT + f"core_core_glucose_all.json:runs[{_i}] -> {_r['raw_file']}")
    if _r["union_closed"]:
        closure_row(row, (prob, _r["arm"], "1e-5", _r["absolute_ceiling"], "union"))
for _f in sorted((REPO / UT).glob("genome_*.json")) + sorted((REPO / UT).glob("followup_*.json")) + \
        sorted((REPO / UT).glob("boundary_*.json")):
    if _f.name.endswith(".progress.json"):
        continue
    _rel = str(_f.relative_to(REPO))
    _d = load(_rel)
    for _i, _r in enumerate(_d.get("runs", [])):
        raw = load(_r["raw_file"]) if _r.get("raw_file") else None
        excl = set((raw or {}).get("excluded") or []) if raw else set()
        n = len(excl) if raw else (_r.get("excluded") if isinstance(_r.get("excluded"), int) else 0)
        if not n:
            continue
        _eps = _d["policy"]["activity_eps"]
        row = exclusion_row(excluded=excl, problem=f"ut:{_d['context']}", arm=_r["arm"],
                            ceiling=_r["absolute_ceiling"], eps=_eps,
                            qprefix=(f"ut:{_d['context']}", _r["arm"], floor_class(_eps), _r["absolute_ceiling"]),
                            episode="E12 union-thermo genome tiers", phase="union_thermo_20260930",
                            date="2026-09-30", family=f"{_d['context']} (iML1515 background, subsystem pool)",
                            task=f"absolute ceiling {_r['absolute_ceiling']}", method=_r["method"],
                            params=gparams(_d["policy"]), numerical_decision=f"{n} exclusions",
                            selection="not checked", evidence=f"{_rel}:runs[{_i}] ({_r['raw_file']})")
        if _r.get("union_closed"):
            closure_row(row, (f"ut:{_d['context']}", _r["arm"], floor_class(_eps), _r["absolute_ceiling"], "union"))
_bd = load(UT + "summary.json")
simple_row(qkey=("iML1515_glucose_R4_tfa", "whole-pool activity 1e-5"), decision_type="infeasibility",
           outcome="NOT-CHECKED", route="none", episode="E12 union-thermo whole-pool boundary",
           phase="union_thermo_20260930", date="2026-09-30", family="iML1515 glucose TFA, all 2,375 internal counted",
           arm="tfa", floor=1e-5, params=UT_PARAMS, numerical_decision="TFA minimum query infeasible at floor 1e-5",
           selection="not checked (a no-solve lift shows feasibility only at 1e-7)",
           evidence=UT + "README.md; " + UT + "summary.json")


# ==========================================================================
# 4. Publication phases, 2026-10-03
# ==========================================================================
def analytic_truth_for(data, run):
    info = data["info"]
    if info.get("truth_union") is not None:
        q = info["truth_k"]
        if run["absolute_ceiling"] > q:
            return None
        return set(info["truth_union"]) if run["absolute_ceiling"] == q else set()
    if data.get("stage") == "controls" or str(data.get("context", "")).startswith("F4"):
        return {"r", "s", "u"} | ({"q"} if data["context"] == "F4_fba" and run["slack"] == 1 else set())
    return None


def publication_file(rel, episode, phase, date, selection):
    data = load(rel)
    pol = data.get("policy") or {}
    eps = pol.get("activity_eps")
    ctx = data["context"]
    fr = load(data["frozen_file"]) if data.get("frozen_file") else None
    prob = h(fr["problem"]) if fr else ctx
    arm = data["info"].get("arm", "")
    core = prob in (CORE_FBA, CORE_TFA)
    variant = (fr or {}).get("info", {}).get("variant") if fr else None
    same_family = core and variant not in ("loopless", "strict_dg", "scale100")
    core_model = (fr or {}).get("info", {}).get("model_id") == "core"
    fam = (FAMILY_NOTES["core_" + ("fba" if prob == CORE_FBA else "tfa")] if same_family
           else f"{ctx} (problem {prob}{', core-model variant ' + str(variant) if core_model else ''})")
    if same_family:
        p = prob
    elif core_model:
        p = f"core-variant:{variant}:{prob}"  # loopless, strict dG, rescaled or acetate: a different family
    else:
        p = prob
    for i, run in enumerate(data.get("runs", [])):
        excl = set(run["excluded"])
        if not excl:
            continue
        truth = analytic_truth_for(data, run)  # None above the declared analytical ceiling: left unchecked
        row = exclusion_row(
            excluded=excl, problem=p, arm=arm if arm else "fba", ceiling=run["absolute_ceiling"], eps=eps,
            qprefix=(p, arm, floor_class(eps), run["absolute_ceiling"]),
            analytic_union=truth, episode=episode, phase=phase, date=date, family=fam,
            task=f"absolute ceiling {run['absolute_ceiling']} (slack {run['slack']})", method=run["method"],
            seed=data.get("seed", ""), params=gparams(pol), numerical_decision=f"{len(excl)} exclusions",
            selection=selection, evidence=f"{rel}:runs[{i}] ({run['raw_file']})",
            run_flagged_invalid=bool(run["invalid"]),
            note=("run later flagged invalid (numerical rejection)" if run["invalid"] else "")
                 + ("; different family (core-model variant " + str(variant) + ")" if core_model and not same_family else ""))
        if run["union_closed"] and not run["invalid"]:
            closure_row(row, (p, arm, floor_class(eps), run["absolute_ceiling"], "union"))
    m = data.get("minimum") or {}
    if m.get("status") == "optimal" and m.get("certified"):
        kq = (p, arm, floor_class(eps), "min")
        truth_k = data["info"].get("truth_k")
        if truth_k is not None:
            outcome, route, cev = ("CONFIRMED" if m["k_star"] == truth_k else "CONTRADICTED"), "analytic", "analytical truth"
        elif ctx.startswith("F4"):
            outcome, route, cev = ("CONFIRMED" if m["k_star"] == 3 else "CONTRADICTED"), "analytic", "analytical k*=3"
        elif same_family and (prob, floor_class(eps)) in SCIP_CORE_MIN:
            k_s, f_s = SCIP_CORE_MIN[(prob, floor_class(eps))]
            outcome, route, cev = (("CONFIRMED" if k_s == m["k_star"] else "CONTRADICTED"), "second_solver",
                                   f"SCIP optimal {k_s} with audited point ({f_s})")
        else:
            outcome, route, cev = "NOT-CHECKED", "none", ""
        simple_row(qkey=kq, decision_type="minimum_bound", outcome=outcome, route=route, episode=episode,
                   phase=phase, date=date, family=fam, arm=arm, floor=eps, seed=data.get("seed", ""),
                   params=gparams(pol), numerical_decision=f"optimal k* = {m['k_star']}", selection=selection,
                   evidence=f"{rel}:minimum ({data.get('minimum_file')})", check_evidence=cev,
                   note=("different family (core-model variant " + str(variant) + ")" if core_model and not same_family else ""))


SCIP_CORE_MIN = {}
for _ctxname in ("core_fba", "core_tfa"):
    _v = load(PUB + f"validation_scip_{_ctxname}.json")
    for _run in _v["runs"]:
        if _run["target"] is None and _run["certified_minimum"] and _run["audit_valid"]:
            SCIP_CORE_MIN[(h(load(_v["frozen_file"])["problem"]), floor_class(_v["policy"]["activity_eps"]))] = (
                round(_run["objective"]), _run["raw_file"])

for _ph, _date, _sel in ((PUB, "2026-10-03", "superseded original benchmark/controls/robustness; every run"),
                         (RC + "participation_benchmark/", "2026-10-03", "superseded v2 benchmark; every run"),
                         (LIN, "2026-10-03", "final benchmark; every run")):
    for _f in sorted((REPO / _ph).glob("*.json")):
        name = _f.name
        if not (name.startswith(("benchmark_q", "benchmark_core", "controls_F4", "robustness_"))):
            continue
        if name.endswith(".progress.json"):
            continue
        _phase = _RECORDED.get(_ph.split("/")[-2], _ph.split("/")[-2])  # the recorded phase name
        publication_file(str(_f.relative_to(REPO)), f"E13 {_phase}", _phase, _date, _sel)

# SCIP second-solver checks of Gurobi core decisions, and the SCIP decisions themselves
SCIP_TRUTH_NOTE = PUB + "summary.json:independent_checks"
_pubsum = load(PUB + "summary.json")
for _ctxname in ("F4_fba", "F4_tfa", "core_fba", "core_tfa"):
    _v = load(PUB + f"validation_scip_{_ctxname}.json")
    _fr = load(_v["frozen_file"])
    prob = h(_fr["problem"])
    arm = _fr["info"].get("arm", "")
    eps = _v["policy"]["activity_eps"]
    for _i, run in enumerate(_v["runs"]):
        if run["target"] is not None and run["excluded"]:
            r = run["target"]
            if _ctxname.startswith("F4"):
                outcome, route, cev = "CONFIRMED", "analytic", "analytical truth (q blocked under TFA)"
            else:
                outcome, route, cev = classify_exclusion(prob, arm, run["absolute_ceiling"], eps, r)
            qk = (prob, arm, floor_class(eps), run["absolute_ceiling"], r)
            simple_row(qkey=qk, decision_type="reaction_exclusion", outcome=outcome, route=route,
                       episode="E14 SCIP second-solver decisions", phase="publication_20261003",
                       date="2026-10-03", family=FAMILY_NOTES.get(_ctxname, _ctxname), arm=arm,
                       ceiling=run["absolute_ceiling"], floor=eps, solver=SCIP, params=gparams(_v["policy"]),
                       method="SCIP individual membership", numerical_decision=f"{r} membership query infeasible",
                       selection="predeclared selection (FRD7/FUM/SUCDi/PFK, fixture q)",
                       evidence=f"{PUB}validation_scip_{_ctxname}.json:runs[{_i}] ({run['raw_file']})",
                       check_evidence=cev)
            # the SCIP status is itself a second-solver check of the matching Gurobi exclusions
            question(qk, "second_solver", "CONFIRMED", f"SCIP infeasible ({run['raw_file']})",
                     ROWS[-1]["record_id"], "reaction_exclusion", floor_class(eps))
        if run["target"] is None and run["certified_minimum"]:
            truth = 3 if _ctxname.startswith("F4") else None
            kq = (prob, arm, floor_class(eps), "min")
            outcome, route, cev = (("CONFIRMED", "analytic", "analytical k*=3") if truth is not None
                                   else ("CONFIRMED", "second_solver",
                                         "Gurobi optimum 34 on the same family (publication core contexts)"))
            simple_row(qkey=kq, decision_type="minimum_bound", outcome=outcome, route=route,
                       episode="E14 SCIP second-solver decisions", phase="publication_20261003",
                       date="2026-10-03", family=FAMILY_NOTES.get(_ctxname, _ctxname), arm=arm, floor=eps,
                       solver=SCIP, params=gparams(_v["policy"]), numerical_decision=f"SCIP optimal {run['objective']:g}",
                       selection="all four core/F4 contexts", evidence=f"{PUB}validation_scip_{_ctxname}.json:runs[{_i}]",
                       check_evidence=cev,
                       note=("TFA: the Gurobi 34-reaction TFA point is exactly infeasible when its binary state is "
                             "fixed (validation_targeted core_tfa_recorded_binary_state_C34); the lower bound "
                             "itself is unchecked exactly") if arm == "tfa" and truth is None else "")
            question(kq, "second_solver", "CONFIRMED", "SCIP optimum agrees", ROWS[-1]["record_id"],
                     "minimum_bound", floor_class(eps))

# Numerical follow-ups: FORt at C37 (FBA, floor 1e-5, Presolve 2)
for _name in ("fba_FORt_fresh", "fba_FORt_fresh_warm"):
    _rec = load(PUB + f"numerics_{_name}.json")
    assert _rec["status"] == "infeasible"
    pts = contradicting_points(CORE_FBA, "fba", 37, _rec["policy"]["activity_eps"], reaction="FORt")
    simple_row(qkey=(CORE_FBA, "fba", "1e-5", 37, "FORt"), decision_type="infeasibility",
               outcome="CONTRADICTED" if pts else "NOT-CHECKED", route=pts[0].strength if pts else "none",
               episode="E15 FORt follow-up", phase="publication_20261003", date="2026-10-03",
               family=FAMILY_NOTES["core_fba"], arm="fba", ceiling=37, floor=_rec["policy"]["activity_eps"],
               params=gparams(_rec["policy"]), method=f"membership query ({_name})",
               numerical_decision="FORt membership query at C37 infeasible",
               selection="exploratory follow-up triggered by a rejected run",
               evidence=PUB + f"numerics_{_name}.json ({_rec['raw_file']})",
               check_evidence=(f"{pts[0].label} ({pts[0].evidence})" if pts else ""))

# Counterexample diagnostics on the archived C=39 expansion query
for _d in _pubsum["counterexample_diagnostics"]:
    if _d["status"] != "infeasible":
        continue
    simple_row(qkey=(TASK_PROBLEM["iML1515_acetate_lysine_fba"], "fba", "1e-7", 39, "unseen-participant query"),
               decision_type="infeasibility", outcome="CONTRADICTED", route="exact",
               episode="E16 counterexample re-solves", problem_id=TASK_PROBLEM["iML1515_acetate_lysine_fba"], phase="publication_20261003", date="2026-10-03",
               family="iML1515 acetate lysine FBA (genome)", arm="fba", ceiling=39, floor=1e-7,
               params=gparams(_d["policy"]), method=_d["raw_file"].split("/")[-1].replace(".json.gz", ""),
               numerical_decision="reloaded exported C=39 unseen-participant MIP infeasible",
               selection="diagnostic re-solves of an already contradicted query",
               evidence=PUB + "summary.json:counterexample_diagnostics (" + _d["raw_file"] + ")",
               check_evidence="exact 39-reaction CYTBDpp point, zero-tolerance audit of all 9,000 rows "
                              "(results/census/exact_counterexample/refined/verification.json)")

# Later re-solves of the refuted C=39 query that produced no negative decision (reported, not counted)
NQ = RC + "numerical_qualification/"
NQ_STATUS = Counter()
for _f in sorted((REPO / NQ).glob("*.json")):
    if _f.name == "protocol.json":
        continue
    _d = load(str(_f.relative_to(REPO)))
    NQ_STATUS[("LP relaxation" if _d["profile"]["relax"] else "MIP", _d["status"])] += 1
    assert not _d["contradicted_infeasibility"] or _d["status"] != "infeasible"
_fq_cx = load(RC + "floor_qualification/counterexample.json")
CX_DIAG = Counter(d["status"] for d in _pubsum["counterexample_diagnostics"])
_xp = load(RC + "exact_summary/summary.json")
EXACT_ENERGY = [(e["context"], e["exact_infeasible"]) for e in _xp["energy_controls"]]

# Energy controls, swaps and fixed-support LPs: unchecked infeasibilities
for _e in _pubsum["energy_controls"]:
    simple_row(qkey=(_e["context"], "substrate-free ATP"), decision_type="infeasibility", outcome="NOT-CHECKED",
               route="none", episode="E17 energy controls", phase="publication_20261003", date="2026-10-03",
               family=_e["context"], arm=_e["context"].rsplit("_", 1)[-1], floor="",
               numerical_decision="substrate-free ATP demand infeasible", selection="not checked on the genome family",
               evidence=PUB + "summary.json:energy_controls (" + _e["raw_file"] + ")",
               note=f"exact infeasibility was later shown only for the 163-reaction restricted family "
                    f"(exact_publication_20261004b energy_controls: {EXACT_ENERGY}); a restricted negative does "
                    f"not transfer to the genome family")
for _c in _pubsum["validation_counterexamples"]:
    if _c["status"] != "infeasible":
        continue
    simple_row(qkey=("acetate_lysine_swap", _c["remove"], _c["add"]), decision_type="infeasibility",
               outcome="NOT-CHECKED", route="none", episode="E17 fixed-support swaps", phase="publication_20261003",
               date="2026-10-03", family="iML1515 acetate lysine FBA", arm="fba", ceiling=39, floor=1e-7,
               method="continuous fixed-support LP", numerical_decision=f"swap {_c['remove']}->{_c['add']} infeasible",
               selection="counterexample search; failures not promoted", evidence=_c["raw_file"])
for _f in sorted((REPO / RC / "cofactor_absolute").glob("respiratory_*.json")):
    _d = load(str(_f.relative_to(REPO)))
    if _d["status"] != "infeasible":
        continue
    simple_row(qkey=("glucose_atp_fixed_support", _d["oxygen_reaction"], _d["transport_reaction"]),
               decision_type="infeasibility", outcome="NOT-CHECKED", route="none",
               episode="E17 fixed-support respiratory LPs", phase="cofactor_absolute_20261004", date="2026-10-04",
               family="iML1515 glucose ATP FBA", arm="fba", ceiling=10, floor=1e-7,
               method="continuous fixed-support LP",
               numerical_decision=f"{_d['oxygen_reaction']} + {_d['transport_reaction']} support infeasible",
               selection="not promoted; exact C10 union (restricted family) is consistent but does not imply "
                         "infeasibility of an LP without the activity floor",
               evidence=str(_f.relative_to(REPO)))


# ==========================================================================
# 5. Genome task minima, infeasibilities and closures (conditioned and linear)
# ==========================================================================
def genome_check_min(task, lower):
    pts = contradicting_points(TASK_PROBLEM[task], "fba", None, 1e-7, below=lower)
    if pts:
        return "CONTRADICTED", pts[0].strength, f"{pts[0].label} ({pts[0].evidence})"
    return None, None, None


SCIP_MIN = {}
for _t in TASK_PROBLEM:
    if _t.endswith("tfa"):
        continue
    _r = load(PUB + f"raw/validation_scip_{_t}_minimum.json.gz")
    SCIP_MIN[_t] = _r
TV = {r["key"]: r for r in load(RC + "validation_summary/summary.json")["targeted_queries"]}

for _ph, _ep, _fn in ((CON, "E18 conditioned genome tasks", "publication_conditioned_20261003"),
                      (LIN, "E19 linear genome tasks", "publication_linear_20261003")):
    for _f in sorted((REPO / _ph).glob("tasks_*.json")):
        rel = str(_f.relative_to(REPO))
        d = load(rel)
        t = d["context"]
        pol = d["policy"]
        arm = d["info"]["arm"]
        prob = TASK_PROBLEM[t]
        params = gparams(pol, d["info"].get("activity_formulation", ""))
        m, br = d["minimum"], d["minimum_bracket"]
        fam = f"{t} (genome, problem {prob})"
        base = dict(episode=_ep, phase=_fn, date="2026-10-03", family=fam, arm=arm, floor=pol["activity_eps"],
                    problem_id=prob,
                    params=params, evidence=f"{rel}:minimum ({d['minimum_file']})")
        if br["infeasible"]:
            pts = contradicting_points(prob, arm, None, 1e-7, below=10 ** 9)
            if pts:
                o, rt, ev = "CONTRADICTED", pts[0].strength, f"{pts[0].label} ({pts[0].evidence})"
            elif t == "iML1515_glucose_lysine_tfa":
                o, rt, ev = "UNRESOLVED", "second_solver", ("explicit-linear Gurobi repeat (NumericFocus=3) "
                                                            "reached its limit with no incumbent and bound 3")
            else:
                o, rt, ev = "NOT-CHECKED", "none", ""
            simple_row(qkey=(prob, arm, "task"), decision_type="infeasibility", outcome=o, route=rt,
                       numerical_decision="task minimum query infeasible", check_evidence=ev,
                       selection="all task minima were re-run with a second formulation and, for FBA, SCIP", **base)
            continue
        lower = br["lower"]
        if lower is None or lower <= 0:
            continue
        o, rt, ev = genome_check_min(t, lower)
        dec = (f"optimal k* = {lower}" if br["certified"] else f"time-limited lower bound k* >= {lower}")
        checks = []
        if o is None and t in SCIP_MIN:
            s = SCIP_MIN[t]
            if s["status"] == "optimal" and s["certified_minimum"] and round(s["objective"]) >= lower:
                checks.append(("CONFIRMED", "second_solver", f"SCIP optimal {s['objective']:g} (audited point)"))
            elif s["status"] != "optimal":
                checks.append(("UNRESOLVED", "second_solver",
                               f"SCIP {s['status']} (incumbent {s['objective']}, bound {s['best_bound']:.4g})"))
        if t == "iML1515_glucose_atp_fba" and o is None:
            st = [TV[k] for k in ("atp_full_minimum_C9", "atp_full_minimum_C7")]
            checks.append(("UNRESOLVED", "exact", "exact C9/C7 queries on the unrestricted family: "
                           + ", ".join(f"{q['key']} z3={q['first_status']} cvc5={q['second_status']}" for q in st)))
        if o is not None:
            checks.insert(0, (o, rt, ev))
        if not checks:
            checks.append(("NOT-CHECKED", "none", ""))
        # strongest single outcome for the record; all checks registered on the question
        rank = {"CONTRADICTED": 0, "UNRESOLVED": 1, "CONFIRMED": 2, "NOT-CHECKED": 3}
        exact_first = sorted(checks, key=lambda c: (STRENGTH_ORDER.index(c[1]), rank[c[0]]))
        main = exact_first[0]
        if any(c[0] == "CONTRADICTED" for c in checks):
            main = [c for c in checks if c[0] == "CONTRADICTED"][0]
        row = simple_row(qkey=(prob, arm, "1e-7", "min"), decision_type="minimum_bound", outcome=main[0],
                         route=main[1], numerical_decision=dec, check_evidence=" | ".join(c[2] for c in checks),
                         selection="all task minima (SCIP checks predeclared; exact checks only for glucose ATP "
                                   "and glucose lysine families)", **base)
        for c in checks:
            if c is not main:
                question((prob, arm, "1e-7", "min"), c[1], c[0], c[2], row["record_id"], "minimum_bound", "1e-7")
        for i, run in enumerate(d.get("runs", [])):
            excl = set(run["excluded"])
            if not excl:
                continue
            row = exclusion_row(excluded=excl, problem=prob, arm=arm, ceiling=run["absolute_ceiling"],
                                eps=pol["activity_eps"], qprefix=(prob, arm, "1e-7", run["absolute_ceiling"]),
                                episode=_ep, phase=_fn, date="2026-10-03", family=fam,
                                task=f"absolute ceiling {run['absolute_ceiling']} (slack {run['slack']})",
                                method=run["method"], seed=d.get("seed", ""), params=params,
                                numerical_decision=f"{len(excl)} exclusions",
                                selection="checked only through feasible points found by other routes "
                                          "(counterexample-driven)",
                                evidence=f"{rel}:runs[{i}] ({run['raw_file']})")
            if run["union_closed"]:
                closure_row(row, (prob, arm, "1e-7", run["absolute_ceiling"], "union"))
# Pruned-family minimum transferred from the conditioned C19 union
_pm = _prog["paired_minima"]["pruned"]
assert _pm["bracket"]["certified"] and _pm["bracket"]["lower"] == 18
_pts = contradicting_points(TASK_PROBLEM["iML1515_glucose_atp_fba"], "fba", None, 1e-7, below=18)
simple_row(qkey=(TASK_PROBLEM["iML1515_glucose_atp_fba"], "fba", "1e-7", "pruned-min transfer"),
           decision_type="minimum_bound", outcome="CONTRADICTED" if _pts else "NOT-CHECKED",
           route=_pts[0].strength if _pts else "none", episode="E18 conditioned genome tasks",
           problem_id=TASK_PROBLEM["iML1515_glucose_atp_fba"],
           phase="publication_20261003", date="2026-10-03", family="iML1515 glucose ATP FBA (pruned to the C19 union)",
           arm="fba", floor=1e-7, params="normalised indicators; NumericFocus=0, Presolve=0",
           numerical_decision="certified minimum 18 on the union-pruned model, proposed to transfer to the genome",
           selection="paired full-model minimum run to test the pruning transfer",
           evidence=PUB + "pruning_iML1515_glucose_atp_fba.progress.json:paired_minima.pruned",
           check_evidence="; ".join(f"{p.label} ({p.evidence})" for p in _pts[:3]))

# Brave-reasoning comparison: the CENSUS expansion arm (Gurobi) closes analytical targets
BR = RC + "brave_comparison/"
_bp = load(BR + "protocol.json")
for _f in sorted((REPO / BR).glob("q*_C*_s*.json")):
    _rel = str(_f.relative_to(REPO))
    _d = load(_rel)
    for _i, _r in enumerate(_d["runs"]):
        if _r["method"] != "census_expansion" or not _r["union_closed"]:
            continue
        simple_row(qkey=(f"brave:q{_d['q']}:{'coupled' if _d['coupled'] else 'independent'}", "fba",
                         "1e-5", _d["absolute_ceiling"], "union"),
                   decision_type="union_closure", outcome="CONFIRMED" if _r["truth_valid"] else "CONTRADICTED",
                   route="analytic", episode="E22 brave comparison (CENSUS arm)", phase="brave_comparison_20261004",
                   date="2026-10-04", family=f"analytical q={_d['q']} {'coupled' if _d['coupled'] else 'independent'}",
                   arm="fba", ceiling=_d["absolute_ceiling"], floor=_d["policy"]["activity_eps"],
                   seed=_d["seed"], method="census_expansion", params=gparams(_d["policy"]),
                   numerical_decision=f"closed union of {_r['a_plus']} (truth {len(_d['truth'])})",
                   selection="all 54 predeclared analytical targets",
                   evidence=f"{_rel}:runs[{_i}]", check_evidence="analytical truth (truth_valid)")

# Later minimum decisions on the glucose-ATP family (same problem, GLCDpp available)
_cu = load(RC + "cofactor_union/native_minimum.json")
_s = _cu["scip"]
assert _s["status"] == "optimal" and _cu["policy"]["activity_eps"] == 1e-7
simple_row(qkey=(TASK_PROBLEM["iML1515_glucose_atp_fba"], "fba", "1e-7", "min"), decision_type="minimum_bound",
           outcome="UNRESOLVED", route="second_solver", episode="E20 cofactor minimum",
           problem_id=TASK_PROBLEM["iML1515_glucose_atp_fba"],
           phase="cofactor_union_20261004", date="2026-10-04", family="iML1515 glucose ATP FBA (GLCDpp available)",
           arm="fba", floor=1e-7, solver=SCIP, params=gparams(_cu["policy"]),
           numerical_decision=f"SCIP optimal minimum {_s['objective']:g}",
           selection="two-engine promotion gate (predeclared)",
           evidence=RC + "cofactor_union/native_minimum.json:scip",
           check_evidence=f"independent Gurobi C=k-1 query: {_cu['independent_confirmation']['status']}; "
                          "exact atp_full C9/C7 queries timed out (validation_targeted_20261005)")
for _ctx in ("native",):
    _fq = load(RC + f"floor_qualification/{_ctx}.json")
    _g = _fq["gurobi_minimum"]
    assert _g["status"] == "optimal" and _fq["policy"]["activity_eps"] == 1e-5
    simple_row(qkey=(TASK_PROBLEM["iML1515_glucose_atp_fba"], "fba", "1e-5", "min"), decision_type="minimum_bound",
               outcome="UNRESOLVED", route="second_solver", episode="E21 higher-floor minimum",
               phase="floor_qualification_20261004", date="2026-10-04",
               family="iML1515 glucose ATP FBA at activity floor 1e-5", arm="fba", floor=1e-5,
               params=gparams(_fq["policy"], "warm start"), numerical_decision=f"Gurobi optimal minimum {_g['objective']:g}",
               selection="two-engine promotion gate (predeclared)",
               evidence=RC + f"floor_qualification/{_ctx}.json:gurobi_minimum",
               check_evidence=f"SCIP {_fq['scip_minimum']['status']} with bound {_fq['scip_minimum']['best_bound']:.4g}")




def README_CURATED():
    """Interpretation section; every number below is computed from ROWS/QUESTIONS."""
    out = []
    A = out.append
    rows = [r for r in ROWS if not r["text_only"]]

    def ep(prefix, dtype=None):
        return [r for r in rows if r["episode"].startswith(prefix) and (dtype is None or r["decision_type"] == dtype)]

    def tot(rs, k):
        return sum(r[k] for r in rs)

    def ids(rs):
        return ", ".join(dict.fromkeys(r["record_id"] for r in rs))

    # designed controls
    an_q = q_best.get(("ALL", "analytic"), Counter())
    an_inst = sum(sum(v.values()) for (t, rt), v in inst_route.items() if rt == "analytic" and t != "ALL")
    an_inst_x = sum(v.get("CONTRADICTED", 0) for (t, rt), v in inst_route.items() if rt == "analytic")
    e04x, e04c = ep("E04", "reaction_exclusion"), ep("E04", "union_closure")
    e02x = ep("E02", "reaction_exclusion")
    e03x = ep("E03", "reaction_exclusion")
    e01x = ep("E01", "reaction_exclusion")
    lp_q = [q for q in machine_qs if q["decision_type"] == "reaction_exclusion"
            and question_outcome(q)[1] == "float_reference" and str(q["key"][0]).startswith("iJN1462")]
    lp_qx = [q for q in lp_q if question_outcome(q)[0] == "CONTRADICTED"]
    # exact core
    core_fba_c34 = [q for q in machine_qs if q["key"][0] == CORE_FBA and q["decision_type"] == "reaction_exclusion"
                    and question_outcome(q, {"exact"})[0] == "CONFIRMED"]
    core_tfa_conf = [q for q in machine_qs if q["key"][0] == CORE_TFA and question_outcome(q, {"exact"})[0] == "CONFIRMED"
                     and q["decision_type"] == "reaction_exclusion"]
    core_tfa_unres = [q for q in machine_qs if q["key"][0] == CORE_TFA and question_outcome(q, {"exact"})[0] == "UNRESOLVED"
                      and q["decision_type"] == "reaction_exclusion"]
    core_fba_inst = sum(r["by_route"].get(("CONFIRMED", "exact"), 0) for r in rows
                        if r["problem_id"] == CORE_FBA and r["decision_type"] == "reaction_exclusion")
    core_1e7 = [q for q in machine_qs if q["key"][0] in (CORE_FBA, CORE_TFA) and q["floor_class"] == "1e-7"]
    core_1e7_checked = [q for q in core_1e7 if q["checks"]]
    # closures tested exactly
    names = {CORE_FBA: "E. coli core FBA", CORE_TFA: "E. coli core TFA"}
    names.update({v: k for k, v in TASK_PROBLEM.items()})
    clo = [q for q in machine_qs if q["decision_type"] == "union_closure" and "exact" in q["checks"]]
    clo_lines = []
    for q in sorted(clo, key=lambda q: (str(q["key"][0]), str(q["key"][2]), int(q["key"][3]))):
        o = question_outcome(q)[0]
        clo_lines.append(f"{names.get(q['key'][0], q['key'][0])} C={q['key'][3]} floor {q['key'][2]}: {o}")
    # genome-scale minimum / infeasibility decisions
    gen = [r for r in rows if r["episode"][:3] in ("E09", "E16", "E18", "E19", "E20", "E21")
           and r["decision_type"] in ("minimum_bound", "infeasibility")]
    seen, gen_dec = set(), []
    for r in gen:
        key = (r["problem_id"] or r["family"], r["decision_type"],
               r["numerical_decision"].split(": ", 1)[-1] if (r["episode"].startswith("E09") and
               r["decision_type"] == "minimum_bound") or r["episode"].startswith("E16") else r["record_id"])
        if key in seen:
            continue
        seen.add(key)
        gen_dec.append(r)
    g = Counter(r["outcome"] for r in gen_dec)
    gen_checked = [r for r in gen_dec if r["outcome"] != "NOT-CHECKED"]
    gen_exact_conf = [r for r in gen_dec if r["outcome"] == "CONFIRMED" and r["check_strength"] == "exact"]
    gen_exact_x = [r for r in gen_dec if r["outcome"] == "CONTRADICTED" and r["check_strength"] == "exact"]
    gen_float_x = [r for r in gen_dec if r["outcome"] == "CONTRADICTED" and r["check_strength"] == "float_reference"]
    gen_part_x = [r for r in gen_dec if r["outcome"] == "CONTRADICTED" and r["check_strength"] == "partial_audit"]
    # presolve parity
    pp = ep("E08")
    pb = ep("E09", "minimum_bound")

    A("## 4. Reading the numbers")
    A("")
    A(f"**Designed controls.** Every numerical negative decision on a constructed family with analytical truth "
      f"agreed with that truth: {an_q.get('CONFIRMED', 0)} distinct questions, {an_inst} decision instances, "
      f"{an_inst_x} contradicted (union-direct, census-pilot, publication benchmark and fixture controls, and the "
      f"brave-comparison CENSUS arm). These families have at most a few dozen counted reactions; they test the "
      f"logic, not genome-scale numerics.")
    A("")
    A(f"**Small biological references (iJN1462, 12 counted exchanges).** Against exhaustive subset LPs, "
      f"{len(lp_q)} distinct exclusion questions were checked and {len(lp_qx)} were false, all on the "
      f"carbon-alternatives case and all from `superset.per_reaction_scan`. With the 2026-09-11 harness "
      f"(parsimony row neutralised by gap 1e6, i.e. a dense 5,858-term row with right-hand side about 3.6e8, "
      f"shipped per-arm Gurobi defaults) the scan produced {tot(e02x, 'contradicted')} false exclusions among "
      f"{tot(e02x, 'instances')} in an 8-seed sweep ({sum(1 for r in e02x if r['contradicted'])} of 8 seeds; E02) and "
      f"{tot(e01x, 'contradicted')} among {tot(e01x, 'instances')} exclusions in the 252-arm pilot (E01). After the "
      f"row was omitted, the scan still excluded EX_2dhglcn_e (0.79% growth headroom) at 2 of 8 seeds under both "
      f"status guards ({tot(e03x, 'contradicted')} of {tot(e03x, 'instances')}; E03) and once in the 252-arm "
      f"common-profile replay: {tot(e04x, 'contradicted')} of {tot(e04x, 'instances')} exclusions, "
      f"{tot(e04c, 'contradicted')} of {tot(e04c, 'instances')} closed unions (E04). The RHS sweep (E06) shows "
      f"two false infeasibility statuses that violate monotonicity in the row's right-hand side.")
    A("")
    A(f"**Core model, exact.** The {len({q['key'][4] for q in core_fba_c34 if q['key'][3] == 34})} FBA "
      f"exclusions at ceiling 34 were confirmed by a dual-UNSAT, Ethos-checked refutation at floor 1e-6, which "
      f"transfers to the numerical decisions at floors 1e-6 and 1e-5 ({len(core_fba_c34)} distinct questions, {core_fba_inst} "
      f"instances across union-thermo, publication, benchmark-v2, linear and robustness runs). Under TFA, FRD7 and "
      f"SUCDi exclusions at ceilings up to 37 were confirmed exactly ({len(core_tfa_conf)} questions); FUM stayed "
      f"unresolved (z3 UNSAT, cvc5 process timeout; {len(core_tfa_unres)} questions). None of the "
      f"{len(core_1e7)} core decisions at floor 1e-7 could be tested by transfer ({len(core_1e7_checked)} checked). "
      f"One core FBA exclusion was false: FORt at ceiling 37, floor 1e-5, Presolve=2/NumericFocus=0 (the run was "
      f"already flagged invalid; two fresh re-solves also returned infeasible); an exact 37-reaction point and a "
      f"float-audited 36-reaction point contain FORt.")
    A("")
    A("**Closed unions tested exactly** (distinct questions): " + "; ".join(clo_lines) + ". Every genome-scale "
      "closure that met an exact test was contradicted; the contradicting points were found by later, unrelated "
      "searches, so the remaining exclusions of those unions are unchecked rather than confirmed.")
    A("")
    A(f"**Genome-scale minimum and infeasibility decisions** (iML1515/iJN1462 whole networks, E09, E16 and "
      f"E18-E21; identical repeated pool-B runs and the two re-solves of one exported query counted once): "
      f"{len(gen_dec)} decisions, {g['CONTRADICTED']} contradicted ({len(gen_exact_x)} exactly, "
      f"{len(gen_float_x)} by fully audited floating-point points, {len(gen_part_x)} by a partially audited point), "
      f"{g['CONFIRMED']} confirmed (by a second floating-point solver only), {g['UNRESOLVED']} unresolved, "
      f"{g['NOT-CHECKED']} not checked. {len(gen_exact_conf)} were confirmed exactly. Of the "
      f"{len(gen_checked)} that were checked, {g['CONTRADICTED']} were contradicted.")
    A("")
    A(f"**Re-solves of the refuted query.** The exported C=39 acetate-lysine query was re-solved five times on "
      f"2026-10-03 ({', '.join(f'{k}: {v}' for k, v in sorted(CX_DIAG.items()))}; the optimal run was given the "
      f"known point, and the two infeasible statuses are the E16 records) and nine times on 2026-10-04 "
      f"({', '.join(f'{k[0]} {k[1]}: {v}' for k, v in sorted(NQ_STATUS.items()))}); a cold run at floor 1e-5 "
      f"ended with status {_fq_cx['status']}. Apart from the two E16 statuses, none of these re-solves returned a "
      f"negative decision, and none certified the original one.")
    A("")
    A(f"**Presolve parity.** Presolve=0 re-solves agreed with all {len(pp)} Presolve=2 optima on uptake pools and "
      f"subsystem tiers (5 Stage-C2 pairs, 6 Stage-C/S pairs). On the 2,375-reaction whole network the Presolve=2 "
      f"'optimal' z*=2001 (k*=374; recorded {len(pb)} times) was contradicted by a Presolve=0 point at 2002 that was "
      f"audited only on its declared-inactive fluxes; two Presolve=0 attainability probes then declared z>=2001 "
      f"and z>=2002 infeasible within about one second. Agreement on small instances did not carry over.")
    A("")
    A("## 5. Contradicted cases (one line each)")
    A("")
    cases = [
        ("C1", "E01/E02", "2026-09-11", "iJN1462 carbon alternatives, k*=1, per-reaction scan, Gurobi shipped defaults "
         "(Presolve=2, MIPGap=1e-6), parsimony row gap 1e6",
         "EX_2dhglcn_e, EX_glc__D_e, EX_1ag160_e, EX_1ag180_e, EX_12dgr160_e excluded at 3 of 8 seeds",
         "exhaustive subset LPs (float, Presolve=0)",
         ids([r for r in rows if r["episode"][:3] in ("E01", "E02") and r["contradicted"]]),
         "results/census/first_figures/runs/scan_seed_dependence.json; .../first_figures/runs/method_pilot_all.json; "
         "reference .../first_figures/exact_reference/ijn1462_carbon_subset_reference.json"),
        ("C2", "E03/E04", "2026-09-14", "same case after the row was omitted (gap=inf), Presolve=2, NumericFocus=1",
         "EX_2dhglcn_e excluded at seeds 2 and 6 (both status guards) and at seed 2 in the 252-arm replay",
         "exhaustive subset LPs; independent probe rebuild optimal at target",
         ids([r for r in rows if r["episode"][:3] in ("E03", "E04") and r["contradicted"]]),
         "results/census/soundness_replay/runs/{cutoff_repair_before_after,replay_common_profile}.json"),
        ("C3", "E05", "2026-09-14", "same case, backbone.probing.two_pass, Presolve=2 with NumericFocus=0",
         "A+ = 9 where the truth is 10 (member not named)", "subset LPs (text record only)",
         ids([r for r in ROWS if r["text_only"]]),
         "configs/census/soundness_replay/REPLAY_CONTRACT.md section 5; "
         "results/census/soundness_replay/claim_disposition.md"),
        ("C4", "E06", "2026-09-14", "scan probe with the parsimony row at varying right-hand sides",
         "infeasible at RHS 1e12 (EX_glc__D_e) and 1e6 (EX_2dhglcn_e) although feasible at smaller RHS",
         "feasible points of nested tighter rows (float)", ids(ep("E06")),
         "results/census/soundness_replay/scan_probe_diagnosis_*.json"),
        ("C5", "E09", "2026-09-27/28", "iML1515 FBA whole network (2,375 counted), Presolve=2 vs 0",
         "Presolve=2 OPTIMAL z*=2001 (k*=374, three runs); Presolve=0 probes z>=2001 and z>=2002 infeasible",
         "Presolve=0 point at 2002, inactive-flux audit only (partial)", ids(ep("E09")),
         "results/census/organisms/t13_gap_probe_iML1515_fba_B.json, "
         "t14_zstar_audit_iML1515_fba_B.json, t14_zstar_feasibility_iML1515_fba_B.json; correction_20260928 in "
         "t11 and scale_calibration/t10"),
        ("C6", "E13/E15", "2026-10-03", "E. coli core FBA, C=37, floor 1e-5, Presolve=2, NumericFocus=0",
         "FORt membership infeasible (run flagged invalid; two fresh re-solves infeasible)",
         "exact 37-reaction point (validation campaign) and float-audited 36-reaction point",
         ids([r for r in rows if r["contradicted"] and "FORt" in (r["contradicting_items"] + r["numerical_decision"])]),
         "results/census/participation_study/{robustness_presolve_fba,numerics_fba_FORt_*}.json; "
         "results/census/validation_campaign/targets/core_fba_C37_s0_census_expansion.json.gz"),
        ("C7", "E18", "2026-10-03", "iJN1462 glucose ATP, normalised indicators, NumericFocus=0",
         "task minimum query infeasible", "SCIP 10-reaction point with full float audit (and Gurobi linear optimum 10)",
         ids([r for r in rows if r["contradicted"] and r["problem_id"] == TASK_PROBLEM["iJN1462_glucose_atp_fba"]]),
         "results/census/participation_conditioned/tasks_iJN1462_glucose_atp_fba.json; "
         "results/census/participation_study/raw/validation_scip_iJN1462_glucose_atp_fba_minimum.json.gz"),
        ("C8", "E18", "2026-10-03", "iML1515 glucose ATP, conditioned, C=19 (slack 1), floor 1e-7",
         "closed union of 18 (2,355 exclusions) and pruned minimum 18 proposed to transfer",
         "exact points of at most 16 reactions from the 163- and 1,201-candidate families (all native rows kept) and the "
         "float-audited 12-reaction full-model point",
         ids([r for r in rows if r["contradicted"] and r["problem_id"] == TASK_PROBLEM["iML1515_glucose_atp_fba"]]
             + [r for r in rows if r["contradicted"] and "pruned" in r["family"]]),
         "results/census/participation_conditioned/tasks_iML1515_glucose_atp_fba.json; "
         "results/census/participation_study/pruning_iML1515_glucose_atp_fba.progress.json; "
         "results/census/exact_biology_reduced/native_C*.json"),
        ("C9", "E16/E18/E19", "2026-10-03", "iML1515 acetate lysine, floor 1e-7 (normalised NumericFocus=0; linear "
         "NumericFocus=3, IntegralityFocus=1)",
         "minimum 277 (conditioned) and 39 (linear); closed unions C=39 and C=40 (2,334 exclusions each); two re-solves "
         "of the exported C=39 query infeasible",
         "exact 39-reaction CYTBDpp point (zero tolerance, 9,000 rows); SCIP 38-reaction float-audited point "
         "(MDH2, POX outside the union; refutes 39)",
         ids([r for r in rows if r["contradicted"] and r["problem_id"] == TASK_PROBLEM["iML1515_acetate_lysine_fba"]]
             + ep("E16")),
         "results/census/exact_counterexample/refined/; results/census/participation_study/raw/"
         "validation_scip_iML1515_acetate_lysine_fba_minimum.json.gz; results/census/participation_linear/"
         "tasks_iML1515_acetate_lysine_fba.json"),
        ("C10", "E18/E19", "2026-10-03", "iML1515 glucose lysine, floor 1e-7",
         "minimum 86 (conditioned) and 43 (linear); closed union C=86 (2,287 exclusions)",
         "exact 38- and 39-reaction points audited against the unrestricted rows; SCIP 39-reaction float point",
         ids([r for r in rows if r["contradicted"] and r["problem_id"] == TASK_PROBLEM["iML1515_glucose_lysine_fba"]]),
         "results/census/validation_targeted/queries/lysine_candidate_minimum_C38.json.gz; "
         "results/census/validation_campaign/targets/lysine_*.json.gz"),
    ]
    A("| Case | Episode | Date | Family and profile | Numerical decision | Refuted by | Records | Evidence |")
    A("|---|---|---|---|---|---|---|---|")
    for c in cases:
        A("| " + " | ".join(c[:6]) + f" | {c[6]} | `{c[7]}` |")
    A("")
    A("## 6. Unresolved cases")
    A("")
    A("- Core TFA FUM exclusion at C<=37 (floors 1e-5): SCIP agrees; exact z3 UNSAT but cvc5 timed out, so not "
      "promoted (validation_targeted/queries/core_tfa_C37_FUM.json.gz). Core TFA closures at C=34/35/37 "
      "are therefore only partially checked.")
    A("- iML1515 glucose ATP minimum 10 (Gurobi linear, SCIP twice, Gurobi at floor 1e-5): exact queries for "
      "<=9 and <=7 timed out in both engines (atp_full_minimum_C9/C7); the independent Gurobi below-ten query "
      "and SCIP at floor 1e-5 hit their limits.")
    A("- iML1515 acetate ATP minimum 24 (linear) and lower bound 19 (conditioned): SCIP timed out with bound "
      "13.84 and an audited 24-reaction point.")
    A("- iML1515 glucose lysine TFA 'infeasible' (conditioned): the explicit-linear repeat reached its limit with "
      "no incumbent; no later TFA lysine result exists.")
    A("")
    A("## 7. Suggested manuscript sentences")
    A("")
    ex = q_exact.get("ALL", Counter())
    exc = q_exact.get("union_closure", Counter())
    exm = q_exact.get("minimum_bound", Counter())
    A(f"1. \"We re-examined every recorded floating-point negative decision for which an independent check "
      f"exists. On constructed families with analytical truth, none of {an_inst} numerical exclusions, closures, "
      f"minima or infeasibility statuses ({an_q.get('CONFIRMED', 0)} distinct questions) was wrong; these "
      f"controls are small and do not test genome-scale numerics.\"")
    A(f"2. \"In a 252-run replay on seven small reference cases, {tot(e04x, 'contradicted')} of "
      f"{tot(e04x, 'instances')} numerical exclusions was false (a near-threshold alternative carbon source with "
      f"0.79% growth headroom); before a badly scaled parsimony row was removed, the same scan produced "
      f"{tot(e02x, 'contradicted')} false exclusions among {tot(e02x, 'instances')} across eight seeds.\"")
    A(f"3. \"Of {sum(exc.values())} numerically closed participation unions later tested with exact rational "
      f"arithmetic, all {exc['CONTRADICTED']} genome-scale closures were contradicted by exactly verified feasible "
      f"networks, {exc['CONFIRMED']} core-model FBA closures (one union at two activity floors, "
      f"{len({q['key'][4] for q in core_fba_c34 if q['key'][3] == 34})} excluded reactions) were confirmed, and "
      f"{exc['UNRESOLVED']} thermodynamic core closures were only partially checked (FRD7 and SUCDi confirmed, "
      f"FUM unresolved after a second-engine timeout, the other exclusions not queried).\"")
    A(f"4. \"Of {len(gen_dec)} genome-scale minimum-size or infeasibility decisions, {g['CONTRADICTED']} "
      f"were contradicted by feasible networks ({len(gen_exact_x)} verified exactly, {len(gen_float_x)} by full "
      f"floating-point audit, {len(gen_part_x)} by a partial audit), "
      f"{g['UNRESOLVED']} could not be settled by a second solver or by exact queries within their limits, "
      f"{g['CONFIRMED']} was corroborated only by a second floating-point solver and {g['NOT-CHECKED']} were not "
      f"checked; none was confirmed exactly.\"")
    A(f"5. \"Presolve-off re-solves reproduced all {len(pp)} subsystem- and uptake-scale optima but not the "
      f"whole-network optimum, which a feasible point contradicted; agreement between numerical routes on small "
      f"instances therefore did not predict reliability at genome scale. These counts describe where checks were "
      f"made — on controls and on doubtful or decisive claims — and are not an estimate of a general error "
      f"rate.\"")
    A("")
    return "\n".join(out)


# ==========================================================================
# 6. Aggregation
# ==========================================================================
def question_outcome(q, routes=None):
    checks = {r: v for r, v in q["checks"].items() if routes is None or r in routes}
    if not checks:
        return "NOT-CHECKED", None
    if any(v[0] == "CONTRADICTED" for v in checks.values()):
        r = min((r for r, v in checks.items() if v[0] == "CONTRADICTED"), key=STRENGTH_ORDER.index)
        return "CONTRADICTED", r
    r = min(checks, key=STRENGTH_ORDER.index)
    return checks[r][0], r


DTYPES = ["reaction_exclusion", "union_closure", "minimum_bound", "infeasibility"]
ENERGY_CONTEXTS = {e["context"] for e in _pubsum["energy_controls"]}
SCALES = ["constructed control", "small reference (iJN1462 uptake, 12 counted)", "E. coli core model",
          "genome background, restricted counted pool", "whole genome"]


def scale_of(key0) -> str:
    k = str(key0)
    if k in ENERGY_CONTEXTS or k in TASK_PROBLEM.values() or k in (
            "iML1515_fba_poolB", "acetate_lysine_swap", "glucose_atp_fixed_support", "iML1515_glucose_R4_tfa"):
        return SCALES[4]
    if k in (CORE_FBA, CORE_TFA) or k.startswith(("core-variant:", "ud_pilot:")):
        return SCALES[2]
    if k.endswith(("_poolA", "_uptake_19", "_internal_1252")) or k.startswith(("ut:", "iML1515_")):
        return SCALES[3]
    if k.startswith("iJN1462_carbon") or k == "iJN1462_uptake_only":
        return SCALES[1]
    return SCALES[0]

FLOORS = ["1e-7", "1e-6", "1e-5", "other"]
machine_rows = [r for r in ROWS if not r["text_only"]]
inst_total = defaultdict(Counter)
inst_route = defaultdict(Counter)
inst_floor = defaultdict(Counter)
episodes = defaultdict(Counter)
episode_meta = defaultdict(lambda: {"solvers": set(), "phases": set(), "dates": set(), "params": set(),
                                    "selection": set()})
for r in machine_rows:
    for (oc, route), n in r["by_route"].items():
        inst_total[r["decision_type"]][oc] += n
        inst_total["ALL"][oc] += n
        inst_route[(r["decision_type"], route)][oc] += n
        inst_floor[(r["decision_type"], r["floor_class"])][oc] += n
        episodes[(r["episode"], r["decision_type"])][oc] += n
    m = episode_meta[r["episode"]]
    m["solvers"].add(r["solver"])
    m["phases"].add(r["phase"])
    m["dates"].add(r["date"])
    m["selection"].add(r["selection"])

machine_qs = [q for q in QUESTIONS.values() if not q["text_only"]]
q_best = defaultdict(Counter)
q_floor = defaultdict(Counter)
q_route = defaultdict(Counter)
q_exact = defaultdict(Counter)
q_exact_analytic = defaultdict(Counter)
for q in machine_qs:
    o, r = question_outcome(q)
    for t in (q["decision_type"], "ALL"):
        q_best[(t, r or "none")][o] += 1
        q_floor[(t, q["floor_class"])][o] += 1
    for route, (oc, _ev) in q["checks"].items():
        q_route[(q["decision_type"], route)][oc] += 1
        q_route[("ALL", route)][oc] += 1
    oe, _ = question_outcome(q, {"exact"})
    if oe != "NOT-CHECKED":
        q_exact[q["decision_type"]][oe] += 1
        q_exact["ALL"][oe] += 1
    oa, _ = question_outcome(q, {"exact", "analytic"})
    if oa != "NOT-CHECKED":
        q_exact_analytic[q["decision_type"]][oa] += 1
        q_exact_analytic["ALL"][oa] += 1

q_scale = defaultdict(Counter)
for q in machine_qs:
    o, _r = question_outcome(q)
    q_scale[(scale_of(q["key"][0]), q["decision_type"])][o] += 1
    q_scale[(scale_of(q["key"][0]), "ALL")][o] += 1

contradicted_rows = [r for r in ROWS if r["contradicted"]]
unresolved_rows = [r for r in ROWS if r["unresolved"] and not r["contradicted"]]
contradicted_qs = sorted((q for q in QUESTIONS.values() if question_outcome(q)[0] == "CONTRADICTED"),
                         key=lambda q: [str(x) for x in q["key"]])

# ==========================================================================
# 7. Outputs
# ==========================================================================
OUT.mkdir(parents=False, exist_ok=True)
_unexpected = sorted(p.name for p in OUT.iterdir()
                     if p.name not in ("summary.json", "table.tsv", "README.md", "questions.tsv"))
if _unexpected:
    raise SystemExit(f"refusing to write into {OUT}: unexpected files {_unexpected}")

COLS = ["record_id", "episode", "phase", "date", "family", "problem_id", "task", "arm", "ceiling", "floor",
        "floor_class", "solver", "params", "decision_type", "numerical_decision", "method", "seed", "instances",
        "confirmed", "contradicted", "unresolved", "not_checked", "outcome", "check_strength", "check_route",
        "contradicting_items", "unresolved_items", "check_evidence", "selection", "evidence", "run_flagged_invalid",
        "text_only", "note"]
buf = io.StringIO()
w = csv.DictWriter(buf, fieldnames=COLS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
w.writeheader()
for r in ROWS:
    w.writerow({k: ("" if r.get(k) is None else str(r.get(k)).replace("\t", " ").replace("\n", " ")) for k in COLS})
(OUT / "table.tsv").write_text(buf.getvalue())


def odict(c):
    return {o: c.get(o, 0) for o in OUTCOMES}


def short(r):
    return {k: r[k] for k in ("record_id", "episode", "phase", "date", "family", "arm", "ceiling", "floor", "solver",
                              "params", "decision_type", "numerical_decision", "method", "seed", "instances",
                              "contradicted", "unresolved", "check_strength", "contradicting_items", "check_evidence",
                              "selection", "evidence", "text_only", "run_flagged_invalid", "note")}


SELECTION_BIAS = [
    "Designed controls dominate the CONFIRMED counts: analytical fixtures, planted families and two small "
    "iJN1462 uptake cases (12 counted reactions) were checked exhaustively because their truth is cheap. Their "
    "agreement says little about genome-scale behaviour.",
    "Genome-scale checks were outcome-driven: the CYTBDpp/CYTBD2pp/NADH17pp swaps, the SCIP minima and the "
    "exact lysine/ATP points were sought after a decision looked doubtful or in order to qualify one. A "
    "genome-scale exclusion is CONTRADICTED only if some later feasible point happened to use that reaction; "
    "the remaining exclusions of the same closed unions are NOT-CHECKED, not confirmed.",
    "Exact checks concentrated on decisions the manuscript relies on (core C34 residual, FRD7/FUM/SUCDi/PFK at "
    "C37, task minima at C9/C7/C38). Exact refutations transfer only to equal or higher activity floors, so "
    "the 1e-7 core decisions remain unchecked even where the 1e-6 analogue was proved.",
    "Repetition: the same question was asked by several methods, seeds and phases. Instance counts weight "
    "large closed unions heavily (one genome closure contributes >2,000 exclusions); the question-level and "
    "claim-level tables are the appropriate denominators.",
    "The presolve parity checks compare Gurobi with Gurobi; the SCIP checks compare two floating-point "
    "solvers. Agreement in either is corroboration, not proof. The pool-B contradiction rests on a point "
    "audited only on its declared-inactive fluxes.",
    "Only decisions present in the parsed records are counted. Decisions held only in logs, superseded "
    "progress files or prose are not counted (one text-only false exclusion is listed separately).",
]
OUT_OF_SCOPE = [
    "Exact-engine (z3/cvc5) statuses from 2026-10-04 onward: these are not floating-point decisions; negatives "
    "were promoted only with matching UNSAT and an Ethos-checked proof.",
    "The clingo-lpx brave route's false UNSAT on the reverse-flux control "
    "(mixed_validation_qualification/verification.json: failed_controls=['reverse_sat']): an "
    "unchecked non-floating route, caught by a control and repaired in v3.",
    "Adapter inference defects that are not numerical (the scale study's family_closed flag, critical review "
    "item 1; the topology-grouping false establishment, a positive error).",
    "Numerical positives that failed audits (35 rejected witnesses in publication_20261003; the nominally optimal "
    "SCIP native C=11 point in cofactor_absolute_20261004; the Gurobi core TFA 34-reaction point whose binary "
    "state is exactly infeasible in validation_targeted_20261005). These are false positives, not negatives.",
    "Phases created on 2026-10-08 (ceiling_series_20261008, glcd_minimum_20261008, membership_baseline_20261008) "
    "and the census_scale_s_20260928 aborted attempt; the slack sweep's k* repeats the Stage-S R2 question.",
]

summary = {
    "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    "script": "scripts/census/analyze_numerical_reliability.py",
    "native_optimisation_calls": 0,
    "scope": ("Recorded CENSUS evidence 2026-09-11..2026-10-05. Numerical (floating-point) negative decisions and "
              "every later independent check found in the parsed records. Not an estimate of a field-wide error "
              "rate; see selection_bias."),
    "definitions": {
        "instance": "one numerical decision in one run (one excluded reaction in one method/seed/run, one closed "
                    "union, one reported minimum, one infeasible status)",
        "question": "a distinct decision target: (physical problem digest, arm, activity floor, ceiling, reaction) "
                    "for exclusions, (..., ceiling, 'union') for closures, (..., 'min') for minima, (problem, query) "
                    "for infeasibility; repeated runs, methods, seeds and phases asking the same question count once",
        "routes": {
            "exact": "exact rational SMT refutation (z3 and cvc5 UNSAT plus an Ethos-checked CPC proof), or an exact "
                     "rational point audited at zero tolerance against all native rows",
            "analytic": "analytical truth of a constructed fixture or planted family",
            "float_reference": "independent floating-point reference (exhaustive subset LPs at Presolve=0) or a fully "
                                "audited floating-point point from another route or formulation",
            "second_solver": "SCIP or a second formulation agreeing or failing to decide, without a point audit",
            "presolve_resolve": "same Gurobi model re-solved with Presolve=0",
            "partial_audit": "point audited on declared-inactive fluxes only",
        },
        "outcomes": {
            "CONFIRMED": "the independent check agrees",
            "CONTRADICTED": "the independent check refutes the decision",
            "UNRESOLVED": "a check was attempted but was inconclusive (timeout, only one exact engine, or a closed "
                          "union of which only some exclusions were checked and none was contradicted)",
            "NOT-CHECKED": "no independent check found",
        },
        "transfer": "exact UNSAT at (C,e) confirms exclusions at (C'<=C, e'>=e) on the same problem digest; a point of "
                    "size s with smallest active |flux| f contradicts exclusions at (C'>=s, e'<=f) and lower bounds "
                    "above s",
    },
    "family_digests": {"core_fba": CORE_FBA, "core_tfa": CORE_TFA, **TASK_PROBLEM},
    "n_records": len(ROWS),
    "n_records_text_only": sum(r["text_only"] for r in ROWS),
    "n_questions": len(machine_qs),
    "instances_by_decision_type": {k: odict(v) for k, v in inst_total.items()},
    "instances_by_decision_type_and_route": {f"{a}|{b}": odict(v) for (a, b), v in sorted(inst_route.items())},
    "instances_by_decision_type_and_floor": {f"{a}|{b}": odict(v) for (a, b), v in sorted(inst_floor.items())},
    "instances_by_episode": {f"{a}|{b}": odict(v) for (a, b), v in sorted(episodes.items())},
    "questions_by_decision_type_and_best_route": {f"{a}|{b}": odict(v) for (a, b), v in sorted(q_best.items())},
    "questions_by_decision_type_and_floor": {f"{a}|{b}": odict(v) for (a, b), v in sorted(q_floor.items())},
    "questions_by_scale_and_decision_type": {f"{a}|{b}": odict(v) for (a, b), v in sorted(q_scale.items())},
    "questions_checked_per_route": {f"{a}|{b}": odict(v) for (a, b), v in sorted(q_route.items())},
    "questions_checked_exactly": {k: odict(v) for k, v in q_exact.items()},
    "questions_checked_exactly_or_analytically": {k: odict(v) for k, v in q_exact_analytic.items()},
    "contradicted_records": [short(r) for r in contradicted_rows],
    "contradicted_questions": [
        {"key": [str(x) for x in q["key"]], "decision_type": q["decision_type"], "floor_class": q["floor_class"],
         "best_route": question_outcome(q)[1], "checks": {k: list(v) for k, v in q["checks"].items()},
         "records": sorted(q["records"]), "text_only": q["text_only"]} for q in contradicted_qs],
    "unresolved_records": [short(r) for r in unresolved_rows],
    "selection_bias": SELECTION_BIAS,
    "out_of_scope": OUT_OF_SCOPE,
    "inputs_sha256": dict(sorted(INPUTS.items())),
}
(OUT / "summary.json").write_text(json.dumps(summary, indent=1, default=list) + "\n")


# --------------------------------------------------------------------------
# README
# --------------------------------------------------------------------------
def n_of(c, *o):
    return sum(c.get(x, 0) for x in o)


def qcell(t, route):
    c = q_best.get((t, route), Counter())
    if route == "none":
        return str(c.get("NOT-CHECKED", 0))
    parts = []
    for o, lab in (("CONFIRMED", "c"), ("CONTRADICTED", "x"), ("UNRESOLVED", "u")):
        if c.get(o):
            parts.append(f"{c[o]}{lab}")
    return " ".join(parts) if parts else "0"


L = []
A = L.append
A("# Numerical negative decisions versus independent checks (CENSUS, solver-free reanalysis)")
A("")
A("Generated by `python3 -I -B scripts/census/analyze_numerical_reliability.py` on "
  f"{summary['generated_utc']}. No optimiser, SMT solver or proof checker was started; the script reads "
  f"{len(INPUTS)} recorded evidence files (digests in `summary.json`). Evidence window: 2026-09-11 to 2026-10-05.")
A("")
A("**Question asked.** How often were numerical (floating-point) negative decisions — an infeasible query, an "
  "excluded reaction, a closed union, a reported optimum or lower bound on k\\* — confirmed, contradicted or left "
  "unresolved when an independent route later checked them, and with what denominators?")
A("")
A("**Units.** An *instance* is one decision in one run. A *question* is one distinct decision target "
  "(physical-problem digest, arm, activity floor, ceiling, reaction / 'union' / 'min'); repeated methods, seeds "
  "and phases asking the same question count once. The check route is the strongest independent route that "
  "reached a verdict: exact (dual exact UNSAT plus Ethos-checked proof, or an exact rational point audited at zero "
  "tolerance) > analytic truth of a constructed family > independent floating-point reference or fully audited "
  "point > second solver/formulation > Presolve=0 re-solve > partial audit.")
A("")
A("## 1. Distinct questions by decision type and strongest independent check")
A("")
A("Cells: c = confirmed, x = contradicted, u = unresolved. Columns are mutually exclusive (a question sits in "
  "its strongest route; a contradiction from any route takes precedence).")
A("")
A("| Decision type | Exact | Analytic truth | Float reference / audited point | Second solver | Presolve=0 re-solve | Partial audit | Not checked | Total |")
A("|---|---|---|---|---|---|---|---|---|")
for t in DTYPES + ["ALL"]:
    tot = sum(sum(c.values()) for (tt, _r), c in q_best.items() if tt == t)
    A(f"| {t.replace('_', ' ')} | {qcell(t, 'exact')} | {qcell(t, 'analytic')} | {qcell(t, 'float_reference')} | "
      f"{qcell(t, 'second_solver')} | {qcell(t, 'presolve_resolve')} | {qcell(t, 'partial_audit')} | "
      f"{qcell(t, 'none')} | {tot} |")
A("")
A("## 1b. Distinct questions by model scale (any route; best outcome)")
A("")
A("| Scale | Decision type | Checked | Confirmed | Contradicted | Unresolved | Not checked |")
A("|---|---|---|---|---|---|---|")
for sc in SCALES:
    for t in DTYPES:
        c = q_scale.get((sc, t))
        if not c:
            continue
        A(f"| {sc} | {t.replace('_', ' ')} | {n_of(c, 'CONFIRMED', 'CONTRADICTED', 'UNRESOLVED')} | "
          f"{c['CONFIRMED']} | {c['CONTRADICTED']} | {c['UNRESOLVED']} | {c['NOT-CHECKED']} |")
A("")
A("## 2. Tested exactly (exact rational SMT or exact point), and exactly-or-analytically")
A("")
A("| Decision type | Tested exactly | Confirmed | Contradicted | Unresolved | Tested exactly or analytically | Confirmed | Contradicted | Unresolved |")
A("|---|---|---|---|---|---|---|---|---|")
for t in DTYPES + ["ALL"]:
    e, a = q_exact.get(t, Counter()), q_exact_analytic.get(t, Counter())
    A(f"| {t.replace('_', ' ')} | {sum(e.values())} | {e['CONFIRMED']} | {e['CONTRADICTED']} | {e['UNRESOLVED']} | "
      f"{sum(a.values())} | {a['CONFIRMED']} | {a['CONTRADICTED']} | {a['UNRESOLVED']} |")
A("")
A("## 3. By activity floor (distinct questions, any route)")
A("")
A("`other` = engine-era witness floor 1e-8 (2026-09-11 to 09-28) and the rescaled 1e-3 variant.")
A("")
A("| Decision type | Floor | Checked | Confirmed | Contradicted | Unresolved | Not checked |")
A("|---|---|---|---|---|---|---|")
for t in DTYPES:
    for f in FLOORS:
        c = q_floor.get((t, f))
        if not c:
            continue
        A(f"| {t.replace('_', ' ')} | {f} | {n_of(c, 'CONFIRMED', 'CONTRADICTED', 'UNRESOLVED')} | {c['CONFIRMED']} | "
          f"{c['CONTRADICTED']} | {c['UNRESOLVED']} | {c['NOT-CHECKED']} |")
A("")
HEAD = L
L = []
A = L.append
A("## 10. By episode (instances)")
A("")
A("| Episode | Decision type | Instances | Confirmed | Contradicted | Unresolved | Not checked | Solver(s) |")
A("|---|---|---|---|---|---|---|---|")
for (ep, t), c in sorted(episodes.items()):
    A(f"| {ep} | {t.replace('_', ' ')} | {sum(c.values())} | {c['CONFIRMED']} | {c['CONTRADICTED']} | "
      f"{c['UNRESOLVED']} | {c['NOT-CHECKED']} | {', '.join(sorted(episode_meta[ep]['solvers']))} |")
A("")
A("Solver parameters per record are in `table.tsv` (column `params`). Engine-era runs (E01-E10) used Gurobi "
  "12.0.3 with tolerances 1e-9; E01/E02 used the shipped per-arm defaults (Presolve=2, MIPGap=1e-6, "
  "IntegralityFocus=1) and a parsimony row with gap 1e6; E04 used Presolve=2, NumericFocus=1, ScaleFlag=2, "
  "IntegralityFocus=1, MIPGap=0; Stages C/C2 used Presolve=2 and Stages S/O Presolve=0 (MIPGap=1e-9, "
  "MIPGapAbs=0.99, NumericFocus=1). From 2026-09-30 every run used Presolve=0 and tolerances 1e-9; the "
  "normalised-indicator tasks and robustness runs NumericFocus=0, the explicit-linear repeat NumericFocus=3 "
  "with IntegralityFocus=1. SCIP checks ran through PySCIPOpt 6.2.1.")
A("")
A("## 11. Every CONTRADICTED decision record")
A("")
A("| Record | Episode | Family / task | C | Floor | Solver, profile | Decision | Contradicted / instances | Check | Evidence |")
A("|---|---|---|---|---|---|---|---|---|---|")
for r in contradicted_rows:
    fam = r["family"][:60].replace("|", "/")
    A(f"| {r['record_id']}{' (text only)' if r['text_only'] else ''} | {r['episode']} | {fam} | {r['ceiling']} | "
      f"{r['floor']} | {r['solver']}; {r['params'][:90].replace('|', '/')} | {r['numerical_decision'][:80]} "
      f"({r['method']}{', seed ' + str(r['seed']) if r['seed'] != '' else ''}) | {r['contradicted']}/{r['instances']} | "
      f"{r['check_strength']}: {(r['contradicting_items'] or r['check_evidence'])[:160].replace('|', '/')} | "
      f"`{r['evidence'][:140]}` |")
A("")
A("## 12. UNRESOLVED decision records (condensed)")
A("")
_grp = defaultdict(list)
for r in unresolved_rows:
    if r["decision_type"] in ("reaction_exclusion", "union_closure"):
        _grp[(r["episode"], r["family"][:60], r["decision_type"])].append(r)
    else:
        A(f"- {r['record_id']} {r['episode']}: {r['family'][:70]}: {r['numerical_decision'][:90]}; "
          f"{(r['check_evidence'] or r['note'])[:220]}")
for (e_, f_, t_), rs in sorted(_grp.items()):
    if t_ == "reaction_exclusion":
        names = sorted({x for r in rs for x in r["unresolved_items"].split(",") if x}
                       | {r["numerical_decision"].split()[0] for r in rs if r["episode"].startswith("E14")})
        A(f"- {e_}: {f_}: {len(rs)} exclusion records with {sum(r['unresolved'] for r in rs)} unresolved "
          f"exclusions ({', '.join(names)}); records {', '.join(r['record_id'] for r in rs)}")
    else:
        A(f"- {e_}: {f_}: {len(rs)} closed unions only partially checked; records "
          f"{', '.join(r['record_id'] for r in rs)}")
A("")
A("## 13. Reproduce")
A("")
A("```sh")
A("python3 -I -B scripts/census/analyze_numerical_reliability.py")
A("```")
A("")
A("Standard library only; reads canonical `results/census/<phase>/` files (relocation index enforced, review "
  "copies, extracted archives and release tarballs refused), writes only this directory, and starts no solver.")
BIAS = ["## 8. Selection bias and limits", ""] + [f"- {s_}" for s_ in SELECTION_BIAS] + [
    "", "## 9. Not counted here", ""] + [f"- {s_}" for s_ in OUT_OF_SCOPE] + [""]
(OUT / "README.md").write_text("\n".join(HEAD) + "\n" + README_CURATED() + "\n\n" + "\n".join(BIAS) + "\n"
                               + "\n".join(L) + "\n")
print(json.dumps({"records": len(ROWS), "questions": len(machine_qs),
                  "instances": odict(inst_total["ALL"]), "inputs": len(INPUTS)}, indent=1))

# ==========================================================================
# 8. Optional per-question table (--questions): the analysis above is not
#    changed; this only writes what it computed, one row per question.
# ==========================================================================
QUESTION_COLS = ["question_key", "decision_type", "floor_class", "scale", "text_only",
                 "outcome_any_route", "best_route_any", "outcome_exact_only", "outcome_exact_or_analytic",
                 "routes_checked", "checks_detail", "n_records", "record_ids", "episodes",
                 "numerical_decision_first_record", "source_records"]
if _ARGS.questions:
    import re as _re

    # Paths keep the names the records use (as in the working repository), so the table is the
    # same in every layout; a release layout's folder names are mapped back before sorting and cutting.
    _REC_RX = _re.compile(r"((?:results|configs)/census/)(" + "|".join(
        sorted(map(_re.escape, _RECORDED), key=len, reverse=True)) + r")(?=/)") if _RECORDED else None

    def _recorded_text(s):
        s = str(s)
        return _REC_RX.sub(lambda m: m.group(1) + _RECORDED[m.group(2)], s) if _REC_RX else s

    def _check_text(ev, rows):
        """A closure's contradicting items were cut at 200 characters when the question was
        recorded (section 3); cut the recorded-name form again so both layouts agree."""
        ev = str(ev)
        for r in rows:
            items = str(r.get("contradicting_items") or "")
            if ev and items.startswith(ev) and ev == items[:200]:
                return _recorded_text(items)[:200]
        return _recorded_text(ev)

    _row_by_id = {r["record_id"]: r for r in ROWS}
    _qbuf = io.StringIO()
    _qw = csv.DictWriter(_qbuf, fieldnames=QUESTION_COLS, delimiter="\t", lineterminator="\n")
    _qw.writeheader()
    for _q in sorted(QUESTIONS.values(), key=lambda q: [str(x) for x in q["key"]]):
        _o, _r = question_outcome(_q)
        _oe, _ = question_outcome(_q, {"exact"})
        _oa, _ = question_outcome(_q, {"exact", "analytic"})
        _rids = sorted(_q["records"])
        _rows = [_row_by_id[i] for i in _rids if i in _row_by_id]
        _qw.writerow({
            "question_key": json.dumps([str(x) for x in _q["key"]]),
            "decision_type": _q["decision_type"],
            "floor_class": _q["floor_class"],
            "scale": scale_of(_q["key"][0]),
            "text_only": _q["text_only"],
            "outcome_any_route": _o,
            "best_route_any": _r or "none",
            "outcome_exact_only": _oe,
            "outcome_exact_or_analytic": _oa,
            "routes_checked": ";".join(sorted(_q["checks"], key=STRENGTH_ORDER.index)),
            "checks_detail": " | ".join(f"{rt}:{v[0]}:{_check_text(v[1], _rows)[:240]}" for rt, v in
                                        sorted(_q["checks"].items(), key=lambda kv: STRENGTH_ORDER.index(kv[0])))
                             .replace("\t", " ").replace("\n", " "),
            "n_records": len(_rids),
            "record_ids": ",".join(_rids[:50]) + (f",...(+{len(_rids) - 50})" if len(_rids) > 50 else ""),
            "episodes": ";".join(sorted({r["episode"] for r in _rows})),
            "numerical_decision_first_record": _recorded_text(_rows[0]["numerical_decision"] if _rows else "").replace("\t", " "),
            "source_records": ";".join(sorted({_recorded_text(str(r["evidence"]).split(":")[0]) for r in _rows}))[:600],
        })
    (OUT / "questions.tsv").write_text(_qbuf.getvalue())
    print(json.dumps({"questions_tsv_rows": len(QUESTIONS)}, indent=1))
