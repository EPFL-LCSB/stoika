#!/usr/bin/env python
"""The gate before any comparative timing: are these the SAME native input?

Counts, shared Gibbs intervals, growth objectives and sampled witnesses are all
insufficient. This compares every decision-relevant field after a native update:
coefficients, senses, domains, both bounds, the objective, and row/column ORDER.

A canonical content match with a different emitted order is a SEMANTIC match,
not a strictly controlled native-input match, and is reported as such -- search
differences under it may not be attributed to interface overhead alone.

Solver-relevant model state that is not part of the mathematics -- starts,
bases, branching priorities, hints, lazy attributes, callbacks -- is read back
and recorded, so its absence is established rather than assumed.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts" / "strata" / "benchmark"))

unfx = float.fromhex
#: exact comparison; these are replayed bit patterns, not recomputed numbers
TOL = 0.0


def snapshot(gm) -> dict:
    gm.update()
    A = gm.getA().tocsr()
    variables = [{"name": v.VarName, "lb": float(v.LB), "ub": float(v.UB),
                  "vtype": v.VType, "obj": float(v.Obj)} for v in gm.getVars()]
    rows = []
    for j, c in enumerate(gm.getConstrs()):
        lo, hi = A.indptr[j], A.indptr[j + 1]
        rows.append({"name": c.ConstrName, "sense": c.Sense, "rhs": float(c.RHS),
                     "terms": [(int(A.indices[k]), float(A.data[k]))
                               for k in range(lo, hi)]})
    return {"variables": variables, "rows": rows,
            "model_sense": int(gm.ModelSense), "obj_con": float(gm.ObjCon),
            "counts": {"vars": gm.NumVars, "rows": gm.NumConstrs,
                       "bin": gm.NumBinVars, "int": gm.NumIntVars,
                       "nnz": gm.NumNZs, "gen": gm.NumGenConstrs,
                       "sos": gm.NumSOS, "qc": gm.NumQConstrs}}


def state_attributes(gm) -> dict:
    """Non-mathematical solver state that would bias a timing comparison.

    Each attribute is compared against ITS OWN Gurobi default -- Start and
    VarHintVal are GRB.UNDEFINED (1e101), BranchPriority and Lazy are 0, and
    Partition is -1, which means "in no partition". A single shared default
    would report every variable of an untouched model as partitioned.
    """
    #: attribute -> (scope, value meaning "not set")
    SPEC = {"has_start": ("Start", "vars", 1e101),
            "branch_priority": ("BranchPriority", "vars", 0),
            "var_hint": ("VarHintVal", "vars", 1e101),
            "partition": ("Partition", "vars", -1),
            "lazy": ("Lazy", "rows", 0)}
    out = {}
    for name, (attr, scope, unset) in SPEC.items():
        try:
            objs = gm.getVars() if scope == "vars" else gm.getConstrs()
            vals = gm.getAttr(attr, objs)
            live = sum(1 for v in vals if v is not None and v != unset)
            out[name] = {"set_on": live, "of": len(vals),
                         "default_value": unset, "scope": scope}
        except Exception as exc:                                  # noqa: BLE001
            out[name] = {"unreadable": type(exc).__name__}
    for a in ("NumStart", "IsMIP"):
        try:
            out[a] = getattr(gm, a)
        except Exception:                                         # noqa: BLE001
            out[a] = None
    return out


def compare(ref: dict, got: dict, ref_label: str, got_label: str) -> dict:
    """Ordered, field-by-field. Reports the first divergences, not just a count."""
    d: dict = {"ref": ref_label, "got": got_label, "differences": [],
               "ordered_match": True, "content_match": True}

    def note(kind, detail):
        d["differences"].append({"kind": kind, **detail})

    if ref["counts"] != got["counts"]:
        note("counts", {"ref": ref["counts"], "got": got["counts"]})
        d["content_match"] = False
    if ref["model_sense"] != got["model_sense"]:
        note("model_sense", {"ref": ref["model_sense"], "got": got["model_sense"]})
        d["content_match"] = False
    if ref["obj_con"] != got["obj_con"]:
        note("objective_constant", {"ref": ref["obj_con"], "got": got["obj_con"]})
        d["content_match"] = False

    # ---- variables, in emitted order --------------------------------------
    n = min(len(ref["variables"]), len(got["variables"]))
    for i in range(n):
        a, b = ref["variables"][i], got["variables"][i]
        for f in ("name", "lb", "ub", "vtype", "obj"):
            if a[f] != b[f]:
                if f == "name":
                    d["ordered_match"] = False
                else:
                    d["content_match"] = False
                if len(d["differences"]) < 40:
                    note("variable", {"index": i, "field": f,
                                      "ref": a[f], "got": b[f],
                                      "ref_name": a["name"], "got_name": b["name"]})
    if len(ref["variables"]) != len(got["variables"]):
        d["content_match"] = False
        note("variable_count", {"ref": len(ref["variables"]),
                                "got": len(got["variables"])})

    # ---- rows, in emitted order -------------------------------------------
    m = min(len(ref["rows"]), len(got["rows"]))
    for j in range(m):
        a, b = ref["rows"][j], got["rows"][j]
        if a["name"] != b["name"]:
            d["ordered_match"] = False
            if len(d["differences"]) < 40:
                note("row_order", {"index": j, "ref": a["name"], "got": b["name"]})
        for f in ("sense", "rhs"):
            if a[f] != b[f]:
                d["content_match"] = False
                if len(d["differences"]) < 40:
                    note("row", {"index": j, "field": f, "name": a["name"],
                                 "ref": a[f], "got": b[f]})
        if sorted(a["terms"]) != sorted(b["terms"]):
            d["content_match"] = False
            if len(d["differences"]) < 40:
                note("row_terms", {"index": j, "name": a["name"],
                                   "ref_nnz": len(a["terms"]),
                                   "got_nnz": len(b["terms"])})
        elif a["terms"] != b["terms"]:
            d["ordered_match"] = False
    if len(ref["rows"]) != len(got["rows"]):
        d["content_match"] = False
        note("row_count", {"ref": len(ref["rows"]), "got": len(got["rows"])})

    d["n_differences"] = len(d["differences"])
    d["verdict"] = ("strictly controlled native input" if d["content_match"]
                    and d["ordered_match"] else
                    "semantic representation match" if d["content_match"] else
                    "NOT EQUIVALENT")
    return d


def compare_by_name(ref: dict, got: dict, ref_label: str, got_label: str,
                    alias: dict[str, str] | None = None) -> dict:
    """Compare two problems emitted by DIFFERENT pipelines, keyed by name.

    ``compare`` is positional: it walks index 0 against index 0, which is the
    right test for three rebuilds of ONE frozen registry and the wrong test for
    two independent pipelines, whose emitted order has no reason to agree and
    whose variable sets may not even coincide.

    This reports the set difference first -- what only one side has -- and
    compares fields only on the shared names, so "these two pipelines disagree"
    is decomposed into "they disagree about WHICH variables and rows exist" and
    "they disagree about the values on the ones they share". Those are different
    findings and conflating them hides both.

    ``alias`` maps a name in ``got`` to its counterpart in ``ref`` for the cases
    where two pipelines spell the same object differently.
    """
    alias = alias or {}

    def key(n):
        return alias.get(n, n)

    out = {"ref": ref_label, "got": got_label, "mode": "name-keyed"}
    for what, rk, gk in (("variables", "variables", "variables"),
                         ("rows", "rows", "rows")):
        a = {v["name"]: v for v in ref[rk]}
        b = {key(v["name"]): v for v in got[gk]}
        only_ref = sorted(set(a) - set(b))
        only_got = sorted(set(b) - set(a))
        shared = sorted(set(a) & set(b))
        diffs = []
        fields = (("lb", "ub", "vtype", "obj") if what == "variables"
                  else ("sense", "rhs"))
        for n in shared:
            for f in fields:
                if a[n][f] != b[n][f]:
                    if len(diffs) < 40:
                        diffs.append({"name": n, "field": f,
                                      "ref": a[n][f], "got": b[n][f]})
        n_field_diffs = sum(
            1 for n in shared for f in fields if a[n][f] != b[n][f])
        out[what] = {"ref_count": len(a), "got_count": len(b),
                     "shared": len(shared),
                     "only_in_ref": len(only_ref), "only_in_got": len(only_got),
                     "only_in_ref_sample": only_ref[:15],
                     "only_in_got_sample": only_got[:15],
                     "field_disagreements_on_shared": n_field_diffs,
                     "field_disagreements_sample": diffs}
    out["model_sense_match"] = ref["model_sense"] == got["model_sense"]
    same_names = (out["variables"]["only_in_ref"] == 0
                  and out["variables"]["only_in_got"] == 0
                  and out["rows"]["only_in_ref"] == 0
                  and out["rows"]["only_in_got"] == 0)
    same_values = (out["variables"]["field_disagreements_on_shared"] == 0
                   and out["rows"]["field_disagreements_on_shared"] == 0)
    out["verdict"] = ("same problem, same names"
                      if same_names and same_values and out["model_sense_match"]
                      else "same objects, different values" if same_names
                      else "different object sets")
    return out


if __name__ == "__main__":
    print(json.dumps({"module": "arch_equality", "tolerance": TOL}, indent=2))
