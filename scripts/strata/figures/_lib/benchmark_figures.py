#!/usr/bin/env python3
"""Render the STRATA BMC Bioinformatics print figure set (4 main + 8 supplementary).

Single command (reads the completed, frozen solve-and-extraction benchmark campaign):

    python scripts/strata/figures/_lib/benchmark_figures.py --arch v2

Numerical inputs are read through the same reviewed, solver-free loaders the
earlier producer used (scripts/strata/figures/_lib/benchmark_panels.py,
imported, never modified), plus two new readers: the controlled construction
benchmark (results/strata/arch_iso_v{1,2}/bench_*.json) and the per-block
first-use decomposition (results/strata/cohort/confirmation/confirm/).
No solver, model or network access. Outputs:

    figures/strata/figure_manifests/print/<stem>.pdf / .svg / .png (600 dpi)
    No manuscript folder is written by this producer.
    results/strata/figure_manifests/print/figure_manifest.json

Construction-only re-render (Supplementary Figure S11) with panels A/B taken from
a later construction campaign and panels C/D (solves, extraction) unchanged from
the solve-and-extraction benchmark; writes only the named stem and its own manifest:

    python scripts/strata/figures/_lib/benchmark_figures.py --only-construction \
        --construction-arch-dir results/strata/benchmark/construction \
        --out-dir figures/strata/figure_manifests/construction --stem figS11_direct_controls_v4 \
        --manifest results/strata/figure_manifests/construction/manifest_figS11_direct_controls_v4.json
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import statistics as st
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def _recorded_names():
    """(folder here, folder as recorded) from recorded_paths.json, longest first."""
    import json
    import os
    spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), "recorded_paths.json")
    with open(spec, encoding="utf-8") as handle:
        prefixes = json.load(handle)["prefixes"]
    pairs = [(new.rstrip("/"), old.rstrip("/")) for old, new in prefixes.items()
             if old.startswith(("results/", "configs/", "data/"))]
    return sorted(pairs, key=lambda pair: -len(pair[0]))


_RECORDED_NAMES = _recorded_names()


def recorded_name(rel):
    """Name a path of this layout as the measurement records name it (the
    working layout they were measured in); other paths are returned unchanged."""
    for new, old in _RECORDED_NAMES:
        if rel == new or rel.startswith(new + "/"):
            return old + rel[len(new):]
    return rel

sys.path.insert(0, str(HERE))

# The reviewed producer is imported for its loaders only (its main() is not run).
_spec = importlib.util.spec_from_file_location(
    "strata_reviewed_note_producer", ROOT / "scripts/strata/figures/_lib/benchmark_panels.py")
OLD = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(OLD)

import print_style as S  # noqa: E402  (after OLD so our rcParams win)
import frozen_policy  # noqa: E402  (a pinned policy may be a verified redaction)
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
import numpy as np  # noqa: E402

OUT = ROOT / "figures/strata/figure_manifests/print"
SUBMISSION = None  # The separately owned print builder copies artwork locally.
MANIFEST = ROOT / "results/strata/figure_manifests/print/figure_manifest.json"
FIGURES: dict[str, dict] = {}
NEW_INPUTS: dict[str, str] = {}
CONFIRM = ROOT / "results/strata/cohort/confirmation/confirm"


def digest(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def track(path) -> Path:
    path = Path(path)
    path = path if path.is_absolute() else ROOT / path
    name = recorded_name(str(path.relative_to(ROOT)))
    value = digest(path)
    if NEW_INPUTS.get(name, value) != value:
        raise ValueError(f"Input changed during rendering: {name}")
    NEW_INPUTS[name] = value
    return path


def load_json(path):
    return json.loads(track(path).read_text())


def cell(values):
    values = [float(v) for v in values]
    if not values or not np.isfinite(values).all():
        raise ValueError("Missing or non-finite values")
    return {"median": st.median(values), "min": min(values), "max": max(values), "n": len(values)}


def fmt(v, digits=3):
    return float(f"{v:.{digits}g}")


# ----------------------------------------------------------------- data: Fig 2

ARCH_EXPECTED = {"construction": 5, "endpoint": 96, "extraction_only": 5}


def arch_campaign_complete(version: str) -> tuple[bool, list[str]]:
    base = ROOT / f"results/strata/arch_iso_{version}"
    problems = []
    for case in S.CASES:
        for pc in ("lp", "milp"):
            p = base / f"bench_{case}_{pc}.json"
            if not p.exists():
                problems.append(f"missing {p.name}")
                continue
            try:
                d = json.loads(p.read_text())
            except json.JSONDecodeError:
                problems.append(f"unreadable {p.name}")
                continue
            routes = d.get("routes", [])
            if version == "v2" and "M" not in routes:
                problems.append(f"{p.name}: route M absent")
            for route in routes:
                for kind, n in ARCH_EXPECTED.items():
                    got = sum(1 for r in d["records"] if r["kind"] == kind and r["route"] == route)
                    if got != n:
                        problems.append(f"{p.name}: {route}/{kind} n={got} (expected {n})")
    return not problems, problems


def load_arch(version: str) -> dict:
    data = {}
    for case in S.CASES:
        for pc in ("lp", "milp"):
            d = load_json(f"results/strata/arch_iso_{version}/bench_{case}_{pc}.json")
            recs = d["records"]
            routes = [r for r in S.ROUTE_ORDER if r in d["routes"]]
            ep = {}
            for r in recs:
                if r["kind"] != "endpoint":
                    continue
                if r["f_status_native"] != 2:
                    raise ValueError(f"Non-optimal endpoint in {case}/{pc}/{r['route']}")
                ep[(r["route"], r["contract"], r["block"], r["endpoint"], r["direction"])] = r
            entry = {"routes": routes, "construction": {}, "extraction": {}, "ratio": {},
                     "native_solve": {}, "objective_max_rel_disagreement": 0.0}
            entry["construction_max_rep"] = {}
            for route in routes:
                cons = [r for r in recs if r["kind"] == "construction" and r["route"] == route]
                mx = max(cons, key=lambda r: r["wall_s"])
                rest = [r for r in cons if r is not mx]
                entry["construction_max_rep"][route] = {
                    "rep": mx["rep"], "build_position": mx["build_position"],
                    "wall_s": round(mx["wall_s"], 4),
                    "timed_components_s": round(mx["components_total_s"], 4),
                    "components": {k: round(mx[k], 4) for k in ("interface_objects_s", "rows_s", "native_flush_s")},
                    "wall_minus_components_s": round(mx["wall_s"] - mx["components_total_s"], 4),
                    "other_reps_median_wall_s": round(st.median(r["wall_s"] for r in rest), 4),
                    "other_reps_median_wall_minus_components_s": round(
                        st.median(r["wall_s"] - r["components_total_s"] for r in rest), 4),
                }
                entry["construction"][route] = cell(
                    r["wall_s"] for r in recs if r["kind"] == "construction" and r["route"] == route)
                entry["extraction"][route] = cell(
                    r["retrieval_s"] for r in recs if r["kind"] == "extraction_only" and r["route"] == route)
                entry["native_solve"][route] = cell(
                    v["solver_runtime_s"] for k, v in ep.items() if k[0] == route)
            base_keys = [k for k in ep if k[0] == "G"]
            for route in routes:
                if route == "G":
                    continue
                ratios = []
                for k in base_keys:
                    other = ep[(route,) + k[1:]]
                    ratios.append(other["solver_runtime_s"] / ep[k]["solver_runtime_s"])
                    a, b = other["f_objective"], ep[k]["f_objective"]
                    rel = abs(a - b) / max(1.0, abs(b))
                    entry["objective_max_rel_disagreement"] = max(
                        entry["objective_max_rel_disagreement"], rel)
                entry["ratio"][route] = {"values": ratios, **cell(ratios),
                                         "q1": float(np.percentile(ratios, 25)),
                                         "q3": float(np.percentile(ratios, 75))}
            data[f"{case}/{pc}"] = entry
    return data


# ----------------------------------------------------------------- data: Fig 3B

ARMS = [("strata", "cache"), ("cobra", "union"), ("cobra", "cache"), ("native", "artifact_members")]
ARM_LABEL = {("strata", "cache"): "STRATA cache", ("cobra", "union"): "COBRApy union",
             ("cobra", "cache"): "COBRApy cache", ("native", "artifact_members"): "Native Gurobi files"}
ARM_COLOR = {("strata", "cache"): S.STRATA, ("cobra", "union"): S.PYTHON,
             ("cobra", "cache"): S.PYTHON, ("native", "artifact_members"): S.NATIVE}
COMPONENT_NAMES = ["Construction", "Setup (inputs + union coordinates)", "Condition switching + updates",
                   "Native solve", "Remainder"]


def load_decomposition(panel_a: dict) -> dict:
    rows = list(csv.DictReader(track(CONFIRM / "analysis/trial_metrics.csv").open()))
    out = {}
    for arm in ARMS:
        per_block = {name: [] for name in COMPONENT_NAMES[:-1]}
        detail = {k: [] for k in ["common_input_setup", "input_checks", "extraction_audit",
                                  "first_use_enclosing", "process_outside_job"]}
        for block in range(5):
            row = next(r for r in rows if (r["framework"], r["strategy"]) == arm and int(r["block"]) == block)
            raw = load_json(CONFIRM / f"{arm[0]}__{arm[1]}__b{block}.json")
            f = {k: float(v) for k, v in row.items() if k not in ("framework", "strategy", "block")}
            construction = f["construction_or_reload_seconds"]
            if arm[0] == "native":
                construction += f["artifact_preparation_subprocess_seconds"]
            # Setup = setup_seconds, minus the union problem build that setup_seconds
            # contains for the union arm (its construction is counted above and its
            # input check in the remainder), so no second is counted twice.
            setup = f["setup_seconds"]
            if arm == ("cobra", "union"):
                if abs(raw["union_construction_seconds"] - f["construction_or_reload_seconds"]) > 1e-9:
                    raise ValueError("Union construction differs between CSV and raw record")
                setup -= raw["union_build_seconds"]
                detail.setdefault("union_coordinates_and_masks", []).append(
                    raw["union_and_masks_seconds"] + raw["union_serialization_seconds"])
            assembly = setup
            per_block["Construction"].append(construction)
            per_block["Setup (inputs + union coordinates)"].append(assembly)
            per_block["Condition switching + updates"].append(f["switch_seconds"])
            per_block["Native solve"].append(f["solve_seconds"])
            detail["common_input_setup"].append(raw["common_input_and_audit_setup_seconds"])
            detail["input_checks"].append(f["native_input_gate_seconds"])
            detail["extraction_audit"].append(f["extraction_audit_seconds"])
            detail["first_use_enclosing"].append(f["first_use_enclosing_seconds"])
            inner = f["artifact_preparation_subprocess_seconds"] + f["total_seconds"] if arm[0] == "native" else f["total_seconds"]
            detail["process_outside_job"].append(f["first_use_enclosing_seconds"] - inner)
        medians = {k: st.median(v) for k, v in per_block.items()}
        total = next(v for v in panel_a["values"] if (v["framework"], v["strategy"]) == arm)["median"]
        if abs(st.median(detail["first_use_enclosing"]) - total) > 1e-9:
            raise ValueError("Panel A total differs from trial_metrics median")
        medians["Remainder"] = total - sum(medians.values())
        if medians["Remainder"] < 0:
            raise ValueError("Negative remainder")
        out[ARM_LABEL[arm]] = {"components_median_s": medians, "panel_a_total_median_s": total,
                               "per_block_s": per_block,
                               "remainder_contents_median_s": {k: st.median(v) for k, v in detail.items()}}
    return out


# --------------------------------------------------------------------- helpers

def save(layout: S.Layout, stem: str, labels, panels, caption_facts, data):
    qa = S.audit(layout)
    OUT.mkdir(parents=True, exist_ok=True)
    paths = {}
    for ext in ("pdf", "png", "svg"):
        path = OUT / f"{stem}.{ext}"
        if ext == "pdf":
            metadata = {"Creator": "STRATA CENSUS-inspired print figure producer",
                        "CreationDate": None, "ModDate": None}
        elif ext == "svg":
            metadata = {"Creator": "STRATA CENSUS-inspired print figure producer", "Date": None}
        else:
            metadata = {"Software": "STRATA CENSUS-inspired print figure producer"}
        layout.fig.savefig(path, dpi=600 if ext == "png" else None,
                           bbox_inches=None, metadata=metadata)
        paths[ext] = {"path": recorded_name(str(path.relative_to(ROOT))) if path.is_relative_to(ROOT) else str(path), "sha256": digest(path)}
    plt.close(layout.fig)
    FIGURES[stem] = {"latex_labels": labels, "pdf": paths["pdf"]["path"],
                     "panels": panels, "caption_facts": caption_facts, "plotted_data": data,
                     "qa": qa, "output_sha256": paths["pdf"]["sha256"], "formats": paths}
    status = "ok" if qa["passed"] else "QA-FAIL"
    print(f"{stem:22s} {qa['size_mm'][1]:6.1f} mm  min {qa['minimum_font_pt']} pt  {status}")
    if not qa["passed"]:
        print(json.dumps({k: qa[k] for k in ("below_minimum", "overlapping_text_pairs", "outside_canvas",
                                             "misaligned_letter_columns", "legend_count")}, indent=1))


def model_ticks(ax, positions, rotation=0):
    ax.set_xticks(positions, [S.NAMES[c] for c in S.CASES] * (len(positions) // 3), rotation=rotation)
    ax.tick_params(axis="x", length=0)


def hbars(ax, rows, colors, labels, value_fmt="{:.2f}", hatches=None, xmax=None):
    yy = np.arange(len(rows))
    for y, c, col, h in zip(yy, rows, colors, hatches or [None] * len(rows), strict=True):
        S.range_bar(ax, y, c, col, 0.62, horizontal=True, hatch=h, face="white" if h else None)
        if value_fmt:
            ax.annotate(value_fmt.format(c["median"]), (c["max"], y), xytext=(3, 0),
                        textcoords="offset points", va="center", fontsize=S.ANNOT_PT)
    ax.set_yticks(yy, labels)
    ax.set_ylim(len(rows) - 0.45, -0.55)
    ax.set_xlim(0, xmax or max(c["max"] for c in rows) * 1.28)
    ax.tick_params(axis="y", length=0)
    S.clean(ax, "x")


# ---------------------------------------------------------------- Fig 1

def fig1_architecture():
    L = S.Layout(75)
    a = L.axes(4, 8, 163, 34)
    S.blank(a)
    L.panel(a, "A", "From biological model to solver", 1.5)
    layers = [
        ("Biological specification", "Reactions, metabolites, genes\nBounds, medium, conditions\nThermodynamic data", S.BIO),
        ("Abstract problem", "Named variables and rows\nObjective and sense\nInspectable, serializable", S.STRATA),
        ("Native execution", "Gurobi model emitted once\nSolver parameter profile\nSolve, retrieve, check", S.NATIVE),
    ]
    xs = [0.0, 0.36, 0.72]
    for x, (head, body, col) in zip(xs, layers, strict=True):
        S.box(a, x + 0.004, 0.04, 0.266, 0.86, "", color=col, fill_alpha="00" if col == S.BIO else "14")
        a.text(x + 0.135, 0.73, head, ha="center", va="center", fontsize=S.LABEL_PT, fontweight="bold")
        a.text(x + 0.135, 0.36, body, ha="center", va="center", fontsize=S.LABEL_PT, linespacing=1.4)
    for x0, word in [(0.27, "formulate"), (0.63, "emit")]:
        S.arrow(a, (x0 + 0.006, 0.47), (x0 + 0.089, 0.47))
        a.text(x0 + 0.0475, 0.56, word, ha="center", va="bottom", fontsize=S.ANNOT_PT, color=S.MUTED)
    b = L.axes(4, 51, 163, 22)
    S.blank(b)
    L.panel(b, "B", "Two execution patterns", 1.5)
    # independent endpoints
    b.text(0.0, 0.93, "Independent endpoints", fontsize=S.LABEL_PT, va="center", color=S.INK)
    S.box(b, 0.006, 0.2, 0.145, 0.44, "Declaration", color=S.STRATA)
    for i, yb in enumerate([0.5, 0.06]):
        S.box(b, 0.215, yb, 0.25, 0.32, f"Worker {i + 1}: own Gurobi,\nmin / max endpoints", color=S.NATIVE,
              fontsize=S.ANNOT_PT)
        S.arrow(b, (0.152, 0.42), (0.213, yb + 0.16))
    # dependent steps
    b.text(0.55, 0.93, "Dependent steps (retained problem)", fontsize=S.LABEL_PT, va="center", color=S.INK)
    S.box(b, 0.55, 0.3, 0.13, 0.44, "Native\nproblem", color=S.NATIVE, fontsize=S.ANNOT_PT)
    S.box(b, 0.73, 0.3, 0.10, 0.44, "Solve\nstep t", color=S.NATIVE, fontsize=S.ANNOT_PT)
    S.box(b, 0.865, 0.3, 0.12, 0.44, "Update\nbounds", color=S.STRATA, fontsize=S.ANNOT_PT)
    S.arrow(b, (0.682, 0.52), (0.728, 0.52))
    S.arrow(b, (0.832, 0.52), (0.863, 0.52))
    b.annotate("", xy=(0.78, 0.28), xytext=(0.925, 0.28),
               arrowprops=dict(arrowstyle="-|>", color=S.MUTED, lw=0.9, mutation_scale=9,
                               connectionstyle="arc3,rad=-0.35"))
    save(L, "fig1_architecture", ["fig:architecture"],
         ["A: three-layer diagram", "B: two execution patterns"],
         {"A": "Schematic. Biological specification (reactions, metabolites, genes; bounds, medium, conditions; "
               "thermodynamic data) is formulated into the abstract problem (named variables, rows, objective; "
               "inspectable row by row; serializable), which is emitted to native execution (Gurobi model, solver "
               "parameter profile, solve/retrieve/check).",
          "B": "Schematic. Left: independent endpoints — one declaration, each worker builds its own Gurobi model "
               "(spawned processes) and solves min/max endpoints. Right: dependent steps — the native problem is "
               "retained, solved at step t, bounds updated, solved again (t+1).",
          "numbers_printed": "none", "colours": "white box with dark-grey edge = biological layer (neutral), blue = STRATA "
                                               "declaration, grey = native Gurobi",
          "note": "Model-size table moved to LaTeX Table tab:models (data in manifest tables_data.models)."},
         {})


# ---------------------------------------------------------------- Fig 2

def override_construction(arch, arch_dir: Path) -> dict:
    """Replace the construction cells (panels A/B) by those of another campaign."""
    meta = {}
    for case in S.CASES:
        for pc in ("lp", "milp"):
            p = arch_dir / f"bench_{case}_{pc}.json"
            if not p.exists():
                p = arch_dir / f"bench_{case}_{pc}_construction.json"
            d = load_json(p)
            entry = arch[f"{case}/{pc}"]
            if set(entry["routes"]) - set(d["routes"]):
                raise ValueError(f"{p.name}: routes {d['routes']} lack some of {entry['routes']}")
            entry["construction_max_rep"] = {}
            for route in entry["routes"]:
                cons = [r for r in d["records"] if r["kind"] == "construction" and r["route"] == route]
                entry["construction"][route] = cell(r["wall_s"] for r in cons)
                mx = max(cons, key=lambda r: r["wall_s"])
                entry["construction_max_rep"][route] = {"rep": mx["rep"], "wall_s": round(mx["wall_s"], 4)}
            ns = {entry["construction"][r]["n"] for r in entry["routes"]}
            if len(ns) != 1:
                raise ValueError(f"{p.name}: unequal construction counts {ns}")
            meta[f"{case}/{pc}"] = {"file": recorded_name(str(p.relative_to(ROOT))), "n": ns.pop(),
                                    "gc_control": d.get("construction_gc_control"),
                                    "warmup_builds": d.get("construction_warmup_builds")}
    return meta


def fig2_construction(arch, version, provisional, problems, stem="fig2_construction", construction_meta=None):
    routes = [r for r in S.ROUTE_ORDER if all(r in arch[k]["routes"] for k in arch)]
    L = S.Layout(176)
    handles = [Line2D([], [], color=S.ROUTE_COLOR[r], marker={"P": "o", "S": "o", "G": "D", "M": "s"}[r], ls="", ms=4.3) for r in routes]
    L.legend(handles, [S.ROUTE_NAME[r] for r in routes])
    nR = len(routes)
    w = 0.8 / nR
    offs = [(i - (nR - 1) / 2) * w for i in range(nR)]
    data = {"version": version, "routes": routes}
    for col, (pc, letter, title) in enumerate([("lp", "A", "LP construction"),
                                                ("milp", "B", "TFA MILP construction")]):
        ax = L.axes(17 + col * 85, 13, 67, 40)
        L.panel(ax, letter, title, 1.5 + col * 85, column=col)
        for j, route in enumerate(routes):
            for i, case in enumerate(S.CASES):
                S.range_bar(ax, i + offs[j], arch[f"{case}/{pc}"]["construction"][route], S.ROUTE_COLOR[route], w * 0.92)
        S.clean(ax)
        model_ticks(ax, range(3))
        ax.set_xlim(-0.55, 2.55)
        lo = min(arch[f"{c}/{pc}"]["construction"][r]["min"] for c in S.CASES for r in routes)
        hi = max(arch[f"{c}/{pc}"]["construction"][r]["max"] for c in S.CASES for r in routes)
        S.log_axis(ax, "y", lo * 0.7, hi * 1.5)
        ax.set_ylabel("Construction time (s)")
        data[f"construction_{pc}"] = {f"{c}/{r}": arch[f"{c}/{pc}"]["construction"][r] for c in S.CASES for r in routes}
    # C: paired native-solve ratios
    others = [r for r in routes if r != "G"]
    ax = L.axes(17, 72, 152, 42)
    L.panel(ax, "C", "Native solve time vs Gurobi per-row", 1.5, column=0)
    rng = np.random.default_rng(0)
    nO = len(others)
    w2 = 0.78 / nO
    offs2 = [(i - (nO - 1) / 2) * w2 for i in range(nO)]
    centres = []
    ratio_data = {}
    for g, (pc, case) in enumerate([(pc, c) for pc in ("lp", "milp") for c in S.CASES]):
        x0 = g + (0.5 if pc == "milp" else 0)
        centres.append(x0)
        for j, route in enumerate(others):
            rr = arch[f"{case}/{pc}"]["ratio"][route]
            vals = np.array(rr["values"])
            x = x0 + offs2[j]
            jit = rng.uniform(-w2 * 0.32, w2 * 0.32, len(vals))
            col = S.ROUTE_COLOR[route]
            ax.scatter(x + jit, vals, s=2.2, color=col, alpha=0.35, linewidths=0, zorder=2)
            ax.add_patch(plt.Rectangle((x - w2 * 0.36, rr["q1"]), w2 * 0.72, rr["q3"] - rr["q1"],
                                       facecolor=col, edgecolor=col, linewidth=0.8, zorder=3))
            ax.plot([x - w2 * 0.36, x + w2 * 0.36], [rr["median"]] * 2, color="white", lw=1.3, zorder=4,
                    solid_capstyle="butt")
            ax.plot([x, x], [rr["min"], rr["q1"]], color=col, lw=0.8, zorder=3)
            ax.plot([x, x], [rr["q3"], rr["max"]], color=col, lw=0.8, zorder=3)
            ratio_data[f"{pc}/{case}/{route}"] = {k: rr[k] for k in ("median", "q1", "q3", "min", "max", "n")}
    ax.axhline(1, color=S.MUTED, lw=0.7, ls="--", zorder=1)
    ax.axvline(2.75, color=S.GRID, lw=0.8)
    S.clean(ax)
    ax.set_xticks(centres, [S.NAMES[c] for c in S.CASES] * 2)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.55, 6.05)
    all_r = [v for rr in ratio_data.values() for v in (rr["min"], rr["max"])]
    if min(all_r) >= 0.5 and max(all_r) <= 2.5:
        S.log_axis(ax, "y", 0.5, 2.5, ticks=[0.5, 1, 2])
        label_y = 2.25
    else:
        S.log_axis(ax, "y", min(0.25, min(all_r) * 0.9), max(4, max(all_r) * 1.1), ticks=[0.25, 0.5, 1, 2, 4])
        label_y = 3.3
    ax.set_ylabel("Ratio to Gurobi per-row")
    for x, txt in [(1, "LP"), (4.5, "TFA MILP")]:
        ax.text(x, label_y, txt, ha="center", va="center", fontsize=S.LABEL_PT, fontweight="bold")
    data["native_solve_ratio_to_G"] = ratio_data
    # D: extraction only
    ax = L.axes(17, 131, 152, 34)
    L.panel(ax, "D", "Coordinate retrieval (no solve)", 1.5, column=0)
    for g, (pc, case) in enumerate([(pc, c) for pc in ("lp", "milp") for c in S.CASES]):
        x0 = g + (0.5 if pc == "milp" else 0)
        for j, route in enumerate(routes):
            S.range_bar(ax, x0 + offs[j], arch[f"{case}/{pc}"]["extraction"][route], S.ROUTE_COLOR[route], w * 0.92)
    S.clean(ax)
    ax.set_xticks(centres, [S.NAMES[c] for c in S.CASES] * 2)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.55, 6.05)
    ax.axvline(2.75, color=S.GRID, lw=0.8)
    lo = min(arch[k]["extraction"][r]["min"] for k in arch for r in routes)
    hi = max(arch[k]["extraction"][r]["max"] for k in arch for r in routes)
    S.log_axis(ax, "y", lo * 0.7, hi * 3)
    top = ax.get_ylim()[1]
    for x, txt in [(1, "LP"), (4.5, "TFA MILP")]:
        ax.text(x, top / 1.5, txt, ha="center", va="center", fontsize=S.LABEL_PT, fontweight="bold")
    ax.set_ylabel("Retrieval time (s)")
    data["extraction"] = {f"{k}/{r}": arch[k]["extraction"][r] for k in arch for r in routes}
    data["native_solve_seconds"] = {f"{k}/{r}": arch[k]["native_solve"][r] for k in arch for r in routes}
    data["objective_max_rel_disagreement"] = {k: arch[k]["objective_max_rel_disagreement"] for k in arch}
    ratios_PS = {f"{k}": arch[k]["construction"]["P"]["median"] / arch[k]["construction"]["S"]["median"] for k in arch}
    ratios_SG = {f"{k}": arch[k]["construction"]["S"]["median"] / arch[k]["construction"]["G"]["median"] for k in arch}
    n_cons = sorted({arch[k]["construction"][r]["n"] for k in arch for r in routes})
    facts = {
        "status": ("PROVISIONAL: rendered from the first benchmark run (routes optlang, STRATA, Gurobi per-row only; "
                   "no Gurobi matrix API). Re-render after the solve-and-extraction benchmark completes: "
                   "python scripts/strata/figures/_lib/benchmark_figures.py") if provisional else
                  f"FINAL: rendered from arch_iso_{version}.",
        "data_source": f"results/strata/arch_iso_{version}/bench_<model>_<lp|milp>.json",
        "v2_incomplete_reasons": problems if provisional else [],
        "A_B": "Complete in-process construction wall time of the same exported LP (A) or full TFA MILP (B) "
               "problem through each route (record kind 'construction', field wall_s). Point = median, interval = "
               f"observed min-max over n={'/'.join(map(str, n_cons))} repetitions per route and model. Log y axis, seconds. Models on x.",
        "C": "Per-cell paired ratio of Gurobi's own reported Runtime (field solver_runtime_s) for the route over "
             "Gurobi per-row on the identical endpoint cell (same contract, block, target reaction, direction). "
             "n=96 paired cells per route, model and problem class (48 E0 endpoint + 48 E1 audited-primal cells). "
             "Box (route colour) = interquartile range, white line = median, whiskers = observed min-max, dots = "
             "individual cells (jittered). Dashed line at 1 = parity. Log y axis 0.5-2.5 with ticks 0.5/1/2 (all "
             "cells lie inside; a ratio axis with decade ticks would label only 1).",
        "D": "Extraction-only time: retrieving the full coordinate vector (and LP duals) from an already solved "
             "native model without re-solving (record kind 'extraction_only', field retrieval_s; "
             "solver_runtime_unchanged asserted true). Point = median, interval = observed min-max over n=5. "
             "Log y axis, seconds.",
        "numbers_printed": "none (only axis ticks)",
        "construction_whisker_maxima": {k: arch[k]["construction_max_rep"] for k in arch},
        "construction_whisker_note": (
            "The long upper STRATA whiskers in A/B are the first repetition (rep 0) in every model and class. In that "
            "repetition the timed construction components (interface objects + rows + native flush) are close to the "
            "other repetitions, and the excess is wall time outside those components (wall_minus_components_s, "
            "0.71-0.77 s in v1 and 0.55-0.62 s in v2, versus <0.02 s in later repetitions): "
            "one-time first-build initialization in the process (lazy imports / first use of the emission code), not "
            "construction work. Medians are unaffected. In v1 the optlang route's rep 0 shows the same kind of "
            "excess (0.36-0.45 s outside its components); the direct Gurobi maxima are ordinary timed construction "
            "(wall = components). Per-case, per-route values in construction_whisker_maxima."),
        "construction_median_s": {k: {r: fmt(arch[k]["construction"][r]["median"], 4) for r in routes} for k in arch},
        "construction_ratio_optlang_over_STRATA": {k: round(v, 2) for k, v in ratios_PS.items()},
        "construction_ratio_STRATA_over_Gurobi_per_row": {k: round(v, 2) for k, v in ratios_SG.items()},
        "native_solve_ratio_median": {k: round(v["median"], 3) for k, v in ratio_data.items()},
        "native_solve_ratio_range": {k: [round(v["min"], 3), round(v["max"], 3)] for k, v in ratio_data.items()},
        "extraction_median_s": {k: {r: fmt(arch[k]["extraction"][r]["median"], 3) for r in routes} for k in arch},
        "endpoint_objective_max_relative_disagreement_vs_G": {k: arch[k]["objective_max_rel_disagreement"] for k in arch},
        "all_endpoint_cells_native_optimal": True,
    }
    if construction_meta:
        facts["status"] = (f"Panels A/B: construction records from {sorted({m['file'].rsplit('/', 1)[0] for m in construction_meta.values()})}; "
                           f"panels C/D: unchanged arch_iso_{version} solve and extraction records.")
        facts["construction_sources"] = construction_meta
        facts["construction_whisker_note"] = ("One untimed construction per route preceded the timed builds, so first-build "
                                              "initialization is outside panels A/B.")
    if "M" in routes:
        facts["construction_ratio_STRATA_over_Gurobi_matrix"] = {
            k: round(arch[k]["construction"]["S"]["median"] / arch[k]["construction"]["M"]["median"], 2) for k in arch}
    save(L, stem, ["fig:construction"],
         ["A: LP construction", "B: TFA MILP construction", "C: native solve ratio to Gurobi per-row",
          "D: extraction-only retrieval"], facts, data)


# ---------------------------------------------------------------- Fig 3

def fig3_cohort(c4, decomposition):
    panels = {p["letter"]: p for p in c4["panels"]}
    order = ARMS
    L = S.Layout(128)
    comp_key = dict(zip(COMPONENT_NAMES, ["Construction", "Setup", "Switching", "Solve", "Remainder"], strict=True))
    legend_names = ["Construction", "Setup (inputs +\nunion coordinates)", "Switching + updates", "Native solve",
                    "Remainder"]
    L.legend([S.component_patch(comp_key[n]) for n in COMPONENT_NAMES], legend_names, ncol=2, top_mm=1.0,
             x_mm=126)
    labels = [ARM_LABEL[a] for a in order]
    colors = [ARM_COLOR[a] for a in order]

    def rows(letter):
        vals = {(v["framework"], v["strategy"]): v for v in panels[letter]["values"]}
        return [vals[a] for a in order]

    geo = [(0, 14), (1, 14), (0, 70), (1, 70)]
    # A
    ax = L.axes(29, 24, 51, 33)
    L.panel(ax, "A", "First use (100 models)", 1.5, 0)
    ra = rows("A")
    hbars(ax, ra, colors, labels, "{:.2f}", xmax=125)
    ax.set_xlabel("First-use time (s)")
    # B decomposition
    ax = L.axes(114, 24, 51, 33)
    L.panel(ax, "B", "First-use components", 86.5, 1)
    for y, arm in enumerate(order):
        comp = decomposition[ARM_LABEL[arm]]["components_median_s"]
        left = 0.0
        for name in COMPONENT_NAMES:
            v = comp[name]
            S.component_barh(ax, y, v, left, comp_key[name])
            left += v
        ax.annotate(f"{left:.2f}", (left, y), xytext=(3, 0), textcoords="offset points", va="center",
                    fontsize=S.ANNOT_PT)
    ax.set_yticks(range(4), labels)
    ax.set_ylim(3.55, -0.55)
    ax.set_xlim(0, 125)
    ax.tick_params(axis="y", length=0)
    S.clean(ax, "x")
    ax.set_xlabel("First-use time (s)")
    # C
    ax = L.axes(29, 80, 51, 33)
    L.panel(ax, "C", "Later use, two cached conditions", 1.5, 0)
    hbars(ax, rows("B"), colors, labels, "{:.2f}", xmax=22.5)
    ax.set_xlabel("Time for later conditions (s)")
    # D
    ax = L.axes(114, 80, 51, 33)
    L.panel(ax, "D", "Peak resident memory", 86.5, 1)
    hbars(ax, rows("D"), colors, labels, "{:,.0f}", xmax=3000)
    ax.set_xticks([0, 1000, 2000, 3000])
    ax.set_xlabel("Worker peak resident memory (MiB)")
    dec = {k: {"components_median_s": {n: round(x, 3) for n, x in v["components_median_s"].items()},
               "panel_a_total_median_s": round(v["panel_a_total_median_s"], 3),
               "remainder_contents_median_s": {n: round(x, 3) for n, x in v["remainder_contents_median_s"].items()}}
           for k, v in decomposition.items()}
    facts = {
        "design": "100 models x 3 conditions (300 model-condition answers per job), 5 paired technical blocks per "
                  "strategy, one host. Strategies: STRATA per-model cache; COBRApy single union of all 100 models "
                  "(6,308 reactions, 3,840 metabolites; 12,616 columns x 3,840 rows as split LP) with member masks; "
                  "COBRApy per-model cache; native prepared artifacts (separate preparation process, then reload "
                  "and query). Software: cohort ran on pre-release 0.1.0a0.",
        "A": "First-use time = wall time from job start to the last answer, including construction "
             "(field first_use_enclosing_seconds; for native = preparation process + query process in one timer). "
             "Point = median, interval = observed min-max over n=5 blocks. Printed: 31.56 (STRATA cache), 45.92 "
             "(COBRApy union), 95.97 (COBRApy cache), 32.25 (native Gurobi files) s. STRATA vs COBRApy union = "
             "31.3% reduction.",
        "B": "Stacked medians (across the same n=5 blocks) of first-use components; the stack sums exactly to the "
             "panel-A median (printed totals equal panel A). Components and source fields "
             "(results/strata/cohort/confirmation/confirm/analysis/trial_metrics.csv and raw "
             "<framework>__<strategy>__b<k>.json): Construction = construction_or_reload_seconds (STRATA/COBRApy "
             "cache: build of all 100 member problems; COBRApy union: optlang construction of the union problem "
             "= raw union_construction_seconds; native: artifact_preparation_subprocess_seconds + reload "
             "construction_or_reload_seconds); Setup (inputs + union coordinates) = setup_seconds (reading "
             "the 100 member models and conditions, audit setup; for the COBRApy union additionally building the "
             "union coordinates and per-member masks, raw union_and_masks_seconds + union_serialization_seconds) "
             "MINUS raw union_build_seconds for the union arm, because setup_seconds of the union arm also contains "
             "the union problem's construction (counted under Construction) and its input check (counted in "
             "Remainder); Switching + updates = switch_seconds; Native solve = solve_seconds; Remainder = panel-A "
             "median minus the sum of the four component medians (input equality checks, extraction + audit of "
             "answers, process start/imports, cleanup; medians in remainder_contents_median_s).",
        "B_components_median_s": dec,
        "C": "Two further conditions on models already cached in the running process "
             "(resident_later_two_conditions_seconds), including updates, solves, full retrieval and checks. "
             "Point = median, interval = observed min-max, n=5. Printed: 7.17, 17.63, 7.18, 6.95 s.",
        "D": "Peak resident memory of the query worker process (Linux VmHWM, sequential_worker_process_peak_rss_mib); "
             "for native = max(preparation, query) process. Point = median, interval = min-max, n=5. "
             "Printed: 1,928, 1,182, 2,340, 1,102 MiB.",
        "units": "seconds (A-C), MiB (D)",
        "mechanism_numbers": {
            "STRATA construction vs COBRApy cache construction (s)": [round(decomposition["STRATA cache"]["components_median_s"]["Construction"], 3),
                                                                      round(decomposition["COBRApy cache"]["components_median_s"]["Construction"], 3)],
            "construction STRATA vs union (s)": [round(decomposition["STRATA cache"]["components_median_s"]["Construction"], 3),
                                                 round(decomposition["COBRApy union"]["components_median_s"]["Construction"], 3)],
            "setup (inputs + union coordinates) STRATA vs union (s)": [round(decomposition["STRATA cache"]["components_median_s"]["Setup (inputs + union coordinates)"], 3),
                                                                      round(decomposition["COBRApy union"]["components_median_s"]["Setup (inputs + union coordinates)"], 3)],
            "switching STRATA vs union (s)": [round(decomposition["STRATA cache"]["components_median_s"]["Condition switching + updates"], 3),
                                              round(decomposition["COBRApy union"]["components_median_s"]["Condition switching + updates"], 3)],
            "native solve STRATA vs union (s)": [round(decomposition["STRATA cache"]["components_median_s"]["Native solve"], 3),
                                                 round(decomposition["COBRApy union"]["components_median_s"]["Native solve"], 3)],
        },
    }
    data = {"A": rows("A"), "B_decomposition": decomposition, "C": rows("B"), "D": rows("D")}
    save(L, "fig3_cohort", ["fig:cohort"], ["A: first use", "B: first-use decomposition",
                                             "C: later use with cached models", "D: peak resident memory"], facts, data)


# ---------------------------------------------------------------- Fig 4

def fig4_extensions():
    ext = OLD.read("results/strata/benchmark/publication_panel/extensibility.json")
    L = S.Layout(116)
    L.legend([Line2D([], [], marker="o", color=S.STRATA, ls=""), Line2D([], [], marker="o", color=S.PYTHON, ls=""),
              Line2D([], [], marker="o", mfc="white", mec=S.MUTED, ls=""),
              Line2D([], [], marker="o", color=S.MUTED, ls="")],
             ["STRATA", "pyTFA", "Before", "After"])
    a = L.axes(4, 13, 163, 46)
    S.blank(a)
    L.panel(a, "A", "Composable problem declarations", 1.5)
    # Methods notation (detailed_methods: eq. supp_exclusion_cut). The index sets
    # are named J1/J0 because a second-level subscript would print below 7.5 pt.
    math_pt = 11.5  # mathtext subscripts are 0.7x: 8.05 pt
    decl = [("Flux coupling", r"$v_a - k\,v_b \leq 0$",
             "ATPS4rpp / H2Otpp; k = 0.6212"),
            ("Assignment exclusion", r"$\sum_{j \in J_1} y_j - \sum_{j \in J_0} y_j \leq |J_1| - 1$",
             "J₁ / J₀: coordinates at 1 / 0 in the excluded assignment"),
            ("Soft biomass cap", r"$v_{\mathrm{bio}} - s \leq h,\quad 0 \leq s \leq s_{\max};\quad"
                                 r"\max\ c^{\mathsf{T}}v - \lambda s$",
             "h = 0.5 z*; λ > 0")]
    for i, (name, math, what) in enumerate(decl):
        y = 0.88 - i * 0.37
        t = a.text(0.25, y, math, fontsize=math_pt, va="center_baseline")
        a.text(0.0, y, name, fontsize=S.LABEL_PT, fontweight="bold", va="center_baseline")
        a.text(0.25, y - 0.2, what, fontsize=S.ANNOT_PT, color=S.MUTED, va="center")
    b = L.axes(54, 72, 113, 32)
    L.panel(b, "B", "Objective before and after", 1.5)
    names = [("coupling", "Flux coupling"), ("integer_cut", "Assignment exclusion"), ("soft_bound", "Soft biomass cap")]
    labels, data = [], {}
    y = 0
    for key, label in names:
        for fw, col in [("STRATA", S.STRATA), ("pyTFA", S.PYTHON)]:
            r = ext["frameworks"][fw][key]
            if not r["constraint_binds"]:
                raise ValueError("Extension did not bind")
            before, after = r["objective_before"], r["objective_after"]
            b.plot([before], [y], "o", mfc="white", mec=col, ms=5, mew=1.1, zorder=3)
            if abs(before - after) > 1e-6:
                b.annotate("", xy=(after, y), xytext=(before, y),
                           arrowprops=dict(arrowstyle="-|>", color=col, lw=1.1, mutation_scale=8,
                                           shrinkA=3, shrinkB=2.5))
                b.plot([after], [y], "o", color=col, ms=5, zorder=3)
                b.annotate(f"{after:.4f}", (after, y), xytext=(-5, 0), textcoords="offset points",
                           ha="right", va="center", fontsize=S.ANNOT_PT)
            else:
                b.plot([after], [y], "o", color=col, ms=2.6, zorder=4)
                b.annotate("objective unchanged",
                           (before, y), xytext=(-7, 0), textcoords="offset points", ha="right",
                           va="center", fontsize=S.ANNOT_PT)
            labels.append(fw)
            data[f"{key}/{fw}"] = {"objective_before": before, "objective_after": after,
                                   "assignment_changed": r.get("assignment_changed")}
            y += 1
        y += 0.5
    zstar = ext["targets"]["strata_z"]
    b.set_yticks([0, 1, 2.5, 3.5, 5, 6], labels)
    for yy, (_, label) in zip([0.5, 3, 5.5], names, strict=True):
        b.text((L.fx(4) - b.get_position().x0) / b.get_position().width, yy, label,
               transform=b.get_yaxis_transform(), ha="left", va="center", fontsize=S.LABEL_PT, fontweight="bold")
    b.set_ylim(6.6, -0.6)
    b.set_xlim(0.0, 1.05)
    b.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0], ["0", "0.2", "0.4", "0.6", "0.8", "1.0"])
    b.axvline(zstar, color=S.MUTED, lw=0.7, ls="--", zorder=0)
    b.text(zstar, -0.75, f"z* = {zstar:.4f}", ha="center", va="bottom", fontsize=S.ANNOT_PT, color=S.INK)
    b.tick_params(axis="y", length=0)
    S.clean(b, "x")
    b.set_xlabel("Biomass objective (h⁻¹)")
    facts = {
        "case": "iJO1366 direction-only MILP (PUB_EC), STRATA and pyTFA, one solve before and one after each extension.",
        "A": "The three declarations in the Methods notation: flux coupling v_a - k v_b <= 0 with a = ATPS4rpp, "
             "b = H2Otpp, k = 0.6212 (one linear row); exclusion cut sum_{j in J1} y_j - sum_{j in J0} y_j <= |J1| - 1, "
             "J1/J0 = coordinates equal to 1/0 in the excluded assignment y-bar of 60 binaries (same as "
             "eq. supp_exclusion_cut, with J1 = {j: y-bar_j = 1}; written with J1/J0 so first-level subscripts stay >= 8 pt); "
             "soft biomass cap v_bio - s <= h, 0 <= s <= s_max, objective c^T v - lambda s, h = 0.5 z* (one column, "
             "one row, one objective term).",
        "B": "Dot-arrow: open circle = objective before, filled circle = after; one row per framework. The dashed "
             f"grey line marks z* = {zstar:.4f} (printed once above the panel), the shared before value. Printed after "
             "values: flux coupling 0.3484 (both frameworks), soft biomass cap 0.4933 (both). Assignment exclusion: "
             "objective unchanged (|delta| < 1e-14) and the new solution differs from the excluded assignment in 1 of "
             "60 binaries (assignment_changed = 1), in STRATA and pyTFA; the two frameworks cut different 60-binary "
             "selections from their own incumbents. Units h^-1. n = 1 solve per point (deterministic).",
        "retention_for_caption": "All three added rows were retained (3/3) after STRATA re-emitted the same "
                                 "declaration and after pyTFA re-ran convert().",
        "numbers_printed": ["z* = 0.9866", "0.3484", "0.4933", "objective unchanged",
                            "k = 0.6212", "h = 0.5 z*"],
        "moved_to_caption": "Per-extension row/column counts; 60-binary assignment scope and one changed binary per framework.",
    }
    save(L, "fig4_extensions", ["fig:extensions"], ["A: three declarations", "B: objective before/after"],
         facts, data)


# ---------------------------------------------------------------- S1

def figS1_formulations(r):
    raw = r.load("raw_ladder")
    order = [("cobra", "COBRApy LP"), ("strata_no_split", "STRATA signed LP"), ("strata_compact", "STRATA split LP"),
             ("strata_milp", "STRATA direction MILP"), ("strata_tfba", "STRATA TFA MILP")]
    records = []
    for case in S.CASES:
        for arm, label in order:
            sel = r.pick(raw, 5, case=case, arm=arm)
            vals = {tuple(x["evidence"][k] for k in ["vars", "rows", "binaries"]) for x in sel}
            if len(vals) != 1:
                raise ValueError("Dimensions vary within a formulation")
            records.append({"model": S.NAMES[case], "formulation": label,
                            **dict(zip(["columns", "rows", "binaries"], next(iter(vals)), strict=True))})
    L = S.Layout(32)
    a = L.axes(6, 2, 158, 28)
    S.blank(a)
    encs = [("Signed flux", r"$v_j \in [l_j, u_j]$", "one column per reaction"),
            ("Split flux", r"$v_j = f_j - r_j,\ \ f_j, r_j \geq 0$", "two columns per reaction"),
            ("Explicit net + split", r"$v_j,\ f_j,\ r_j;\ \ v_j = f_j - r_j$", "three columns, one linking row")]
    for i, (head, math, what) in enumerate(encs):
        x = 0.01 + i * 0.335
        S.box(a, x, 0.04, 0.31, 0.92, "", color=S.STRATA)
        a.text(x + 0.155, 0.8, head, ha="center", va="center", fontsize=S.LABEL_PT, fontweight="bold")
        a.text(x + 0.155, 0.5, math, ha="center", va="center", fontsize=11.5)  # first-level subscripts 8.05 pt
        a.text(x + 0.155, 0.2, what, ha="center", va="center", fontsize=S.ANNOT_PT, color=S.MUTED)
    facts = {"content": "Diagram only: the three continuous flux encodings (signed; split f-r; explicit net + split "
                        "with linking row). No data plotted. The former in-figure note (optional direction binaries y_j with "
                        "f_j <= U y_j, r_j <= U(1 - y_j) are separate declarations; full TFA adds concentration, energy "
                        "and Gibbs rows) was removed and belongs in the caption.",
             "numbers_printed": "none",
             "table_moved": "Dimension ladder moved to LaTeX tab:supp_formulations; rows in manifest "
                            "tables_data.supp_formulations (columns/rows/binaries per model and formulation; "
                            "identical across 5 repetitions). Note from the reviewed producer: STRATA LP omits 17 "
                            "empty yeast balance rows; direction-only ladder retains unused concentration columns."}
    save(L, "figS1_formulations", ["fig:supp_formulations"], ["single diagram"], facts, {})
    return records


# ---------------------------------------------------------------- S2

SCREEN_ORDER = [("strata", "cache"), ("strata", "union"), ("strata", "reconstruct"),
                ("cobra", "cache"), ("cobra", "union"), ("cobra", "reconstruct"),
                ("native", "artifact_members"), ("native", "artifact_union")]
SCREEN_LABEL = {("strata", "cache"): "STRATA cache", ("strata", "union"): "STRATA union",
                ("strata", "reconstruct"): "STRATA rebuild", ("cobra", "cache"): "COBRApy cache",
                ("cobra", "union"): "COBRApy union", ("cobra", "reconstruct"): "COBRApy rebuild",
                ("native", "artifact_members"): "Native files, per model", ("native", "artifact_union"): "Native files, union"}
FW_COLOR = {"strata": S.STRATA, "cobra": S.PYTHON, "native": S.NATIVE}


def figS2_screen(c3):
    L = S.Layout(150)
    L.legend([Patch(facecolor=S.STRATA), Patch(facecolor=S.PYTHON), Patch(facecolor=S.NATIVE),
              Patch(facecolor="white", edgecolor=S.NATIVE, hatch="/////")],
             ["STRATA", "COBRApy", "Native Gurobi files: job", "Native Gurobi files: preparation"])
    data, printed = {}, {}
    for ci, (cohort, n) in enumerate([("baseline25", 25), ("full100", 100)]):
        arms = {(a["framework"], a["strategy"]): a for a in c3["cohorts"][cohort]["all_timing_arms"]}
        missing = [a for a in SCREEN_ORDER if a not in arms]
        if missing:
            raise ValueError(f"Screen strategies absent: {missing}")
        for ri, (metric, letter_off, title) in enumerate([
                ("first_use_derived_seconds", 0, f"First use, {n} models"),
                ("resident_later_two_conditions_seconds", 2, f"Later use, {n} models")]):
            ax = L.axes(36 + ci * 85, 12 + ri * 70, 46, 52)
            letter = "ABCD"[ri * 2 + ci]
            L.panel(ax, letter, title, 1.5 + ci * 85, ci)
            cells = [arms[a]["metrics"][metric] for a in SCREEN_ORDER]
            xmax = max(c["max"] for c in cells) * 1.32
            for y, (arm, c) in enumerate(zip(SCREEN_ORDER, cells, strict=True)):
                col = FW_COLOR[arm[0]]
                if arm[0] == "native" and metric == "first_use_derived_seconds":
                    job = arms[arm]["metrics"]["total_seconds"]["median"]
                    ax.barh(y, job, height=0.62, color=col)
                    ax.barh(y, c["median"] - job, left=job, height=0.62, color="white", edgecolor=col,
                            hatch="/////", linewidth=0.6)
                    ax.errorbar(c["median"], y, xerr=[[c["median"] - c["min"]], [c["max"] - c["median"]]],
                                fmt="none", ecolor=S.INK, elinewidth=0.7, capsize=1.6, capthick=0.7)
                else:
                    S.range_bar(ax, y, c, col, 0.62, horizontal=True)
                ax.annotate(f"{c['median']:.1f}", (c["max"], y), xytext=(3, 0), textcoords="offset points",
                            va="center", fontsize=S.ANNOT_PT)
                printed[f"{cohort}/{metric}/{SCREEN_LABEL[arm]}"] = round(c["median"], 1)
            ax.set_yticks(range(8), [SCREEN_LABEL[a] for a in SCREEN_ORDER])
            ax.set_ylim(7.55, -0.55)
            ax.set_xlim(0, xmax)
            ax.tick_params(axis="y", length=0)
            S.clean(ax, "x")
            ax.set_xlabel("Median time (s)")
            data[f"{cohort}/{metric}"] = {SCREEN_LABEL[a]: c for a, c in zip(SCREEN_ORDER, cells, strict=True)}
            if metric == "first_use_derived_seconds":
                data[f"{cohort}/native_job_total_seconds"] = {
                    SCREEN_LABEL[a]: arms[a]["metrics"]["total_seconds"] for a in SCREEN_ORDER if a[0] == "native"}
    facts = {
        "design": "Strategy screen preceding the confirmation (Fig 3): cohorts of 25 and 100 models, 3 conditions, "
                  "n=3 technical blocks per strategy, one host; all 48 trials passed answer parity. Cohort size and "
                  "composition change together (not a scaling law). Pre-release 0.1.0a0.",
        "strategies_shown": [SCREEN_LABEL[a] for a in SCREEN_ORDER],
        "strategies_absent": "none - all eight screened strategies have data (STRATA cache/union/rebuild, COBRApy "
                             "cache/union/rebuild, native per-model artifacts, native union artifact).",
        "naming": "'rebuild' = strategy key 'reconstruct' (problem rebuilt for every condition); 'union' = one "
                  "exact union problem with member masks; 'cache' = one cached problem per model.",
        "A_B": "First use = derived paired sum: for STRATA/COBRApy the job timer (total_seconds); for native "
               "strategies artifact preparation + prepared-artifact job (first_use_derived_seconds), drawn as solid "
               "(median prepared job, total_seconds) + hatched (rest of first-use median = preparation). Not an "
               "enclosing wall timer (differs from Fig 3A). Non-native points / native stack endpoint = median, interval = observed min-max of the first-use "
               "total, n=3.",
        "C_D": "Later use = two further conditions on cached/resident problems "
               "(resident_later_two_conditions_seconds). Point = median, interval = min-max, n=3.",
        "numbers_printed_median_s": printed,
        "units": "seconds",
    }
    save(L, "figS2_screen", ["fig:supp_screen"], ["A: first use 25", "B: first use 100", "C: later use 25",
                                                   "D: later use 100"], facts, data)


# ---------------------------------------------------------------- S3

PHASES = ["Startup/setup", "Construction", "Solve", "Extract + check", "Unclassified"]


def figS3_first_answer(r):
    cells = r.FIGURES["first_checked_answer"]["cells"]
    raw = r.load("raw_ladder")
    L = S.Layout(80)
    pc = {"Startup/setup": "Setup", "Construction": "Construction", "Solve": "Solve",
          "Extract + check": "Extract + check", "Unclassified": "Remainder"}
    L.legend([S.component_patch(pc[p]) for p in PHASES], PHASES)
    labels = []
    data = {"LP": {}, "TFA": {}}
    ax = L.axes(33, 12, 48, 52)
    L.panel(ax, "A", "First LP answer, complete process", 1.5, 0)
    y = 0
    for case in S.CASES:
        for arm, fw in [("cobra", "COBRApy"), ("strata_compact", "STRATA")]:
            sel = r.pick(raw, 5, arm=arm, case=case)
            series, totals = [], []
            for row in sel:
                p = row["phases"]
                construction = (p["load_formulate_translate_combined"] if arm == "cobra" else
                                sum(p.get(k, 0) for k in ["load", "prepare", "formulate", "translate"]))
                series.append([p["startup"], construction, p["solve"], p["extract_check"]])
                totals.append(row["total_process_s"])
            if abs(st.median(totals) - cells[f"LP/{case}/{arm}"]["median"]) > 1e-12:
                raise ValueError("LP median differs from reviewed cell")
            med = [st.median(col) for col in zip(*series, strict=True)]
            total = st.median(totals)
            med.append(total - sum(med))  # unclassified = median total minus phase medians
            if med[-1] < -1e-9:
                raise ValueError("Negative unclassified remainder")
            left = 0
            for p, h in zip(PHASES, med, strict=True):
                S.component_barh(ax, y, h, left, pc[p])
                left += h
            ax.annotate(f"{total:.2f}", (total, y), xytext=(3, 0), textcoords="offset points", va="center",
                        fontsize=S.ANNOT_PT)
            labels.append(f"{S.NAMES[case]} · {fw}")
            data["LP"][f"{case}/{fw}"] = {"median_phases": dict(zip(PHASES, med, strict=True)),
                                          "median_total": total, "n": len(totals)}
            y += 1
    ax.set_yticks(range(6), labels)
    ax.set_ylim(5.55, -0.55)
    ax.set_xlim(0, 7.3)
    ax.tick_params(axis="y", length=0)
    S.clean(ax, "x")
    ax.set_xlabel("Median elapsed time (s)")
    ax = L.axes(118, 12, 49, 52)
    L.panel(ax, "B", "Full TFA, construction + solve", 86.5, 1)
    labels = []
    y = 0
    for case in S.CASES:
        for fw, name in [("pytfa", "pyTFA"), ("strata", "STRATA")]:
            row = cells[f"TFA/{case}/{fw}"]
            construct, solve = [], []
            for src in row["sources"]:
                d = OLD.read(src)
                if fw == "strata":
                    d = d["arms"][{"PUB_EC": "source_etfl_alberty_matched", "PUB_SC": "source_yetfl",
                                   "PUB_HS": "source_recon3"}[case]]
                construct.append(sum(float(v) for v in d["phases"].values() if isinstance(v, (float, int))))
                solve.append(d["solve_s"])
            if abs(st.mean(construct) + st.mean(solve) - row["mean"]) > 1e-9:
                raise ValueError("TFA summary mismatch")
            total = st.median([c + s_ for c, s_ in zip(construct, solve, strict=True)])
            cs = st.median(construct)
            S.component_barh(ax, y, cs, 0, "Construction")
            S.component_barh(ax, y, total - cs, cs, "Solve")
            ax.annotate(f"{total:.1f}", (total, y), xytext=(3, 0), textcoords="offset points", va="center",
                        fontsize=S.ANNOT_PT)
            labels.append(f"{S.NAMES[case]} · {name}")
            data["TFA"][f"{case}/{name}"] = {"median_construction": cs, "median_total": total,
                                             "median_solve": st.median(solve), "n": len(construct)}
            y += 1
    ax.set_yticks(range(6), labels)
    ax.set_ylim(5.55, -0.55)
    ax.set_xlim(0, 265)
    ax.tick_params(axis="y", length=0)
    S.clean(ax, "x")
    ax.set_xlabel("Median construction + solve (s)")
    facts = {
        "A": "First checked LP answer in a fresh process, COBRApy vs STRATA (split LP), per model. Segments = medians "
             "over n=5 repeats of startup/setup, construction (COBRApy: load+formulate+translate combined; STRATA: "
             "load+prepare+formulate+translate), solve, extract + check; Unclassified = median total minus the sum of "
             "those four medians, so each bar length = median complete process time (printed). No whiskers.",
        "A_printed_median_totals_s": {k: round(v["median_total"], 2) for k, v in data["LP"].items()},
        "B": "Independently prepared full TFA pipelines (pyTFA vs STRATA): bar = median over repeats of "
             "(construction phase sum + solve); dark segment = median construction, light segment = the rest of the "
             "median total (solve). Diagnostic only: Gibbs coverage differs between pipelines and yeast objectives "
             "disagree. Not a complete process timer.",
        "B_printed_median_totals_s": {k: round(v["median_total"], 1) for k, v in data["TFA"].items()},
        "B_n": {k: v["n"] for k, v in data["TFA"].items()},
        "units": "seconds", "change_from_reviewed": "reviewed producer plotted means; medians now (same raw records).",
    }
    save(L, "figS3_first_answer", ["fig:supp_first_answer"], ["A: LP first answer", "B: TFA first answer"], facts, data)


# ---------------------------------------------------------------- S4

def figS4_next_answer(r):
    cells = r.FIGURES["next_checked_answer"]["cells"]
    L = S.Layout(80)
    L.legend([Line2D([], [], marker="o", color=S.MUTED, ls=""),
              Line2D([], [], marker="s", mfc="white", mec=S.MUTED, color=S.MUTED, ls=""),
              Patch(facecolor=S.PYTHON), Patch(facecolor=S.STRATA)],
             ["Persistent", "Rebuild", "COBRApy", "STRATA"])
    for ci, (kind, letter, title) in enumerate([("bound", "A", "One bound change"),
                                                ("objective", "B", "One objective replacement")]):
        ax = L.axes(33 + ci * 85, 12, 48, 52)
        L.panel(ax, letter, title, 1.5 + ci * 85, ci)
        labels = []
        for i, case in enumerate(S.CASES):
            for j, fw in enumerate(["cobra", "strata_compact"]):
                y = 2 * i + j
                labels.append(f"{S.NAMES[case]} · {'COBRApy' if fw == 'cobra' else 'STRATA'}")
                if kind == "bound" and case == "PUB_HS":
                    ax.text(0.012, y, "not available", va="center", fontsize=S.ANNOT_PT, color=S.MUTED)
                    continue
                rc = [cells[f"{kind}/{case}/{fw}/{route}"] for route in ["persistent", "rebuild"]]
                col = S.PYTHON if fw == "cobra" else S.STRATA
                ax.plot([c["median"] for c in rc], [y, y], color=col, lw=1)
                for k, c in enumerate(rc):
                    ax.errorbar(c["median"], y, xerr=[[c["median"] - c["min"]], [c["max"] - c["median"]]],
                                fmt="o" if k == 0 else "s", mfc=col if k == 0 else "white", mec=col, color=col,
                                ms=4.5, capsize=1.6, elinewidth=0.7)
        ax.set_yticks(range(6), labels)
        ax.set_ylim(5.6, -0.6)
        ax.tick_params(axis="y", length=0)
        S.clean(ax, "x")
        S.log_axis(ax, "x", 0.01, 15)
        ax.set_xlabel("Complete operation time (s)")
    facts = {
        "panels": "A: one bound change; B: one objective replacement, after an independently solved base LP. "
                  "Circle = change in place on the existing problem; open square = rebuild the problem. Point = "
                  "median, whisker = observed min-max over n=5 repeats. Complete operation = change or "
                  "reconstruction + re-optimisation + recorded check. Log x axis, seconds.",
        "absent": "Recon3D bound change: not available (no intervention met the pre-specified source rule).",
        "numbers_printed": "none",
        "medians_s": {k: round(v["median"], 4) for k, v in cells.items()},
        "reviewed_caption": r.FIGURES["next_checked_answer"]["caption"],
    }
    save(L, "figS4_next_answer", ["fig:supp_next_answer"], ["A: bound change", "B: objective change"], facts, cells)


# ---------------------------------------------------------------- S5

def figS5_variability(r):
    cells = r.FIGURES["variability"]["cells"]
    raw = r.load("raw_variability")
    L = S.Layout(176)
    L.legend([Line2D([], [], color=S.PYTHON, marker="o", ls=""), Line2D([], [], color=S.STRATA, marker="o", ls=""), Line2D([], [], color=S.NATIVE, marker="D", ls="")],
             ["optlang (COBRApy/pyTFA)", "STRATA", "Native Gurobi file read"])
    specs = [("A", "LP, all reactions", "LP", None), ("B", "Directionality MILP, loose policy", "MILP_direction", "loose"),
             ("C", "Directionality MILP, strict policy", "MILP_direction", "strict")]
    axes = []
    for k in range(6):
        ri, ci = divmod(k, 2)
        axes.append(L.axes(17 + ci * 85, 13 + ri * 56, 66, 37))
    data = {"workflow": {}, "exported_problem": {}}
    for ax, (letter, title, prefix, pol) in zip(axes, specs, strict=False):
        L.panel(ax, letter, title, 1.5 + (axes.index(ax) % 2) * 85, axes.index(ax) % 2)
        cs = []
        for j, fw in enumerate(["cobra" if pol is None else "pytfa", "strata"]):
            cc = [cells[f"{prefix}/{case}/{fw}" + (f"/{pol}" if pol else "")] for case in S.CASES]
            for i, c in enumerate(cc):
                S.range_bar(ax, i + (j - 0.5) * 0.34, c, S.PYTHON if j == 0 else S.STRATA, 0.3)
                data["workflow"][f"{prefix}/{S.CASES[i]}/{fw}" + (f"/{pol}" if pol else "")] = c
            cs += cc
        S.clean(ax)
        model_ticks(ax, range(3))
        S.log_axis(ax, "y", min(c["min"] for c in cs) * 0.7, max(c["max"] for c in cs) * 1.5)
        ax.set_ylabel("Workflow time (s)")
    for k, (letter, level, source, title) in enumerate([("D", "lp", "strata", "Exported signed LP"),
                                                        ("E", "milp", "strata", "Exported STRATA TFA"),
                                                        ("F", "milp", "pytfa", "Exported pyTFA TFA")]):
        ax = axes[3 + k]
        L.panel(ax, letter, title, 1.5 + ((3 + k) % 2) * 85, (3 + k) % 2)
        cs = []
        for j, fw in enumerate(["optlang", "native"]):
            for i, case in enumerate(S.CASES):
                sel = r.pick(raw, 2, case=case, framework=fw, level=level, problem_source=source, variable="flux",
                             workers=1, policy="strict")
                c = OLD.summary(d["build_seconds"] + d["analysis_seconds"] for d in sel)
                S.range_bar(ax, i + (j - 0.5) * 0.34, c, S.PYTHON if j == 0 else S.NATIVE, 0.3)
                data["exported_problem"][f"{level}/{source}/{case}/{fw}"] = c
                cs.append(c)
        S.clean(ax)
        model_ticks(ax, range(3))
        S.log_axis(ax, "y", min(c["min"] for c in cs) * 0.7, max(c["max"] for c in cs) * 1.5)
        ax.set_ylabel("Read + endpoints (s)")
    facts = {
        "A": "Full LP flux variability (all reactions), COBRApy vs STRATA signed LP, one worker, preprocessing OFF. "
             "Point = median, interval = observed min-max, n=3 repeats.",
        "B_C": "Direction-only MILP variability over 100 reactions (200 endpoints), pyTFA vs STRATA, loose (B) and "
               "strict (C) solver policy; no Gibbs constraints. n=2 repeats per point, point = median, interval = "
               "min-max.",
        "D_F": "Earlier exported-problem experiment: the same exported problem read and driven through optlang "
               "(orange) or direct gurobipy (grey); timed = reading/wrapping + endpoint solves; problem formulation "
               "is outside the timer. D signed LP (from STRATA, 400 intervals), E STRATA full TFA, F pyTFA full TFA "
               "(60 intervals per MILP). Split by model: n=2 technical records per point, whisker = min-max.",
        "units": "seconds, log y axes", "numbers_printed": "none",
        "reviewed_caption": r.FIGURES["variability"]["caption"],
    }
    save(L, "figS5_variability", ["fig:supp_variability"], [f"{x}" for x in "ABCDEF"], facts, data)


# ---------------------------------------------------------------- S6

def figS6_parallel(r):
    cells = r.FIGURES["parallel_variability"]["cells"]
    workers = [1, 2, 4, 8, 16]
    L = S.Layout(124)
    blank_h = Line2D([], [], alpha=0)
    handles = [Line2D([], [], color=S.MODEL[c], lw=1.6) for c in S.CASES] + [
        Line2D([], [], color=S.INK, lw=1.2), Line2D([], [], color=S.INK, ls="--", marker="s", ms=3.5),
        Line2D([], [], color=S.INK, ls="", marker="o", ms=4),
        Line2D([], [], color=S.INK, ls="", marker="o", mfc="white", ms=4)]
    names = [S.NAMES[c] for c in S.CASES] + ["STRATA", "COBRApy", "Preprocessing on (default)", "Preprocessing off"]
    # column-major fill: row 1 = models, row 2 = black style/marker entries
    order = [0, 3, 1, 4, 2, 5, None, 6]
    L.legend([handles[i] if i is not None else blank_h for i in order],
             [names[i] if i is not None else "" for i in order], ncol=4)
    a = L.axes(17, 18, 66, 40)
    b = L.axes(102, 18, 65, 40)
    c = L.axes(17, 76, 150, 36)
    L.panel(a, "A", "LP variability, preprocessing off", 1.5, 0)
    L.panel(b, "B", "TFA MILP speedup within STRATA", 86.5, 1)
    L.panel(c, "C", "iJO1366 LP: STRATA preprocessing", 1.5, 0)
    data = {}
    for case in S.CASES:
        for fw in ["cobra", "strata"]:
            vals = [cells[f"LP/{case}/{fw}/w{w}"]["median"] for w in workers]
            if fw == "cobra":
                a.plot(workers, vals, color=S.MODEL[case], ls="--", marker="s", ms=3.5)
            else:
                a.plot(workers, vals, color=S.MODEL[case], marker="o", mfc="white", ms=3.5)
            data[f"LP/{case}/{fw}"] = vals
        times = [cells[f"TFA/{case}/w{w}"]["median"] for w in workers]
        b.plot(workers, [times[0] / v for v in times], color=S.MODEL[case], marker="o", mfc="white", ms=3.5)
        data[f"TFA_speedup/{case}"] = [times[0] / v for v in times]
    b.plot(workers, workers, ":", color=S.MUTED, lw=0.9)
    b.text(9.5, 12.5, "ideal", color=S.MUTED, fontsize=S.ANNOT_PT, ha="right")
    on = [cells[f"LP_preprocessing/True/w{w}"]["median"] for w in workers]
    off = [cells[f"LP_preprocessing/False/w{w}"]["median"] for w in workers]
    cob = [cells[f"LP/PUB_EC/cobra/w{w}"]["median"] for w in workers]
    g = S.MODEL["PUB_EC"]
    c.plot(workers, on, color=g, marker="o", ms=3.5)
    c.plot(workers, off, color=g, marker="o", mfc="white", ms=3.5)
    c.plot(workers, cob, color=g, ls="--", marker="s", ms=3.5)
    c.annotate(f"{on[-1]:.2f}", (16, on[-1]), xytext=(5, 0), textcoords="offset points", va="center",
               fontsize=S.ANNOT_PT, color=S.INK)
    hi_v, lo_v = (cob[-1], off[-1]) if cob[-1] >= off[-1] else (off[-1], cob[-1])
    c.annotate(f"{hi_v:.2f}", (16, hi_v), xytext=(5, 4), textcoords="offset points", va="center",
               fontsize=S.ANNOT_PT, color=S.INK)
    c.annotate(f"{lo_v:.2f}", (16, lo_v), xytext=(5, -5), textcoords="offset points", va="center",
               fontsize=S.ANNOT_PT, color=S.INK)
    data["LP_preprocessing_on_default"] = on
    data["LP_preprocessing_off"] = off
    data["LP_PUB_EC_cobra"] = cob
    for ax in (a, b, c):
        ax.set_xscale("log", base=2)
        ax.set_xticks(workers, [str(w) for w in workers])
        ax.minorticks_off()
        ax.set_xlabel("Workers")
        S.clean(ax)
    c.set_xlim(0.85, 19.5)
    S.log_axis(a, "y", min(min(v) for k, v in data.items() if k.startswith("LP/")) * 0.8,
               max(max(v) for k, v in data.items() if k.startswith("LP/")) * 1.3)
    a.set_ylabel("Median time (s)")
    b.set_ylabel("Speedup vs 1 worker")
    S.log_axis(b, "y", 0.85, 19, ticks=[1, 2, 4, 8, 16])
    c.set_ylabel("Median time (s)")
    c.set_ylim(0, 17)
    facts = {
        "A": "Full LP flux variability, all reactions, preprocessing disabled in STRATA (COBRApy has no such step), "
             "1-16 workers. Colour = model (iJO1366 green, Yeast8.3.4 pink, Recon3D light blue); line style = framework "
             "(solid STRATA, dashed with squares COBRApy); open circle = preprocessing off. Points = median of n=2 repeats. Log y, seconds.",
        "B": "STRATA full TFA MILP variability: speedup relative to its own one-worker median (strict policy, FVA "
             "preprocessing off - the selected records have fva_preprocessing=False, hence open circles); log-log axes, "
             "dotted line = ideal (speedup = workers). Not a cross-framework comparison. n=2 repeats per point.",
        "C": "iJO1366 LP variability (green, the model colour) in STRATA with FVA preprocessing on (the default, "
             "variable_variability_analysis(use_fva_preprocessing=True); solid, filled circles) and off (solid, open "
             "circles; same cells as the STRATA iJO1366 line in A), plus COBRApy (dashed, squares; same cells as A). Medians of n=2. Printed at 16 workers: "
             f"STRATA default {on[-1]:.2f} s, STRATA preprocessing off {off[-1]:.2f} s, COBRApy {cob[-1]:.2f} s.",
        "numbers_printed": [f"{on[-1]:.2f}", f"{off[-1]:.2f}", f"{cob[-1]:.2f}"],
        "values_s": {"preprocessing_on_default": [round(v, 3) for v in on], "preprocessing_off": [round(v, 3) for v in off],
                     "cobra_PUB_EC": [round(v, 3) for v in cob], "workers": workers},
        "reviewed_caption": r.FIGURES["parallel_variability"]["caption"],
    }
    save(L, "figS6_parallel", ["fig:supp_parallel"], ["A: LP scaling", "B: TFA speedup", "C: preprocessing"], facts, data)


# ---------------------------------------------------------------- S7

def figS7_sequential(r):
    saved = r.FIGURES["sequential_solving"]
    cells = saved["cells"]
    raw = r.load("raw_dynamic")
    L = S.Layout(122)
    L.legend([Line2D([], [], color=S.STRATA, marker="s", mfc="white", ls=""), Line2D([], [], color=S.STRATA, marker="o", ls=""),
              Line2D([], [], color=S.PYTHON, ls="--", marker="s", mfc="white", ms=3.5),
              Line2D([], [], color=S.STRATA, marker="o", mfc="white", ms=3.5)],
             ["Rebuild", "Persistent", "COBRApy", "STRATA"])
    a = L.axes(17, 13, 150, 40)
    L.panel(a, "A", "STRATA: rebuild versus persistent", 1.5, 0)
    pairs = [("LP", "strata_rebuild", "strata_persistent"), ("Directionality MILP", "strata_nothermo_rebuild", "strata_nothermo"),
             ("Full TFA", "strata_thermo_rebuild", "strata_thermo")]
    labels, data = [], {}
    for i, case in enumerate(S.CASES[:2]):
        for k, (name, rb, ps) in enumerate(pairs):
            x = i * 3 + k
            labels.append(f"{S.NAMES[case]}\n{name}")
            S.range_bar(a, x - 0.17, cells[f"{case}/{rb}"], S.STRATA, 0.3, hatch="/////", face="white")
            S.range_bar(a, x + 0.17, cells[f"{case}/{ps}"], S.STRATA, 0.3)
            data[f"{case}/{name}"] = {"rebuild": cells[f"{case}/{rb}"], "retain": cells[f"{case}/{ps}"]}
    a.set_xticks(range(6), labels)
    a.tick_params(axis="x", length=0)
    S.clean(a)
    S.log_axis(a, "y", 0.5, 12000)
    a.set_ylabel("Recorded time (s)")
    for i, case in enumerate(S.CASES[:2]):
        ax = L.axes(17 + i * 85, 78, 66, 32)
        L.panel(ax, "BC"[i], f"{S.NAMES[case]}: LP biomass trajectory", 1.5 + i * 85, i)
        for fw, arm, ls, marker, offset in [("cobra", "cobra", "--", "s", 0), ("strata", "strata_persistent", "-", "o", 4)]:
            tr = np.asarray(r.pick(raw, 3, case=case, arm=arm)[0]["trajectory"])
            every = max(1, len(tr) // 9)
            ax.plot(tr[:, 0], tr[:, 1], color=S.PYTHON if fw == "cobra" else S.STRATA, ls=ls, marker=marker,
                    mfc="white", ms=3.5, markevery=(offset, every))
            data[f"trajectory/{case}/{fw}"] = {"points": len(tr), "final": tr[-1].tolist()}
        S.clean(ax)
        ax.set_xlabel("Time (h)")
        ax.set_ylabel("Biomass (gDW/L)")
    facts = {
        "A": "STRATA only: rebuilding the problem at every dynamic step (open squares) vs retaining the native problem "
             "and updating it (filled circles), for LP, direction-only MILP and full TFA, iJO1366 and Yeast8.3.4. Ordinate = "
             "recorded construction + summed timed step windows (not a whole-process timer). Point = median, interval "
             "= observed min-max, n=3 repeats. Log y, seconds.",
        "B_C": "First recorded LP biomass trajectory (gDW/L vs h) for COBRApy (dashed squares) and STRATA with a "
               "retained problem (solid circles), iJO1366 (B) and Yeast8.3.4 (C); quantitative trajectory checks "
               "over all repeats are in plotted_data/trajectory_checks. Cross-framework timings are not compared.",
        "numbers_printed": "none",
        "medians_s": {k: {"rebuild": round(v["rebuild"]["median"], 3), "retain": round(v["retain"]["median"], 3)}
                      for k, v in data.items() if "trajectory" not in k},
        "reviewed_caption": saved["caption"],
    }
    data["trajectory_checks"] = saved.get("trajectory_checks")
    save(L, "figS7_sequential", ["fig:supp_sequential"], ["A: rebuild vs retain", "B: iJO1366 trajectory",
                                                           "C: Yeast8.3.4 trajectory"], facts, data)


# ---------------------------------------------------------------- S8

def figS8_yeast(y5, y6):
    L = S.Layout(112)
    L.legend([Line2D([], [], marker="s", color=S.STRATA, mfc="white", ls="", ms=4), Line2D([], [], marker="o", color=S.STRATA, ls="", ms=4),
              Line2D([], [], marker="D", color=S.INK, ls="", ms=4)],
             ["Legacy pKa", "Corrected pKa", "Feasible at biomass 0.05 with fixed directions"])
    a = L.axes(17, 13, 66, 34)
    L.panel(a, "A", "Changed reaction-energy means", 1.5, 0)
    a.hist(y5["changed_deltas_kj"], bins=25, color=S.STRATA, edgecolor="white", linewidth=0.4)
    a.set_xlabel("Change in mean ΔᵣG′° (kJ/mol)")
    a.set_ylabel("Reactions")
    S.log_axis(a, "y", 0.7, 1500, ticks=[1, 10, 100, 1000])
    mx = max(y5["changed_deltas_kj"], key=abs)
    a.annotate(f"max {mx:.1f} kJ/mol", (mx, 1.0), xytext=(mx + 1.5, 150), textcoords="data", ha="right",
               va="bottom", fontsize=S.ANNOT_PT, arrowprops=dict(arrowstyle="-|>", color=S.MUTED, lw=0.7,
                                                                 mutation_scale=7))
    a.text(0.98, 0.95, f"{y5['changed_count']:,} of {y5['covered_count']:,} changed", transform=a.transAxes,
           ha="right", va="top", fontsize=S.ANNOT_PT)
    S.clean(a)
    b = L.axes(112, 13, 55, 34)
    L.panel(b, "B", "Selected reactions", 86.5, 1)
    ids = list(y5["diagnostic_deltas_kj"])
    vals = [y5["diagnostic_deltas_kj"][i] for i in ids]
    b.hlines(range(len(ids)), 0, vals, color=S.STRATA, lw=0.9)
    b.plot(vals, range(len(ids)), "o", color=S.STRATA, ms=4.3, zorder=3)
    for yy, v in enumerate(vals):
        b.annotate(f"{v:.2f}", (max(v, 0), yy), xytext=(3, 0), textcoords="offset points", va="center",
                   fontsize=S.ANNOT_PT)
    b.set_yticks(range(len(ids)), ids)
    b.set_ylim(len(ids) - 0.5, -0.5)
    b.axvline(0, color=S.MUTED, lw=0.6)
    b.set_xlim(-2, 9)
    b.tick_params(axis="y", length=0)
    b.set_xlabel("Change in mean ΔᵣG′° (kJ/mol)")
    S.clean(b, "x")
    c = L.axes(17, 66, 66, 34)
    L.panel(c, "C", "Maximal biomass", 1.5, 0)
    arms = {r["arm"]: r for r in y5["arms"]}
    for x, arm in enumerate(["old_sign", "corrected_sign"]):
        v = arms[arm]["primary_biomass"]
        c.plot(x, v, marker="s" if arm == "old_sign" else "o", ls="",
               mfc="white" if arm == "old_sign" else S.STRATA, mec=S.STRATA,
               ms=4.8, mew=0.85, zorder=3)
        c.text(x, v + 0.004, f"{v:.4f}", ha="center", va="bottom", fontsize=S.ANNOT_PT)
        c.plot(x, y5["growth_floor"], "D", color=S.INK, ms=4)
    c.set_xticks([0, 1], ["Legacy pKa", "Corrected pKa"])
    c.tick_params(axis="x", length=0)
    c.set_xlim(-0.6, 1.6)
    c.set_ylim(0, 0.125)
    c.set_yticks([0, 0.05, 0.1], ["0", "0.05", "0.10"])
    c.set_ylabel("Biomass (h⁻¹)")
    S.clean(c)
    d = L.axes(112, 66, 55, 34)
    L.panel(d, "D", "Gibbs coverage mask", 86.5, 1)
    dv = [y6["source_Gibbs_rows"], y6["retained_Gibbs_rows"]]
    d.bar([0, 1], dv, width=0.5, color=[S.GUROBI_MATRIX, S.NATIVE])  # neutral greys, no hatch
    for x, v in enumerate(dv):
        d.text(x, v + 80, f"{v:,}", ha="center", va="bottom", fontsize=S.ANNOT_PT)
    d.set_xticks([0, 1], ["Unmasked", "Published mask"])
    d.tick_params(axis="x", length=0)
    d.set_xlim(-0.6, 1.6)
    d.set_ylim(0, 3800)
    d.set_ylabel("Gibbs rows")
    S.clean(d)
    zero = [float(r["biomass"]) for r in y6["rows"]]
    facts = {
        "pKa_change": "Legacy vs corrected = sign of the ionic-strength correction of pKa in "
                      "src/stoika/thermo/calculations.py::_adjust_single_pka: legacy pKa(I) = pKa(0) + correction, "
                      "corrected pKa(I) = pKa(0) - correction (protocol arms old_sign / corrected_sign; "
                      "configs/strata/yeast/pka_replay/protocol.json).",
        "A": f"Histogram of the change in mean standard reaction energy (corrected - legacy, kJ/mol) for the "
             f"{y5['changed_count']:,} reactions whose mean changed by more than 1e-8 kJ/mol, out of "
             f"{y5['covered_count']:,} reactions with Gibbs rows in Yeast8.3.4; 25 bins; 1,956 unchanged reactions not "
             f"drawn. Log count axis (1-1,000) so single reactions in the tails are visible. Printed: "
             f"'{y5['changed_count']:,} of {y5['covered_count']:,} changed' and 'max "
             f"{max(y5['changed_deltas_kj'], key=abs):.1f} kJ/mol' (largest absolute shift; most negative is "
             f"{min(y5['changed_deltas_kj']):.1f}). x label: change in mean Delta_r G'° (same notation in A and B).",
        "B": "Mean change for six pre-specified diagnostic reactions (not an essentiality ranking); r_2508 and r_2510 "
             "(methylations) are negative controls and stay exactly 0. Printed values: "
             + ", ".join(f"{k} {v:.2f}" for k, v in y5["diagnostic_deltas_kj"].items()) + " kJ/mol.",
        "C": "Maximal biomass of the full TFA MILP, legacy vs corrected pKa: 0.0991 h^-1 in both (printed, rounded; "
             "difference ~1.5e-15). Diamond = 0.05 growth floor at which an independently checked fixed-direction "
             "feasible solution exists in both arms (not a direction-qualified maximum). n=1 solve per arm.",
        "D": f"Separate pyTFA-side experiment: Gibbs rows before ({y6['source_Gibbs_rows']:,}) and after "
             f"({y6['retained_Gibbs_rows']:,}) applying the published coverage mask ({y6['excluded_Gibbs_rows']:,} "
             "removed). Bars are neutral greys (Unmasked medium grey #9E9E9E, Published mask dark grey #606060), unhatched; the point legend applies to panel C. Printed: 3,171 and 1,879.",
        "dropped_panel_E": "Old panel E dropped: maximal biomass for the four masked/unmasked x marginal/shared "
                           f"uncertainty-policy arms was numerically zero in all four (max {max(zero):.2g}); "
                           "the native bounds rule out the 0.05 floor. State this in the caption.",
        "units": "kJ/mol (A, B), h^-1 (C), row counts (D)",
    }
    save(L, "figS8_yeast", ["fig:supp_yeast"], ["A: changed means", "B: selected reactions", "C: biomass",
                                                 "D: Gibbs coverage mask"], facts,
         {"pka": {k: v for k, v in y5.items() if k != "inputs"}, "mask": {k: v for k, v in y6.items() if k != "inputs"}})


# ---------------------------------------------------------------- tables data

def configuration_table():
    data = OLD.read("results/strata/benchmark/publication_panel/solver_config_reachability.json")
    fws = ["COBRApy (optlang)", "pyTFA (optlang)", "STRATA (native)"]
    rows = []
    for p in data["parameters"]:
        row = {"setting": p}
        for fw in fws:
            r = data["frameworks"][fw][p]
            if r["status"] != "APPLIED":
                raise ValueError("Setting readback failed")
            row[fw] = "configuration" if r["reachable"] == "PUBLIC" else "native handle"
        rows.append(row)
    return rows


# ---------------------------------------------------------------- main

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--arch", choices=["auto", "v1", "v2"], default="auto")
    parser.add_argument("--only-construction", action="store_true",
                        help="render only the four-route construction figure (no baseline comparison)")
    parser.add_argument("--construction-arch-dir", default=None,
                        help="take panels A/B from this campaign directory; C/D stay from the solve-and-extraction benchmark")
    parser.add_argument("--out-dir", default=None)
    parser.add_argument("--stem", default="fig2_construction")
    parser.add_argument("--manifest", default=None)
    args = parser.parse_args()
    if args.only_construction:
        return construction_only(args)
    if args.construction_arch_dir or args.out_dir or args.manifest or args.stem != "fig2_construction":
        raise SystemExit("--construction-arch-dir/--out-dir/--stem/--manifest require --only-construction")
    complete, problems = arch_campaign_complete("v2")
    if args.arch == "v2" and not complete:
        raise SystemExit("the solve-and-extraction benchmark records are incomplete:\n" + "\n".join(problems))
    version = "v2" if (args.arch == "v2" or (args.arch == "auto" and complete)) else "v1"
    provisional = version != "v2"

    confirmation = OLD.module("bmc_c4", "scripts/strata/figures/_lib/confirmation_plots.py")
    c4 = confirmation.load_checked()
    OLD.SOURCES.update(c4["inputs"])
    screening = OLD.module("bmc_c3", "scripts/strata/figures/_lib/cohort_timing_plots.py")
    c3, inputs = screening.load_evidence()
    for p in inputs:
        OLD.track(p)
    y = OLD.module("bmc_yeast", "scripts/strata/figures/_lib/yeast_plots.py")
    y5, y6 = y.load_y5(), y.load_y6()
    for p in y5["inputs"] + y6["inputs"]:
        OLD.track(p)
    r = OLD.module("bmc_workflow", "scripts/strata/figures/_lib/results_plots.py")
    r.finish = lambda fig, *a, **k: plt.close(fig)
    for fn in [r.first_answer, r.next_answer, r.variability, r.parallel, r.sequential]:
        fn()
    import importlib
    importlib.reload(S)

    arch = load_arch(version)
    decomposition = load_decomposition(next(p for p in c4["panels"] if p["letter"] == "A"))
    chars = OLD.read("results/strata/benchmark/publication_panel/model_characteristics.json")

    fig1_architecture()
    fig2_construction(arch, version, provisional, problems)
    fig3_cohort(c4, decomposition)
    fig4_extensions()
    formulations = figS1_formulations(r)
    figS2_screen(c3)
    figS3_first_answer(r)
    figS4_next_answer(r)
    figS5_variability(r)
    figS6_parallel(r)
    figS7_sequential(r)
    figS8_yeast(y5, y6)

    copies = {}
    sources = dict(OLD.SOURCES)
    sources.update(r.HASHES)
    sources.update(NEW_INPUTS)
    for name in ("print_style.py", "benchmark_figures.py"):
        p = HERE / name
        sources[recorded_name(str(p.relative_to(ROOT)))] = digest(p)
    for p, h in sources.items():
        if frozen_policy.verified_sha256(ROOT / p, h) != h:
            raise ValueError(f"Source changed during rendering: {p}")
    baseline_path = ROOT / "results/strata/figure_manifests/supplementary/figure_manifest.json"
    baseline = json.loads(baseline_path.read_text())
    if set(FIGURES) != set(baseline["figures"]):
        raise ValueError("Figure inventory differs from the current BMC v2 manuscript")
    for stem, item in FIGURES.items():
        if item["plotted_data"] != baseline["figures"][stem]["plotted_data"]:
            raise ValueError(f"Numerical data differ from current BMC v2: {stem}")
    references = [baseline_path, ROOT / "src/stoika/visualization/publication_style.py",
                  *sorted((ROOT / "figures/strata/figure_manifests/supplementary").glob("*.pdf"))]
    preserved = {recorded_name(str(p.relative_to(ROOT))): digest(p) for p in references}
    for path, h in baseline["input_sha256"].items():
        if path.startswith(("scripts/", "src/")):
            continue  # code may have changed since the measurement; only data must match
        if frozen_policy.verified_sha256(ROOT / path, h) != h:
            raise ValueError(f"Original numerical source no longer matches its manifest: {path}")
    tables = {"models": chars, "supp_formulations": formulations,
              "supp_configuration": configuration_table()}
    if tables != baseline["tables_data"]:
        raise ValueError("Numerical table data differ from current BMC v2")
    result = {
        "schema_version": 1,
        "producer": recorded_name(str(Path(__file__).relative_to(ROOT))),
        "command": "python scripts/strata/figures/_lib/benchmark_figures.py --arch v2",
        "fig2_data_version": version,
        "fig2_provisional": provisional,
        "fig2_v2_incomplete_reasons": problems,
        "new_solver_calls": 0,
        "style": {"font": S.FONT, "width_mm": S.WIDTH_MM, "max_artwork_mm": S.MAX_ARTWORK_MM,
                  "type_pt": {"letter": S.LETTER_PT, "title": S.TITLE_PT, "label": S.LABEL_PT, "tick": S.TICK_PT,
                              "annotation": S.ANNOT_PT, "legend": S.LEGEND_PT, "minimum": S.MIN_PT},
                  "colours": {"STRATA": S.STRATA, "COBRApy/optlang/pyTFA": S.PYTHON,
                              "Gurobi per-row": S.GUROBI_ROW, "Gurobi matrix API": S.GUROBI_MATRIX,
                              "native artifacts / direct Gurobi": S.NATIVE, "models": S.MODEL,
                              "component stack": S.COMPONENTS},
                  "pdf_fonttype": 42, "SOURCE_DATE_EPOCH": "0"},
        "input_sha256": dict(sorted(sources.items())),
        "outputs_sha256": {f["path"]: f["sha256"] for e in FIGURES.values() for f in e["formats"].values()},
        "figures": FIGURES,
        "tables_data": tables,
        "preservation": {"baseline_manifest": recorded_name(str(baseline_path.relative_to(ROOT))),
                         "baseline_sha256": digest(baseline_path),
                         "plotted_data_equal_all_12": True, "table_data_equal": True,
                         "baseline_input_sha256": baseline["input_sha256"],
                         "artwork_style_reference_sha256": preserved},
        "style_changes": {"shared_style": "src/stoika/visualization/publication_style.py",
                          "reference": "src/stoika/visualization/publication_style.py",
                          "typography": "Liberation Sans; ordinary text >=8 pt at 170 mm",
                          "axes": "quiet axes and fine guide lines; normal-weight short panel headings",
                          "median_marks": "filled point with observed min-max interval; open square for former hatched rebuild median",
                          "unchanged_marks": "component stacks, count histogram and count bars, ratio boxes and all individual points, before/after arrows, trajectories",
                          "other_marks": "Yeast selected reaction shifts as lollipop points; biomass maxima as points (one solve per arm), fixed-direction feasible floor as diamonds",
                          "numbers": "identical plotted_data and table populations; no solver calls"},
        "dropped": {"fig01_overview": "redundant with main figures (spec)",
                    "supp08_configuration": "now LaTeX table tab:supp_configuration (rows in tables_data)"},
    }
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    MANIFEST.write_text(json.dumps(result, indent=2, allow_nan=False, default=str) + "\n")
    failed = [k for k, v in FIGURES.items() if not v["qa"]["passed"]]
    print(json.dumps({"fig2_data_version": version, "provisional": provisional, "figures": len(FIGURES),
                      "qa_failed": failed, "manifest": recorded_name(str(MANIFEST.relative_to(ROOT)))}, indent=1))


def construction_only(args):
    """Render one construction figure without overwriting the v2 figure set or manifest."""
    global OUT
    if not args.out_dir or not args.manifest:
        raise SystemExit("--only-construction needs --out-dir and --manifest")
    OUT = (ROOT / args.out_dir).resolve()
    complete, problems = arch_campaign_complete("v2")
    if not complete:
        raise SystemExit("the solve-and-extraction benchmark records are incomplete:\n" + "\n".join(problems))
    import importlib
    importlib.reload(S)
    arch = load_arch("v2")
    meta = override_construction(arch, (ROOT / args.construction_arch_dir).resolve()) if args.construction_arch_dir else None
    fig2_construction(arch, "v2", False, [], stem=args.stem, construction_meta=meta)
    manifest = (ROOT / args.manifest).resolve()
    manifest.parent.mkdir(parents=True, exist_ok=True)
    for name in ("print_style.py", "benchmark_figures.py"):
        NEW_INPUTS[recorded_name(str((HERE / name).relative_to(ROOT)))] = digest(HERE / name)
    result = {"schema_version": 1, "producer": recorded_name(str(Path(__file__).relative_to(ROOT))),
              "command": "python scripts/strata/figures/_lib/benchmark_figures.py --only-construction"
                         + (f" --construction-arch-dir {args.construction_arch_dir}" if args.construction_arch_dir else "")
                         + f" --out-dir {args.out_dir} --stem {args.stem} --manifest {args.manifest}",
              "new_solver_calls": 0, "input_sha256": dict(sorted(NEW_INPUTS.items())),
              "outputs_sha256": {f["path"]: f["sha256"] for e in FIGURES.values() for f in e["formats"].values()},
              "figures": FIGURES}
    manifest.write_text(json.dumps(result, indent=2, allow_nan=False, default=str) + "\n")
    print(json.dumps({"stem": args.stem, "qa_failed": [k for k, v in FIGURES.items() if not v["qa"]["passed"]],
                      "manifest": str(manifest)}, indent=1))


if __name__ == "__main__":
    main()
