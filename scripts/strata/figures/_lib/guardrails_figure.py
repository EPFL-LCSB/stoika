#!/usr/bin/env python3
"""Render the scoped, solver-free STRATA update-check illustration (S13)."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
from datetime import datetime, timezone
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/strata-pi-v7-guardrails-mpl")
os.environ.setdefault("SOURCE_DATE_EPOCH", "0")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.text import Text


ROOT = Path(__file__).resolve().parents[4]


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

RESULTS = ROOT / "results/strata/guardrails"
FIGURES = ROOT / "figures/strata/guardrails"
WIDTH_MM, HEIGHT_MM = 170.0, 146.0
MIN_PT = 8.5
NAVY, BLUE, GREEN, RED = "#17324D", "#0072B2", "#009E73", "#D55E00"
MUTED, GRID = "#555555", "#D8E0E7"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def code_changed(*recorded):
    """Report, without refusing, code files that changed since the results were recorded."""
    changed = sorted({p for r in recorded for p, d in r.items()
                      if not (ROOT / p).exists() or sha(ROOT / p) != d})
    if changed:
        print("note: code changed since these results were recorded:", ", ".join(changed))


def main() -> None:
    receipt_path = RESULTS / "controlled_guardrail_demonstration.json"
    audit_path = RESULTS / "robustness_audit.json"
    data = json.loads(receipt_path.read_text())
    audit = json.loads(audit_path.read_text())
    assert data["status"] == "passed"
    assert data["new_solver_calls"] == data["native_solver_initializations"] == 0
    cases = data["unsupported_edit_cases"]
    assert len(cases) == 32
    assert all(c["rejected"] and c["native_accesses"] == 0
               and c["recorded_baseline_unchanged"] for c in cases)
    assert {c["backend"] for c in cases} == {"gurobi", "cplex"}
    assert len({c["injected_edit"] for c in cases}) == 16
    scope = data["supported_edit_preflight_cases"]
    assert len(scope) == 6
    assert sum(c["preflight_accepts"] for c in scope) == 4
    readback = data["parameter_readback_cases"]
    assert len(readback) == 4
    assert sum(c["raised_with_default_policy"] for c in readback) == 3
    code_changed(data["source_sha256"])

    style_path = ROOT / "src/stoika/visualization/publication_style.py"
    spec = importlib.util.spec_from_file_location("strata_guardrail_style", style_path)
    style = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(style)
    style.apply_publication_style(font_family="Liberation Sans", extra_rc={
        "font.family": ["Liberation Sans", "DejaVu Sans"],
        "font.size": MIN_PT, "text.color": NAVY, "pdf.fonttype": 42,
        "svg.fonttype": "none", "svg.hashsalt": "strata-pi-v7-guardrails",
        "savefig.facecolor": "white", "figure.facecolor": "white",
        "savefig.bbox": None,
    })
    fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, WIDTH_MM), ylim=(HEIGHT_MM, 0))
    ax.axis("off")

    def text(x, y, label, *, size=MIN_PT, bold=False, color=NAVY,
             ha="left", va="top", **kw):
        return ax.text(x, y, label, fontsize=size,
                       fontweight="bold" if bold else "normal",
                       color=color, ha=ha, va=va, linespacing=1.3, **kw)

    def box(x, y, w, h, *, edge=BLUE, fill="#F4F8FB"):
        ax.add_patch(FancyBboxPatch((x, y), w, h,
                     boxstyle="round,pad=0.5,rounding_size=1.1",
                     edgecolor=edge, facecolor=fill, linewidth=0.8))

    def arrow(x0, y0, x1, y1, color=BLUE):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1),
                     arrowstyle="-|>", mutation_scale=10,
                     linewidth=0.9, color=color, shrinkA=1, shrinkB=1))

    text(3, 3, "A", size=10.0, bold=True)
    text(9, 3, "Check a proposed edit before updating a retained solver model", size=9.2)

    box(4, 16, 47, 49)
    text(7, 19, "Proposed edit", bold=True, color=BLUE)
    text(7, 26, "Variable bound", bold=True)
    text(7, 31, "x ≤ 10  →  x ≤ 3")
    text(7, 39, "Constraint coefficient", bold=True)
    text(7, 44, "x + y ≤ 8  →  2x + y ≤ 8")
    text(7, 52, "Variable type", bold=True)
    text(7, 57, "continuous  →  integer")

    text(83, 15, "Recorded problem\nat construction", ha="center", color=MUTED)
    arrow(83, 26, 83, 31, color=MUTED)
    box(63, 33, 40, 25, edge=GREEN, fill="#F1FAF6")
    text(83, 36, "Validate the edit", bold=True, ha="center", color=GREEN)
    text(83, 43, "Compare recorded fields\nand supported operations", ha="center")
    arrow(52, 45, 61, 45)

    box(120, 16, 46, 21, edge=GREEN, fill="#F1FAF6")
    text(143, 19, "Variable bound change", bold=True, ha="center")
    text(143, 26, "Allowed by update check", ha="center", color=GREEN)
    box(120, 44, 46, 21, edge=RED, fill="#FFF5EF")
    text(143, 47, "Coefficient or type change", bold=True, ha="center")
    text(143, 54, "Rebuild required", ha="center", color=RED)
    arrow(104, 43, 118, 27, color=GREEN)
    arrow(104, 47, 118, 54, color=RED)
    text(4, 70, "Update checks run before the solver model is changed; unsupported edits require rebuilding.",
         color=MUTED)

    text(3, 81, "B", size=10.0, bold=True)
    text(9, 81, "Checks with deliberately changed inputs", size=9.2)
    text(5, 89, "Check", bold=True)
    text(101, 89, "Observed outcome", bold=True)
    ax.plot([4, 166], [95, 95], color=GRID, linewidth=0.75)
    for y in [109, 123, 137]:
        ax.plot([4, 166], [y, y], color=GRID, linewidth=0.5)

    text(5, 97, "Unsupported edit + valid bound change", bold=True)
    text(5, 102, "16 scenarios × 2 interfaces")
    text(101, 97, "32 / 32 rejected before solver access", bold=True, color=GREEN)
    text(101, 102, "Construction record unchanged")

    text(5, 111, "Updates supported by each interface", bold=True)
    text(5, 116, "Variable bounds; constraint bounds; objective")
    text(101, 111, "6 / 6 expected update-check outcomes", bold=True, color=GREEN)
    text(101, 116, "4 accepted; 2 require rebuilding")

    text(5, 125, "Requested versus effective settings", bold=True)
    text(5, 130, "1 match; 2 mismatches; 1 unreadable value")
    text(101, 125, "4 / 4 expected outcomes", bold=True, color=GREEN)
    text(101, 130, "Settings check is explicitly requested")

    text(4, 140, "Synthetic checks; no solver started; no optimization solves.", color=MUTED)

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    canvas_box = fig.bbox
    visible = [artist for artist in fig.findobj(Text)
               if artist.get_visible() and artist.get_text().strip()]
    under_minimum = [artist.get_text() for artist in visible
                     if artist.get_fontsize() < MIN_PT]
    outside_canvas = [artist.get_text() for artist in visible
                      if not canvas_box.contains(*artist.get_window_extent(renderer).get_points()[0])
                      or not canvas_box.contains(*artist.get_window_extent(renderer).get_points()[1])]
    if under_minimum or outside_canvas:
        raise RuntimeError(f"Figure text check failed: {under_minimum=}; {outside_canvas=}")
    FIGURES.mkdir(parents=True, exist_ok=True)
    stem = FIGURES / "figS13_guardrails"
    fig.savefig(stem.with_suffix(".pdf"), metadata={
        "Title": "Explicit checks for retained solver-model updates",
        "Creator": "STRATA PI revision v7; no new solver calls",
    })
    fig.savefig(stem.with_suffix(".svg"))
    fig.savefig(stem.with_suffix(".png"), dpi=240)
    plt.close(fig)

    manifest = {
        "schema_version": 1,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "figure": "S13", "stem": recorded_name(str(stem.relative_to(ROOT))),
        "status": "rendered_awaiting_independent_visual_review",
        "width_mm": WIDTH_MM, "height_mm": HEIGHT_MM,
        "font": "Liberation Sans", "minimum_font_pt": MIN_PT,
        "text_under_minimum": under_minimum, "text_outside_canvas": outside_canvas,
        "panels": ["A", "B"],
        "input_sha256": {
            recorded_name(str(receipt_path.relative_to(ROOT))): sha(receipt_path),
            recorded_name(str(audit_path.relative_to(ROOT))): sha(audit_path),
            recorded_name(str(style_path.relative_to(ROOT))): sha(style_path),
        },
        "source_sha256": data["source_sha256"],
        "renderer": recorded_name(str(Path(__file__).relative_to(ROOT))),
        "renderer_sha256": sha(Path(__file__)),
        "outputs": {recorded_name(str(stem.with_suffix(ext).relative_to(ROOT))): sha(stem.with_suffix(ext))
                    for ext in [".pdf", ".svg", ".png"]},
        "plotted_counts": {"unsupported_rejections": 32, "unsupported_total": 32,
                           "preflight_scope_cases": 6, "preflight_accepted": 4,
                           "preflight_rebuild_required": 2,
                           "parameter_readback_cases": 4,
                           "parameter_match": 1, "parameter_mismatch": 2,
                           "parameter_unreadable": 1},
        "new_solver_calls": 0, "native_solver_initializations": 0,
        "caption": (
            "Explicit checks for reusing a constructed solver model. The illustrated "
            "update method is sync_from_abstract. "
            "(A) An existing variable-bound change is supported by both adapters; "
            "changing a constraint coefficient or variable type requires rebuilding. "
            "The illustrated acceptance concerns validation before a solver update, not a newly solved update. "
            "(B) Controlled synthetic checks use the existing three-variable synchronization "
            "fixtures and actual production validation/readback functions. Thirty-two cases "
            "combine an otherwise valid bound change with one of sixteen unsupported or invalid "
            "edits in each of the two adapters. All reject before any native access and preserve "
            "the recorded baseline. Six update-scope checks comprise variable bounds, row bounds "
            "and linear objectives in each adapter: Gurobi accepts all three, while CPLEX "
            "accepts variable bounds only. Four parameter-readback cases comprise one match, "
            "two deliberately mismatched settings and one unreadable required value. "
            "Readback is an explicitly invoked helper. No native solver was initialized and "
            "no optimization was performed. These checks demonstrate the specified software "
            "mechanisms; they do not measure comparative user-error rates, guarantee correct "
            "biology or establish automatic synchronization after raw native edits."
        ),
        "limitations": audit["not_established"],
    }
    (RESULTS / "manifest_guardrails.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"status": manifest["status"], "figure": str(stem),
                      "new_solver_calls": 0, "minimum_font_pt": MIN_PT}))


if __name__ == "__main__":
    main()
