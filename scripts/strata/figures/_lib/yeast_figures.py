#!/usr/bin/env python3
"""Repartition frozen STRATA print artwork into four main and nine sup.

This editorial producer uses the complete frozen v3 plotted-data objects. It
copies ten unchanged figures plus the extension figure byte-for-byte and redraws
only the yeast ABC/main and D/supplementary split. Every original numerical input
hash is checked, every old panel is mapped once, and the full yeast data can be
reassembled exactly. No manuscript, historical artifact, model or solver is used.

    python scripts/strata/figures/_lib/yeast_figures.py
"""
from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil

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

SOURCE_DIR = ROOT / "figures/strata/figure_manifests/print"
BASELINE = ROOT / "results/strata/figure_manifests/print/figure_manifest.json"
OUT = ROOT / "figures/strata/figure_manifests/editorial"
MANIFEST = ROOT / "results/strata/figure_manifests/editorial/figure_manifest.json"

_spec = importlib.util.spec_from_file_location(
    "strata_frozen_print_style", ROOT / "scripts/strata/figures/_lib/print_style.py")
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)
import matplotlib.pyplot as plt  # noqa: E402
import frozen_policy  # noqa: E402  (a pinned policy may be a verified redaction)
from matplotlib.lines import Line2D  # noqa: E402

FIGURES = {}
PARTITION = []
COPIED = ["fig1_architecture", "fig2_construction", "fig3_cohort",
          "figS1_formulations", "figS2_screen", "figS3_first_answer",
          "figS4_next_answer", "figS5_variability", "figS6_parallel", "figS7_sequential"]
MAIN = ["fig1_architecture", "fig2_construction", "fig3_cohort", "fig4_yeast_audit"]
SUPPLEMENT = ["figS1_formulations", "figS2_screen", "figS3_first_answer",
              "figS4_next_answer", "figS5_variability", "figS6_parallel",
              "figS7_sequential", "figS8_yeast_interventions", "figS9_extensions"]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def copied_figure(old_stem, new_stem, old_entry, aliases=None):
    entry = copy.deepcopy(old_entry)
    for ext, details in entry["formats"].items():
        source = ROOT / details["path"]
        target = OUT / f"{new_stem}.{ext}"
        if sha(source) != details["sha256"]:
            raise ValueError(f"Frozen artwork differs: {source}")
        shutil.copyfile(source, target)
        if sha(target) != details["sha256"]:
            raise ValueError(f"Copied artwork differs: {target}")
        details["path"] = recorded_name(str(target.relative_to(ROOT)))
    entry["pdf"] = entry["formats"]["pdf"]["path"]
    if aliases:
        entry["latex_labels"] = aliases
    entry["editorial_origin"] = {
        "baseline_stem": old_stem, "all_formats_byte_identical": True,
        "baseline_pdf_sha256": old_entry["output_sha256"],
    }
    FIGURES[new_stem] = entry
    for index, panel in enumerate(old_entry["panels"]):
        PARTITION.append({"old_stem": old_stem, "old_panel_index": index,
                          "old_panel": panel, "new_stem": new_stem,
                          "new_panel_index": index, "new_panel": panel,
                          "operation": "byte-identical copy"})


def save(layout, stem, aliases, panels, caption_facts, data):
    qa = S.audit(layout)
    if not qa["passed"]:
        raise ValueError(f"Artwork QA failed: {stem}\n{json.dumps(qa, indent=2)}")
    formats = {}
    for ext in ("pdf", "png", "svg"):
        path = OUT / f"{stem}.{ext}"
        metadata = ({"Creator": "STRATA editorial panel-repartition producer",
                     "CreationDate": None, "ModDate": None} if ext == "pdf" else
                    {"Creator": "STRATA editorial panel-repartition producer", "Date": None}
                    if ext == "svg" else {"Software": "STRATA editorial panel-repartition producer"})
        layout.fig.savefig(path, dpi=600 if ext == "png" else None,
                           bbox_inches=None, metadata=metadata)
        formats[ext] = {"path": recorded_name(str(path.relative_to(ROOT))), "sha256": sha(path)}
    plt.close(layout.fig)
    FIGURES[stem] = {
        "latex_labels": aliases, "panels": panels, "caption_facts": caption_facts,
        "plotted_data": data, "qa": qa, "formats": formats,
        "pdf": formats["pdf"]["path"], "output_sha256": formats["pdf"]["sha256"],
        "editorial_origin": {"baseline_stem": "figS8_yeast", "redrawn_subset": True},
    }
    print(f"{stem}: {qa['size_mm']} mm; ordinary type >= {qa['minimum_font_pt']} pt; QA passed")


def yeast_audit(old):
    y5 = copy.deepcopy(old["plotted_data"]["pka"])
    L = S.Layout(108)
    L.legend([Line2D([], [], marker="s", color=S.STRATA, mfc="white", ls="", ms=4),
              Line2D([], [], marker="o", color=S.STRATA, ls="", ms=4),
              Line2D([], [], marker="D", color=S.INK, ls="", ms=4)],
             ["Legacy pKa", "Corrected pKa", "Feasible at biomass 0.05 with fixed directions"])
    a = L.axes(17, 13, 66, 35)
    L.panel(a, "A", "Changed reaction-energy means", 1.5, 0)
    a.hist(y5["changed_deltas_kj"], bins=25, color=S.STRATA, edgecolor="white", linewidth=0.4)
    a.set_xlabel("Change in mean ΔᵣG′° (kJ/mol)")
    a.set_ylabel("Reactions")
    S.log_axis(a, "y", 0.7, 1500, ticks=[1, 10, 100, 1000])
    mx = max(y5["changed_deltas_kj"], key=abs)
    a.annotate(f"max {mx:.1f} kJ/mol", (mx, 1.0), xytext=(mx + 1.5, 150), textcoords="data",
               ha="right", va="bottom", fontsize=S.ANNOT_PT,
               arrowprops=dict(arrowstyle="-|>", color=S.MUTED, lw=0.7, mutation_scale=7))
    a.text(0.98, 0.95, f"{y5['changed_count']:,} of {y5['covered_count']:,} changed",
           transform=a.transAxes, ha="right", va="top", fontsize=S.ANNOT_PT)
    S.clean(a)
    b = L.axes(112, 13, 55, 35)
    L.panel(b, "B", "Selected reactions", 86.5, 1)
    ids = list(y5["diagnostic_deltas_kj"])
    values = [y5["diagnostic_deltas_kj"][name] for name in ids]
    b.hlines(range(len(ids)), 0, values, color=S.STRATA, lw=0.9)
    b.plot(values, range(len(ids)), "o", color=S.STRATA, ms=4.3, zorder=3)
    for y, value in enumerate(values):
        b.annotate(f"{value:.2f}", (max(value, 0), y), xytext=(3, 0), textcoords="offset points",
                   va="center", fontsize=S.ANNOT_PT)
    b.set_yticks(range(len(ids)), ids)
    b.set_ylim(len(ids) - 0.5, -0.5)
    b.axvline(0, color=S.MUTED, lw=0.6)
    b.set_xlim(-2, 9)
    b.tick_params(axis="y", length=0)
    b.set_xlabel("Change in mean ΔᵣG′° (kJ/mol)")
    S.clean(b, "x")
    c = L.axes(31, 69, 136, 23)
    L.panel(c, "C", "Maximal biomass", 1.5, 0)
    arms = {row["arm"]: row for row in y5["arms"]}
    for y, arm in enumerate(["old_sign", "corrected_sign"]):
        value = arms[arm]["primary_biomass"]
        c.plot(value, y, marker="s" if arm == "old_sign" else "o", ls="",
               mfc="white" if arm == "old_sign" else S.STRATA, mec=S.STRATA,
               ms=4.8, mew=0.85, zorder=3)
        c.annotate(f"{value:.4f}", (value, y), xytext=(4, 0), textcoords="offset points",
                   ha="left", va="center", fontsize=S.ANNOT_PT)
        c.plot(y5["growth_floor"], y, "D", color=S.INK, ms=4)
    c.set_yticks([0, 1], ["Legacy pKa", "Corrected pKa"])
    c.tick_params(axis="y", length=0)
    c.set_ylim(1.65, -0.65)
    c.set_xlim(0, 0.125)
    c.set_xticks([0, 0.05, 0.1], ["0", "0.05", "0.10"])
    c.set_xlabel("Biomass (h⁻¹)")
    S.clean(c, "x")
    facts = {key: copy.deepcopy(old["caption_facts"][key]) for key in ("pKa_change", "A", "B", "C")}
    facts["units"] = "kJ/mol (A, B), h^-1 (C)"
    facts["C_layout"] = "Horizontal presentation of exactly the old panel-C coordinates: legacy open square, corrected filled circle; diamonds independently checked fixed-direction feasibility at 0.05, not a direction-qualified maximum."
    save(L, "fig4_yeast_audit", ["fig:yeast_audit", "fig:strata_pka_replay"],
         old["panels"][:3], facts, {"pka": y5})
    for index in range(3):
        PARTITION.append({"old_stem": "figS8_yeast", "old_panel_index": index,
                          "old_panel": old["panels"][index], "new_stem": "fig4_yeast_audit",
                          "new_panel_index": index, "new_panel": old["panels"][index],
                          "operation": "subset redraw; exact pKa data retained"})


def yeast_interventions(old):
    y6 = copy.deepcopy(old["plotted_data"]["mask"])
    L = S.Layout(63)
    a = L.axes(17, 11, 150, 38)
    L.panel(a, "A", "Gibbs coverage mask", 1.5)
    values = [y6["source_Gibbs_rows"], y6["retained_Gibbs_rows"]]
    a.bar([0, 1], values, width=0.5, color=[S.GUROBI_MATRIX, S.NATIVE])
    for x, value in enumerate(values):
        a.text(x, value + 80, f"{value:,}", ha="center", va="bottom", fontsize=S.ANNOT_PT)
    a.set_xticks([0, 1], ["Unmasked", "Published mask"])
    a.tick_params(axis="x", length=0)
    a.set_xlim(-0.6, 1.6)
    a.set_ylim(0, 3800)
    a.set_ylabel("Gibbs rows")
    S.clean(a)
    facts = {
        "A": old["caption_facts"]["D"].replace("; the point legend applies to panel C", ""),
        "failed_uncertainty_policy_controls": old["caption_facts"]["dropped_panel_E"],
        "editorial_note": "This panel belongs to the separate pyTFA-side coverage/uncertainty intervention, not the legacy pKa replay. Retain unsuccessful ionic-strength and uncertainty controls in supporting text and legend; no new experiments were run.",
        "units": "Gibbs row counts",
    }
    save(L, "figS8_yeast_interventions", ["fig:supp_yeast", "fig:supp_yeast_interventions"],
         ["A: Gibbs coverage mask"], facts, {"mask": y6})
    PARTITION.append({"old_stem": "figS8_yeast", "old_panel_index": 3,
                      "old_panel": old["panels"][3], "new_stem": "figS8_yeast_interventions",
                      "new_panel_index": 0, "new_panel": "A: Gibbs coverage mask",
                      "operation": "subset redraw; exact mask data retained"})


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    baseline = json.loads(BASELINE.read_text())
    for path, expected in baseline["input_sha256"].items():
        if frozen_policy.verified_sha256(ROOT / path, expected) != expected:
            raise ValueError(f"Frozen numerical/style input differs: {path}")
    for stem in COPIED:
        copied_figure(stem, stem, baseline["figures"][stem])
    copied_figure("fig4_extensions", "figS9_extensions", baseline["figures"]["fig4_extensions"],
                  ["fig:extensions", "fig:supp_extensions"])
    old_yeast = baseline["figures"]["figS8_yeast"]
    yeast_audit(old_yeast)
    yeast_interventions(old_yeast)
    reassembled = {**FIGURES["fig4_yeast_audit"]["plotted_data"],
                   **FIGURES["figS8_yeast_interventions"]["plotted_data"]}
    if reassembled != old_yeast["plotted_data"]:
        raise ValueError("The split yeast data do not reassemble exactly")
    old_panels = {(stem, index) for stem, entry in baseline["figures"].items()
                  for index in range(len(entry["panels"]))}
    mapped = [(row["old_stem"], row["old_panel_index"]) for row in PARTITION]
    if len(mapped) != 37 or len(set(mapped)) != 37 or set(mapped) != old_panels:
        raise ValueError("An old panel was lost or duplicated")
    if sum(len(FIGURES[stem]["panels"]) for stem in MAIN) != 13:
        raise ValueError("Main panel count differs from the agreed 13")
    if sum(len(FIGURES[stem]["panels"]) for stem in SUPPLEMENT) != 24:
        raise ValueError("Supplementary panel count differs from the agreed 24")
    preserved_art = {recorded_name(str(BASELINE.relative_to(ROOT))): sha(BASELINE)}
    for entry in baseline["figures"].values():
        for details in entry["formats"].values():
            if sha(ROOT / details["path"]) != details["sha256"]:
                raise ValueError(f"Historical artwork changed: {details['path']}")
            preserved_art[details["path"]] = details["sha256"]
    inputs = copy.deepcopy(baseline["input_sha256"])
    inputs[recorded_name(str(Path(__file__).relative_to(ROOT)))] = sha(Path(__file__))
    result = {
        "schema_version": 2, "producer": recorded_name(str(Path(__file__).relative_to(ROOT))),
        "command": "python scripts/strata/figures/_lib/yeast_figures.py",
        "new_solver_calls": 0, "fig2_data_version": baseline["fig2_data_version"],
        "fig2_provisional": False, "fig2_v2_incomplete_reasons": [],
        "style": copy.deepcopy(baseline["style"]), "input_sha256": inputs,
        "baseline_numerical_style_input_count": len(baseline["input_sha256"]),
        "outputs_sha256": {detail["path"]: detail["sha256"]
                           for entry in FIGURES.values() for detail in entry["formats"].values()},
        "figures": {stem: FIGURES[stem] for stem in MAIN + SUPPLEMENT},
        "tables_data": copy.deepcopy(baseline["tables_data"]),
        "editorial_partition": {"main_stems": MAIN, "supplementary_stems": SUPPLEMENT,
                                "main_panels": 13, "supplementary_panels": 24,
                                "total_artworks": 13, "total_panels": 37,
                                "old_to_new_panels": PARTITION,
                                "old_to_new_data_keys": [
                                    {"old_stem": "figS8_yeast", "old_key": "pka",
                                     "new_stem": "fig4_yeast_audit", "new_key": "pka"},
                                    {"old_stem": "figS8_yeast", "old_key": "mask",
                                     "new_stem": "figS8_yeast_interventions", "new_key": "mask"}],
                                "full_original_yeast_plotted_data": old_yeast["plotted_data"],
                                "yeast_reassembly_exact": True,
                                "other_11_figures_all_formats_byte_identical": True},
        "preservation": {"baseline_manifest": recorded_name(str(BASELINE.relative_to(ROOT))),
                         "baseline_sha256": sha(BASELINE),
                         "baseline_input_sha256": baseline["input_sha256"],
                         "original_artwork_and_manifest_sha256": preserved_art,
                         "all_old_artwork_unchanged": True, "all_table_data_equal": True},
    }
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    MANIFEST.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"artworks": 13, "panels": 37, "main_panels": 13,
                      "supplementary_panels": 24, "manifest": recorded_name(str(MANIFEST.relative_to(ROOT))),
                      "manifest_sha256": sha(MANIFEST)}, indent=2))


if __name__ == "__main__":
    main()
