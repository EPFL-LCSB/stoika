"""Measured scale, union closure and whole-network stopping states.

Reads frozen records only. A closed participation union is never interpreted
as a complete network family, and the contradicted presolve optimum is excluded.
"""
from __future__ import annotations

import numpy as np
from matplotlib.colors import ListedColormap

from _lib.kit import PanelContext, evidence, load_json, rel, setup_axes

SCALE = evidence("scale_series", "t15_scale_ladder.json")
WHOLE = evidence("organisms", "t11_organism_calibration_poolB.json")
SOURCES = [SCALE, WHOLE]
BLUE, ORANGE, GREEN = "#0072B2", "#D55E00", "#009E73"
ARMS = [("fba", "FBA", BLUE), ("tfba", "TFA", ORANGE)]
TIERS = ["R1", "R2", "R3"]


def load() -> dict:
    return {"scale": load_json(SCALE), "whole": load_json(WHOLE)}


def _style(ax, title):
    setup_axes(ax)
    ax.tick_params(labelsize=6)
    ax.set_title(title, fontsize=7.5, loc="left", pad=9)


def _pool_minimum(ax, ctx: PanelContext):
    for arm, label, color in ARMS:
        rows = [r for r in ctx.data["scale"]["tiers"] if r["arm"] == arm]
        assert all(r["certified"] for r in rows)
        ax.scatter([r["n_counted"] for r in rows],
                   [r["k_star_exact"] for r in rows], s=38 if arm == "tfba" else 12,
                   facecolors="none" if arm == "tfba" else color,
                   edgecolors=color, marker="s" if arm == "tfba" else "o",
                   label=label, zorder=3)
        for row in rows:
            ctx.src.src(ctx.panel, arm, row["n_counted"], row["k_star_exact"],
                        "k_star_exact", rel(SCALE), tier=row["tier"], certified=True)
            if arm == "fba":
                ax.annotate(row["tier"], (row["n_counted"], row["k_star_exact"]),
                            xytext=(5, 5), textcoords="offset points", fontsize=6)
    ax.set(xlabel="Counted reactions, $|J|$", ylabel="Minimum size, $k^*$",
           xlim=(0, 265), ylim=(0, 18))
    ax.legend(frameon=False, fontsize=6, loc="upper left")
    _style(ax, "Pool size does not order the minimum")


def _conditioning_cost(ax, ctx: PanelContext):
    for offset, (arm, label, color) in zip([-0.18, 0.18], ARMS):
        by = {r["tier"]: r for r in ctx.data["scale"]["tiers"] if r["arm"] == arm}
        values = [by[t]["conditioning_wall_sec"] for t in TIERS]
        xs = np.arange(3) + offset
        ax.bar(xs, values, width=0.32, color=color, label=label, zorder=3)
        for x, tier, value in zip(xs, TIERS, values):
            ax.text(x, value * 1.15, f"{value:g}", ha="center", fontsize=5.8)
            ctx.src.src(ctx.panel, arm, tier, value, "conditioning_wall_sec", rel(SCALE))
    ax.set_yscale("log")
    ax.set_ylim(1, 1100)
    ax.set_xticks(range(3), ["R1\n$k^*=4$", "R2\n$k^*=15$", "R3\n$k^*=2$"])
    ax.set_ylabel("Conditioning wall time (s)")
    ax.legend(frameon=False, fontsize=6, loc="upper left")
    _style(ax, "Central carbon is the expensive tier")


def _union_closure(ax, ctx: PanelContext):
    matrix, labels = [], []
    for arm, label, _ in ARMS:
        for tier in TIERS:
            labels.append(f"{label} / {tier}")
            counts = []
            for certified in [False, True]:
                rows = [r for r in ctx.data["scale"]["cells"]
                        if (r["arm"], r["tier"], r["certified"]) == (arm, tier, certified)]
                assert len(rows) == 5 and all(r["state"] == "ran" for r in rows)
                counts.append(sum(r["union_closed"] for r in rows))
                for row in rows:
                    ctx.src.src(ctx.panel, row["method"], f"{arm}/{tier}",
                                int(row["union_closed"]), "union_closed", rel(SCALE),
                                certified=certified, n_a_minus=row["n_a_minus"],
                                n_a_plus=row["n_a_plus"])
            matrix.append(counts)
    ax.imshow(matrix, cmap=ListedColormap(["#EDF1F3", "#D7EAE5", "#B5DCCF",
                                         "#83C4B0", "#47AB8E", GREEN]),
              vmin=0, vmax=5, aspect="auto")
    for y, row in enumerate(matrix):
        for x, count in enumerate(row):
            ax.text(x, y, f"{count}/5", ha="center", va="center", fontsize=7,
                    color="white" if count >= 4 else "#222222")
    ax.set_xticks([0, 1], ["Pass off", "Pass on"])
    ax.set_yticks(range(6), labels)
    ax.tick_params(labelsize=6, length=0)
    ax.set_title("Participation unions closed", fontsize=7.5, loc="left", pad=9)
    ax.set_xlabel("Five strategies per cell; family closure is separate", fontsize=5.8)
    for spine in ax.spines.values():
        spine.set_visible(False)


def _whole_network(ax, ctx: PanelContext):
    records = ctx.data["whole"]["rows"]
    organisms = ["iSO783", "iML1515", "iJN1462"]
    matrix = []
    texts = []
    for organism in organisms:
        statuses, captions = [], []
        for arm, _, _ in ARMS:
            matches = [r for r in records if r["organism"] == organism and r["arm"] == arm]
            # iML1515/P2's false optimum is a diagnostic, never a certificate.
            row = next((r for r in matches if r.get("presolve") == 0), matches[0])
            refused = row["state"] == "refused"
            assert refused or row["state"] == "error_conditioning"
            statuses.append(int(refused))
            captions.append("No growth" if refused else f"Bound open\nP{row['presolve']}")
            ctx.src.src(ctx.panel, organism, arm, row["state"], "state", rel(WHOLE),
                        presolve=row["presolve"], why=row["why"])
        matrix.append(statuses)
        texts.append(captions)
    ax.imshow(matrix, cmap=ListedColormap(["#E5E9EC", "#F3D2C3"]), vmin=0, vmax=1,
              aspect="auto")
    for y, row in enumerate(texts):
        for x, value in enumerate(row):
            ax.text(x, y, value, ha="center", va="center", fontsize=6)
    ax.set_xticks([0, 1], ["FBA", "TFA"])
    ax.set_yticks(range(3), organisms)
    ax.tick_params(labelsize=6, length=0)
    ax.set_title("Whole-network conditioning stays open", fontsize=7.5, loc="left", pad=9)
    ax.set_xlabel("300 s limit; P denotes the presolve setting", fontsize=5.8)
    for spine in ax.spines.values():
        spine.set_visible(False)


PANELS = {"pool_minimum": _pool_minimum, "conditioning_cost": _conditioning_cost,
          "union_closure": _union_closure, "whole_network": _whole_network}
