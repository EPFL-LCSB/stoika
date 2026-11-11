"""Near-minimal allowance and organism contrasts from completed experiments."""
from __future__ import annotations

import numpy as np

from _lib.kit import PanelContext, evidence, load_json, rel, setup_axes

SLACK = evidence("slack_sweep", "t16_slack_sweep.json")
UPTAKE = evidence("organism_prediction", "t17_organism_prediction_uptake.json")
INTERNAL = evidence("organism_prediction", "t17_organism_prediction_internal.json")
SOURCES = [SLACK, UPTAKE, INTERNAL]
BLUE, ORANGE, GREEN = "#0072B2", "#D55E00", "#009E73"


def load() -> dict:
    return {"slack": load_json(SLACK), "uptake": load_json(UPTAKE),
            "internal": load_json(INTERNAL)}


def _style(ax, title):
    setup_axes(ax)
    ax.tick_params(labelsize=6)
    ax.set_title(title, fontsize=7.5, loc="left", pad=9)


def _slack_cost(ax, ctx: PanelContext):
    rows = ctx.data["slack"]["rows"]
    xs = [r["min_plus_p"] for r in rows]
    ys = [r["per_solve_sec"] for r in rows]
    ax.plot(xs, ys, "o-", color=BLUE, markersize=4, linewidth=1.2)
    for row, x, y in zip(rows, xs, ys):
        ax.annotate(f"{y:.2f}", (x, y), xytext=(0, 7), textcoords="offset points",
                    ha="center", fontsize=6)
        ctx.src.src(ctx.panel, "family enumeration", x, y, "per_solve_sec", rel(SLACK),
                    n_solves=row["n_solves"], terminal_state=row["terminal_state"])
    ax.set_xticks(xs)
    ax.set(xlabel="Extra reactions allowed, $m$", ylabel="Solver time per call (s)",
           ylim=(0, 19), xlim=(-0.3, 4.3))
    _style(ax, "Relaxing strict minimality lowers cost")


def _observed_sizes(ax, ctx: PanelContext):
    rows = ctx.data["slack"]["rows"]
    for row in rows:
        m = row["min_plus_p"]
        assert row["hit_attempt_cap"] and row["completeness_state"] != "proof-complete"
        ax.scatter([m] * len(row["support_sizes"]), row["support_sizes"],
                   color=GREEN, s=25)
        for size in row["support_sizes"]:
            ctx.src.src(ctx.panel, "observed sizes", m, size, "support_sizes", rel(SLACK),
                        n_supports=row["n_supports"], completeness_state=row["completeness_state"])
    ax.set_xticks(range(5))
    ax.set_yticks(range(15, 20))
    ax.set(xlabel="Extra reactions allowed, $m$", ylabel="Distinct network sizes observed",
           xlim=(-0.4, 4.4), ylim=(14.5, 19.7))
    _style(ax, "Every run stops at the attempt cap")
    ax.text(0.03, 0.96, "10 attempts per run; inventories incomplete",
            transform=ax.transAxes, va="top", fontsize=5.6)


def _uptake_cost(ax, ctx: PanelContext):
    rows = ctx.data["uptake"]["rows"]
    metrics = [("conditioning_wall_sec", "Conditioning", BLUE),
               ("family_wall_sec", "Enumeration + proof", GREEN)]
    for offset, (field, label, color) in zip([-0.18, 0.18], metrics):
        xs = np.arange(len(rows)) + offset
        vals = [r[field] for r in rows]
        ax.bar(xs, vals, width=0.32, color=color, label=label)
        for row, x, value in zip(rows, xs, vals):
            assert row["completeness_state"] == "proof-complete"
            ax.text(x, value + 0.16, f"{value:.2f}", ha="center", fontsize=6)
            ctx.src.src(ctx.panel, row["organism"], field, value, field, rel(UPTAKE),
                        n_counted=row["n_counted"], k_star=row["k_star"],
                        family_n_supports=row["family_n_supports"])
    ax.set_xticks(range(len(rows)), [f"{r['organism']}\n$k^*$={r['k_star']}; one network"
                                     for r in rows])
    ax.set(ylabel="Wall time (s)", ylim=(0, 12))
    ax.legend(frameon=False, fontsize=6, loc="upper left")
    _style(ax, "The shared 19-exchange families close")


def _internal_brackets(ax, ctx: PanelContext):
    rows = ctx.data["internal"]["rows"]
    for y, (row, color) in enumerate(zip(rows, [BLUE, ORANGE])):
        lo, hi = row["k_star_lo"], row["k_star_hi"]
        assert not row["certified"] and lo < hi
        ax.plot([lo, hi], [y, y], color=color, lw=3, marker="|", markersize=10)
        ax.text((lo + hi) / 2, y + 0.18, f"[{lo}, {hi}]", ha="center", fontsize=7)
        for field in ["k_star_lo", "k_star_hi"]:
            ctx.src.src(ctx.panel, row["organism"], row["n_counted"], row[field], field,
                        rel(INTERNAL), certified=False, master_status=row["master_status"])
    ax.set_yticks(range(2), [r["organism"] for r in rows])
    ax.set(xlabel="Bounds on minimum active reactions, $k^*$", xlim=(225, 410), ylim=(-0.5, 1.6))
    _style(ax, "Shared internal pool: disjoint bounds")
    ax.text(0.02, 0.96, "$|J|$ = 1,252; 300 s; neither optimum certified",
            transform=ax.transAxes, va="top", fontsize=5.6)


PANELS = {"slack_cost": _slack_cost, "observed_sizes": _observed_sizes,
          "uptake_cost": _uptake_cost, "internal_brackets": _internal_brackets}
