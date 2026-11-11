"""Growth refusal and an independently recounted cardinality contradiction."""
from __future__ import annotations

from _lib.kit import PanelContext, evidence, load_json, rel, setup_axes

PHASE = "organisms"
GROWTH = evidence(PHASE, "t12_growth_diagnosis_iJN1462.json")
GAP = evidence(PHASE, "t13_gap_probe_iML1515_fba_B.json")
AUDIT = evidence(PHASE, "t14_zstar_audit_iML1515_fba_B.json")
SOURCES = [GROWTH, GAP, AUDIT]
BLUE, ORANGE, GREEN = "#0072B2", "#D55E00", "#009E73"


def load() -> dict:
    return {"growth": load_json(GROWTH), "gap": load_json(GAP), "audit": load_json(AUDIT)}


def _growth_ladder(ax, ctx: PanelContext):
    labels = {"T0": "TFA: curated instance", "T1": "TFA: potentials zero",
              "T2": "TFA: all pH = 7", "T3": "TFA: potentials zero + pH 7",
              "T4": "TFA: engine defaults", "T5": "TFA: rich medium",
              "F": "FBA control"}
    rows = ctx.data["growth"]["rows"]
    for y, row in enumerate(rows):
        value = abs(row["mu_max"])
        color = BLUE if row["arm"] == "F" else ORANGE
        ax.barh(y, value, height=0.55, color=color)
        ax.scatter(value, y, color=color, s=15, zorder=3)
        ax.text(value + 0.035, y, f"{value:.3f}" if value else "0",
                va="center", fontsize=6.5)
        ctx.src.src(ctx.panel, row["arm"], row["label"], row["mu_max"], "mu_max",
                    rel(GROWTH), medium=row["medium"], grows=row["grows"])
    ax.set_yticks(range(len(rows)), [labels[r["arm"]] for r in rows])
    ax.set(xlim=(-0.035, 2.12), xlabel=r"Maximum growth rate (h$^{-1}$)")
    ax.invert_yaxis()
    setup_axes(ax)
    ax.tick_params(labelsize=6.5)
    ax.set_title('Growth under alternative constraints',
                 fontsize=8, loc="left", pad=10)


def _presolve_contradiction(ax, ctx: PanelContext):
    p2 = next(r for r in ctx.data["gap"]["rows"] if r["presolve"] == 2)
    p0 = next(r for r in ctx.data["gap"]["rows"] if r["presolve"] == 0)
    audited = ctx.data["audit"]["rows"][0]
    claimed, witness = p2["master_best_bound"], audited["recounted_n_off"]
    assert witness > claimed and audited["audit"]["cardinality_is_real"]
    ax.scatter([claimed, witness], [1, 0], s=45, color=[ORANGE, BLUE], marker="D")
    ax.axvline(claimed, color=ORANGE, linestyle="--", lw=0.9)
    for y, value, color in [(1, claimed, ORANGE), (0, witness, BLUE)]:
        ax.text(value + 0.06, y + 0.13, f"{value:g}", fontsize=8, color=color)
    ax.set_yticks([0, 1], ["P0 audited\nincumbent", "P2 reported\noptimum = bound"])
    ax.set_xticks([claimed, witness])
    ax.ticklabel_format(axis="x", style="plain", useOffset=False)
    ax.set(xlim=(claimed - 0.3, witness + 0.6), ylim=(-0.6, 1.65),
           xlabel=r"Inactive reactions, $z$ (larger is better)")
    setup_axes(ax)
    ax.tick_params(labelsize=6)
    ax.set_title('Conflicting cardinality bounds', fontsize=7.5, loc="left", pad=10)
    ctx.src.src(ctx.panel, "presolve=2", "reported bound", claimed,
                "master_best_bound", rel(GAP), rejected=True)
    ctx.src.src(ctx.panel, "presolve=0", "audited incumbent", witness,
                "recounted_n_off", rel(AUDIT), optimum_certified=False)
    for field in ["master_obj", "master_best_bound"]:
        ctx.src.src(ctx.panel, "presolve=0", "time-limited master", p0[field], field, rel(GAP))


def _witness_audit(ax, ctx: PanelContext):
    row = ctx.data["audit"]["rows"][0]
    audit = row["audit"]
    fields = [("n_declared_off", "Declared inactive", "d"),
              ("n_off_reactions_actually_checked", "Inactive reactions read", "d"),
              ("max_flux_on_an_off_reaction", "Largest inactive flux", ".1g"),
              ("witness_epsilon", "Activity threshold", ".0e"),
              ("n_off_reactions_carrying_more_than_epsilon", "Inactive violations", "d")]
    ax.axis("off")
    ax.set_title('Inactive-reaction audit', fontsize=7.5, loc="left", pad=10)
    for i, (field, label, fmt) in enumerate(fields):
        y = 0.87 - 0.15 * i
        value = audit[field]
        ax.text(0, y, label, transform=ax.transAxes, fontsize=6.5)
        ax.text(0.98, y, format(value, fmt), transform=ax.transAxes,
                ha="right", fontsize=7, color=BLUE)
        ctx.src.src(ctx.panel, "off-state audit", field, value, field, rel(AUDIT))


PANELS = {"growth_ladder": _growth_ladder, "presolve_contradiction": _presolve_contradiction,
          "witness_audit": _witness_audit}
