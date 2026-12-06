"""Thermodynamic direct-union evidence, including unresolved genome-scale targets."""
from matplotlib.colors import ListedColormap
from _lib.kit import PanelContext, evidence, load_json, rel, setup_axes

REPORT = evidence("union_thermo", "summary.json")
SOURCES = [REPORT]
COLORS = {"fba": "#0072B2", "tfa": "#D55E00"}
METHODS = ["membership", "expansion", "max_coverage", "hybrid"]


def load():
    data = load_json(REPORT)
    assert not data["audit_failures"]
    return data


def context(data, key):
    return next(c for c in data["contexts"] if c["context"] == key)


def style(ax, title):
    setup_axes(ax)
    ax.tick_params(labelsize=6)
    ax.set_title(title, loc="left", fontsize=7.2, pad=10)


def core_union(ax, ctx: PanelContext):
    data = context(ctx.data, "core_glucose_all")
    for arm in ["fba", "tfa"]:
        rows = sorted((g for g in data["groups"] if g["arm"] == arm), key=lambda g:g["slack"])
        assert all(g["union_closed"] for g in rows)
        ax.plot([g["slack"] for g in rows], [len(g["a_minus"]) for g in rows],
                "o-" if arm == "fba" else "s--", color=COLORS[arm], label=arm.upper(),
                lw=1.1, ms=4, mfc=COLORS[arm] if arm == "fba" else "white")
        for g in rows:
            size = len(g["a_minus"])
            if arm == "fba" or g["slack"] == 3:
                ax.annotate(str(size), (g["slack"], size), xytext=(4, 5 if arm == "fba" else -11),
                            textcoords="offset points", fontsize=6, color=COLORS[arm])
            ctx.src.src(ctx.panel, arm, g["slack"], size, "certified_union_size", rel(REPORT),
                        absolute_ceiling=g["absolute_ceiling"], k_star=g["k_star"])
    # Phase-1 relabel (2026-12-04): this panel plots the archived floating-point analysis
    # (threshold 1e-5), not exact certificates. Exact queries at 1e-6 later certified FRD7 and
    # SUCDi excluded; FUM is unresolved (S1 Appendix, Sections 6.3 and 10.11). Data unchanged.
    ax.text(.97, .16, "Archived floating-point analysis\n(threshold $10^{-5}$): FRD7, FUM, SUCDi\n"
            "reported excluded at $m$ = 3", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=6)
    ax.set_xticks([0, 1, 3])
    ax.set(xlabel="Extra-reaction allowance, $m$", ylabel="Reaction-union size",
           xlim=(-.15, 3.5), ylim=(29, 79))
    ax.legend(frameon=False, fontsize=6, loc="upper left")
    style(ax, "Thermodynamics narrows the relaxed union")


def policy_cost(ax, ctx: PanelContext):
    data = context(ctx.data, "core_glucose_all")
    grid = [[next(r for r in data["runs"] if r["arm"] == "tfa" and r["slack"] == m
                  and r["method"] == method) for method in METHODS] for m in [0, 1, 3]]
    ax.imshow([[int(r["union_closed"]) for r in row] for row in grid], aspect="auto",
              cmap=ListedColormap(["#E5E8EB", "#C4E4D7"]), vmin=0, vmax=1)
    for i, row in enumerate(grid):
        for j, r in enumerate(row):
            ax.text(j, i, f"{r['wall_sec']:.1f} s\n{r['solver_calls']} calls", ha="center", va="center", fontsize=6)
            ctx.src.src(ctx.panel, r["method"], r["slack"], r["wall_sec"], "query_wall_sec", rel(REPORT),
                        union_closed=r["union_closed"], solver_calls=r["solver_calls"])
    ax.set_xticks(range(4), ["Member", "Expand", "Cover", "Hybrid"])
    ax.set_yticks(range(3), ["m=0", "m=1", "m=3"])
    ax.tick_params(length=0, labelsize=6)
    ax.set_xlabel("Green: certified union; grey: unresolved", fontsize=6)
    ax.set_title("No policy closes every core TFA target", loc="left", fontsize=7.2, pad=10)
    for spine in ax.spines.values(): spine.set_visible(False)


def genome_brackets(ax, ctx: PanelContext):
    labels = []
    y = 0
    for carbon, short in [("glucose", "Glucose"), ("acetate", "Acetate")]:
        data = context(ctx.data, f"iML1515_{carbon}_R1")
        for arm, followup, name in [("fba", False, "FBA / batch"), ("tfa", False, "TFA / batch"),
                                    ("tfa", True, "TFA / member*")]:
            rows = [r for r in data["runs"] if r["arm"] == arm and r["slack"] == 1
                    and bool(r.get("followup")) == followup]
            assert rows
            lower = set().union(*(set(r["a_minus"]) for r in rows))
            # All row bounds cover the identical declared counted pool.
            upper = set(rows[0]["a_plus"]).intersection(*(set(r["a_plus"]) for r in rows[1:]))
            lo, hi = len(lower), len(upper)
            color = COLORS[arm]
            ax.plot([lo, hi], [y, y], color=color, lw=2)
            ax.plot(lo, y, "o", color=color, ms=4)
            if hi != lo: ax.plot(hi, y, "|", color=color, ms=8)
            ax.text(hi + .35, y, str(lo) if lo == hi else f"{lo}–{hi}", fontsize=5.8, va="center")
            labels.append(f"{short}\n{name}")
            ctx.src.src(ctx.panel, f"{carbon}/{name}", lo, hi, "union_size_bracket", rel(REPORT),
                        followup=followup, slack=1, counted_size=14)
            y += 1
    ax.set_yticks(range(len(labels)), labels)
    ax.invert_yaxis()
    ax.set_xticks([0, 4, 8, 12, 14])
    ax.set(xlabel="Union size at $m=1$ (14 counted TCA reactions)", xlim=(-.5, 17.3))
    style(ax, "iML1515: strict unions close; slack is harder")
    ax.tick_params(axis="y", labelsize=5.7)
    ax.xaxis.label.set_fontsize(5.8)


def cycles(ax, ctx: PanelContext):
    labels = []
    for i, (arm, slack) in enumerate([(a, m) for a in ["fba", "tfa"] for m in [1, 3]]):
        rows = [r for r in ctx.data["cycles"] if r["context"] == "core_glucose_all"
                and r["arm"] == arm and r["slack"] == slack]
        found = sum(r["cycle_found"] is True for r in rows)
        absent = sum(r["cycle_found"] is False for r in rows)
        unknown = len(rows) - found - absent
        for value, left, color, label in [(found, 0, "#CC79A7", "Mode found"),
                                        (absent, found, "#D9DEE3", "No mode in witness"),
                                        (unknown, found + absent, "#E69F00", "Unresolved")]:
            ax.barh(i, value, left=left, color=color, height=.60, label=label if i == 0 else None)
            if value: ax.text(left + value / 2, i, str(value), ha="center", va="center", fontsize=6)
        labels.append(f"{arm.upper()}, m={slack}")
        ctx.src.src(ctx.panel, f"{arm}/m{slack}", len(rows), found, "witness_cycle_diagnostic", rel(REPORT),
                    no_mode=absent, unresolved=unknown)
    ax.set_yticks(range(4), labels)
    ax.invert_yaxis()
    ax.set(xlabel="Reactions first witnessed beyond strict union", xlim=(0, 27), ylim=(4.6, -.6))
    style(ax, "An added reaction need not be cycle-free")
    ax.xaxis.label.set_fontsize(5.8)
    ax.legend(frameon=False, fontsize=5.6, loc="lower right")


PANELS = {"core_union": core_union, "policy_cost": policy_cost,
          "genome_brackets": genome_brackets, "cycles": cycles}
