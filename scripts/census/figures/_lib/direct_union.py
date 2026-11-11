"""Direct-union qualification: analytical scale, resolution, and the FBA pilot."""
import statistics
import numpy as np
from matplotlib.colors import ListedColormap
from _lib.kit import PanelContext, evidence, load_json, rel, setup_axes

REPORT = evidence("union_direct", "qualification_report.json")
SOURCES = [REPORT]
METHODS = ["membership", "expansion", "max_coverage", "hybrid", "enumeration"]
LABELS = ["Membership", "Expansion", "Max coverage", "Hybrid", "Enumeration"]
COLORS = ["#0072B2", "#009E73", "#CC79A7", "#E69F00", "#6D7278"]


def load():
    data = load_json(REPORT)
    assert all(not data["stages"][s]["invalid_runs"] for s in ("controls", "pilot"))
    assert all(c["closed_methods_agree"] and c["all_bounds_agree_with_closed_union"]
               for c in data["pilot_comparisons"])
    return data


def style(ax, title):
    setup_axes(ax)
    ax.set_title(title, loc="left", fontsize=7.4, pad=10)
    ax.tick_params(labelsize=6)


def calls(ax, ctx: PanelContext):
    rows = ctx.data["stages"]["controls"]["runs"]
    for index, (method, label, color) in enumerate(zip(METHODS, LABELS, COLORS)):
        xx, yy = [], []
        for x, width in enumerate([4, 8, 16]):
            group = [r for r in rows if r["case_id"] == f"cal_matched_independent_q{width}"
                     and r["slack"] == 0 and r["method"] == method]
            values = [r["solver_calls"] for r in group]
            val = statistics.median(values)
            px = x + (index-2)*.035
            xx.append(px); yy.append(val)
            ax.vlines(px, min(values), max(values), color=color, lw=1)
            ax.plot(px, val, "o" if all(r["union_closed"] for r in group) else ">",
                    color=color, ms=3.8, mfc=color if all(r["union_closed"] for r in group) else "white")
            for r in group:
                ctx.src.src(ctx.panel, method, width, r["solver_calls"], "solver_calls", rel(REPORT),
                            seed=r["seed"], union_closed=r["union_closed"], family_size=r["truth_family_size"])
        ax.plot(xx, yy, color=color, lw=.9, label=label, alpha=.8)
    ax.set_xticks([0,1,2], ["4\n16 networks", "8\n256 networks", "16\n65,536 networks"])
    ax.set(xlabel="Independent choices, $q$", ylabel="Queries after shared minimum witness", ylim=(0,43))
    ax.legend(frameon=False, fontsize=5.4, loc="upper left", ncol=2, columnspacing=.6, handlelength=1.)
    style(ax, "A large family need not require many queries")


def resolution(ax, ctx: PanelContext):
    rows = [r for r in ctx.data["stages"]["controls"]["runs"]
            if r["case_id"] == "cal_matched_independent_q16" and r["slack"]==0 and r["seed"]==0]
    for method, label, color in zip(METHODS, LABELS, COLORS):
        row = next(r for r in rows if r["method"]==method)
        xs, ys = [], []
        for event in row["events"]:
            val = 100*(1-len(event["unresolved"])/row["n_counted"])
            xs.append(event["solver_calls"]); ys.append(val)
            ctx.src.src(ctx.panel, method, xs[-1], val, "resolved_percent", rel(REPORT),
                        case_id=row["case_id"], seed=0, unresolved=len(event["unresolved"]))
        ax.step(xs, ys, where="post", color=color, lw=1., linestyle="--" if method=="hybrid" else "-")
        ax.plot(xs[-1], ys[-1], "o" if row["union_closed"] else ">", color=color, ms=3.5)
    ax.axhline(100,color="#A0A0A0",lw=.5,zorder=0)
    ax.annotate("Enumeration: all 32 participants seen;\n19 nonmembers remain unresolved",
                xy=(32, 100*32/51), xytext=(8,45), fontsize=5.6,
                arrowprops={"arrowstyle":"-", "lw":.5, "color":"#777777"})
    ax.set(xlabel="Union-query calls (seed 0)", ylabel="Resolved reactions (% of 51)",
           xlim=(-.5,34), ylim=(25,106))
    style(ax, "Discovery alone does not certify the union")


def biology(ax, ctx: PanelContext):
    for case_id, label, color in [
        ("ecoli_core_glucose_aerobic", "Glucose / aerobic", COLORS[0]),
        ("ecoli_core_glucose_anaerobic", "Glucose / anaerobic", COLORS[1]),
        ("ecoli_core_acetate_aerobic", "Acetate / aerobic", "#D55E00")]:
        rows = sorted((r for r in ctx.data["pilot_comparisons"] if r["case_id"]==case_id), key=lambda r:r["slack"])
        xs,ys = [r["slack"] for r in rows], [len(r["union"]) for r in rows]
        ax.plot(xs,ys,"o-",color=color,lw=1.,ms=3.5,label=label)
        for r, x, y in zip(rows,xs,ys):
            offsets = {"ecoli_core_glucose_aerobic": [-9, -9, 9],
                       "ecoli_core_glucose_anaerobic": [-9, -9, -12],
                       "ecoli_core_acetate_aerobic": [6, 5, -1]}
            ax.annotate(str(y),(x,y),xytext=(4, offsets[case_id][[0,1,3].index(x)]),
                        textcoords="offset points",fontsize=5.7,color=color)
            ctx.src.src(ctx.panel, case_id, x, y, "certified_union_size", rel(REPORT),
                        methods_agree=r["closed_methods_agree"])
    ax.set_xticks([0,1,3])
    ax.set(xlabel="Extra-reaction allowance, $m$", ylabel="Reactions in certified union", ylim=(28,80), xlim=(-.2,3.35))
    ax.legend(frameon=False,fontsize=5.5,loc="lower right",handlelength=1.2)
    style(ax, "Small allowances reveal more participants")


def pilot_cost(ax, ctx: PanelContext):
    rows = ctx.data["stages"]["pilot"]["runs"]
    cases = ["ecoli_core_glucose_aerobic", "ecoli_core_glucose_anaerobic", "ecoli_core_acetate_aerobic"]
    matrix, times, labels = [], [], []
    for name, cid in zip(["G / air", "G / no O$_2$", "A / air"], cases):
        for slack in [0,1,3]:
            group = [next(r for r in rows if r["case_id"]==cid and r["slack"]==slack and r["method"]==m) for m in METHODS]
            matrix.append([int(r["union_closed"]) for r in group])
            times.append([r["wall_sec"] for r in group]); labels.append(f"{name}, m={slack}")
            for r in group:
                ctx.src.src(ctx.panel, r["method"], f"{cid}/m{slack}", r["wall_sec"], "wall_sec", rel(REPORT),
                            union_closed=r["union_closed"], solver_calls=r["solver_calls"])
    ax.imshow(matrix,cmap=ListedColormap(["#E5E8EB", "#C4E4D7"]),vmin=0,vmax=1,aspect="auto")
    for i,row in enumerate(times):
        for j,value in enumerate(row):
            ax.text(j,i,f"{value:.1f}",ha="center",va="center",fontsize=5.8)
    ax.set_xticks(range(5),["M", "E", "C", "H", "N"])
    ax.set_yticks(range(9),labels)
    ax.tick_params(length=0,labelsize=5.5)
    ax.set_xlabel("Seconds; green = closed, grey = budget stop", fontsize=5.6)
    ax.set_title("Pilot cost depends on query policy",loc="left",fontsize=7.4,pad=10)
    for spine in ax.spines.values(): spine.set_visible(False)


PANELS = {"queries": calls, "resolution": resolution, "biology": biology, "pilot_cost": pilot_cost}
