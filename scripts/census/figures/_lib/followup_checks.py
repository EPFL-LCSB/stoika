"""Exact counterexample, aligned brave reasoning and bounded cofactor sensitivity."""
from fractions import Fraction

import numpy as np
from matplotlib.colors import ListedColormap

from _lib.kit import evidence, load_json, load_tsv, rel, setup_axes

REPORT = evidence("participation_followup", "summary.json")
TABLE = evidence("participation_followup", "brave_comparison.tsv")
SOURCES = [REPORT, TABLE]


def load():
    data = load_json(REPORT)
    assert data["qualification_passed"]
    data["comparison_table"] = load_tsv(TABLE)
    return data


def style(ax, title):
    setup_axes(ax)
    ax.set_title(title, loc="left", fontsize=7.2, pad=11)
    ax.tick_params(labelsize=6)
    ax.xaxis.label.set_fontsize(6.2)
    ax.yaxis.label.set_fontsize(6.2)


def source(ctx, label, x, y, measure, file=REPORT):
    ctx.src.src(ctx.panel, label, x, y, measure, rel(file))


def numerical_profiles(ax, ctx):
    records = ctx.data["numerical_diagnostics"]
    groups = [[ctx.data["archived_false_negative"]], [r for r in records if r["relax"]],
              [r for r in records if not r["relax"]], [ctx.data["higher_floor"]["counterexample"]]]
    labels = ["Archived MIP", "Standalone LP", "Explicit root methods", "Higher-floor MIP"]
    for y, rows in enumerate(groups):
        passed = sum(r["status"] == "optimal" for r in rows)
        open_count = sum(r["status"] in {"time_limit", "timelimit"} for r in rows)
        rejected = sum(r["status"] == "infeasible" for r in rows)
        offset = 0
        for value, color, label in [(passed, "#009E73", "Audited feasible"), (open_count, "#E69F00", "Time limit"),
                                    (rejected, "#CC79A7", "Refuted negative")]:
            ax.barh(y, value, left=offset, color=color, height=.55, label=label if y == 0 else None)
            offset += value
        ax.text(offset + .15, y, str(len(rows)), va="center", fontsize=6)
        source(ctx, labels[y], len(rows), rejected, "native_diagnostic_outcomes")
    ax.set_yticks(range(4), labels)
    ax.invert_yaxis()
    ax.set(xlim=(0, 7.1), xlabel="Native calls on a known feasible model")
    ax.legend(frameon=False, fontsize=5.5, loc="lower right")
    style(ax, "LP feasibility and MIP uncertainty")


def exact_interval(ax, ctx):
    record = ctx.data["exact_counterexample"]
    lower, upper = [float(Fraction(x)) for x in record["feasible_interval"]]
    chosen = float(Fraction(record["chosen_parameter"]))
    ax.plot([lower, upper], [0, 0], lw=7, color="#C8E4DA", solid_capstyle="butt")
    ax.plot([lower, upper], [0, 0], "|", ms=13, color="#0072B2")
    ax.plot(chosen, 0, "D", color="#009E73", ms=6)
    ax.text(lower, .24, "ATPM lower bound", ha="left", fontsize=5.8)
    ax.text(upper, -.24, "Acetate uptake bound", ha="right", fontsize=5.8)
    ax.text(chosen, .53, "Exact interior point", ha="center", fontsize=6)
    ax.text(.02, .96, f"{record['original_model_audit']['rows_checked']:,} rows; "
            f"{record['original_model_audit']['variables_checked']:,} variables\n"
            "All inequalities, bounds and integers pass\nRational arithmetic; zero tolerance",
            transform=ax.transAxes, fontsize=6, va="top")
    ax.set(xlim=(1.1, 4.7), ylim=(-.7, 1.55), yticks=[], xlabel="Lysine demand flux in a fixed 39-reaction support")
    style(ax, "An exactly feasible counterexample")
    source(ctx, "rational interval", lower, upper, "exact_feasible_parameter_interval")
    source(ctx, "interior point", chosen, 39, "exact_counterexample_support")


def brave_closure(ax, ctx):
    methods = ctx.data["brave_comparison"]["methods"]
    names = ["asp_brave", "census_expansion"]
    for y, name in enumerate(names):
        row = methods[name]
        ax.barh(y, row["closed"], color=["#E69F00", "#0072B2"][y], height=.55)
        ax.barh(y, row["targets"] - row["closed"], left=row["closed"], color="#DDE2E6", height=.55)
        ax.text(2, y, f"{row['closed']}/{row['targets']} closed", va="center", fontsize=6, color="black")
        source(ctx, name, row["targets"], row["closed"], "closed_analytical_targets")
    ax.set_yticks([0, 1], ["ASP brave", "CENSUS expansion"])
    ax.invert_yaxis()
    ax.set(xlim=(0, 56), xlabel="Aligned analytical targets; 8 s per method")
    style(ax, "Closed unions on shared support families")


def brave_times(ax, ctx):
    pairs = {}
    for row in ctx.data["comparison_table"]:
        pairs.setdefault(row["target"], {})[row["method"]] = row
    for rows in pairs.values():
        asp, census = rows["asp_brave"], rows["census_expansion"]
        closed = asp["union_closed"].lower() == "true"
        color = "#0072B2" if asp["coupled"].lower() == "true" else "#D55E00"
        x, y = float(asp["wall_sec"]), float(census["wall_sec"])
        ax.plot(x, y, "o" if closed else ">", color=color, ms=3.5, alpha=.65)
        source(ctx, asp["target"], x, y, "paired_query_wall_sec", file=TABLE)
    ax.plot([.001, 15], [.001, 15], "--", color="#89939B", lw=.8)
    ax.set(xscale="log", yscale="log", xlim=(.003, 15), ylim=(.008, 2),
           xlabel="ASP brave query wall time (s)", ylabel="CENSUS expansion query wall time (s)")
    ax.text(.03, .96, "Blue: coupled; red: independent\nTriangles: ASP limit reached", transform=ax.transAxes, fontsize=5.8, va="top")
    style(ax, "Cost depends on family and ceiling")


def feasible_supports(ax, ctx):
    rows = ctx.data["task_flux_examples"]
    for x, row in enumerate(rows):
        ax.bar(x, row["support_size"], color=["#0072B2", "#D55E00"][x], width=.55)
        ax.text(x, row["support_size"] + .45, str(row["support_size"]), ha="center", fontsize=6)
        source(ctx, row["context"], row["support_size"], row["atp"], "audited_feasible_support_and_atp")
    ax.set_xticks([0, 1], ["GLCD allowed", "GLCD blocked"])
    ax.set(ylim=(0, 18), ylabel="Reactions in the illustrated support")
    ax.text(.02, .96, "Fully audited witnesses\nMinimum comparison remains open", transform=ax.transAxes, va="top", fontsize=6)
    style(ax, "Cofactor availability changes admissible routes")


def absolute_bounds(ax, ctx):
    rows = ctx.data["cofactor_targets"]
    labels = []
    for y, row in enumerate(rows):
        # Every context retains the same original counted universe.
        n = ctx.data["cofactor_counted_universe"]
        low, high = row["inner_size"], row["outer_size"]
        ax.plot([100 * low / n, 100 * high / n], [y, y], color="#B9C0C6", lw=3)
        ax.plot(100 * low / n, y, "o", color="#0072B2" if row["context"] == "native" else "#D55E00", ms=4)
        ax.plot(100 * high / n, y, "|", color="#707B83", ms=8)
        ax.text(52, y - .13, f"{low}–{high}", fontsize=5.8)
        labels.append(("Allowed" if row["context"] == "native" else "Blocked") + f" / C={row['absolute_ceiling']}")
        source(ctx, labels[-1], low, high, "absolute_union_size_bounds")
    ax.set_yticks(range(len(rows)), labels)
    ax.invert_yaxis()
    ax.set(xlim=(-4, 104), xlabel="Participation bound (% of the counted universe)")
    style(ax, "Whole-network unions retain uncertainty")


def task_fluxes(ax, ctx):
    rows = ctx.data["task_flux_examples"]
    keys = ["glucose", "oxygen", "gluconate", "lactate"]
    for offset, row, color, label in [(-.18, rows[0], "#0072B2", "10-reaction witness"),
                                      (.18, rows[1], "#D55E00", "15-reaction witness")]:
        ax.bar(np.arange(4) + offset, [row[key] for key in keys], width=.32, color=color, label=label)
        for key in keys:
            source(ctx, row["context"] + "/" + key, row[key], row["atp"], "normalized_witness_flux")
    ax.set_xticks(range(4), ["Glucose in", "Oxygen in", "Gluconate out", "D-lactate out"], rotation=40, ha="right")
    ax.set(ylim=(0, 11), ylabel="Flux (mmol gDW$^{-1}$ h$^{-1}$)")
    ax.legend(frameon=False, fontsize=5.7, loc="upper right")
    style(ax, "Witnesses normalized to ATP demand 8.39")


def example_membership(ax, ctx):
    examples = ctx.data["task_flux_examples"]
    reactions = ["ATPM", "GLCDpp", "CYTBO3_4pp", "GLCptspp", "F6PA", "LDH_D"]
    values = [[int(j in row["support"]) for row in examples] for j in reactions]
    ax.imshow(values, cmap=ListedColormap(["#E8ECEF", "#0072B2"]), vmin=0, vmax=1, aspect="auto")
    for y, j in enumerate(reactions):
        for x, row in enumerate(examples):
            ax.text(x, y, "On" if values[y][x] else "Off", ha="center", va="center", fontsize=6,
                    color="white" if values[y][x] else "#56626B")
            source(ctx, row["context"] + "/" + j, values[y][x], row["support_size"], "activity_in_one_witness")
    ax.set_yticks(range(6), reactions)
    ax.set_xticks([0, 1], ["Respiratory witness", "Fermentative witness"], rotation=25, ha="right")
    style(ax, "Membership in the illustrated supports")


PANELS = {"numerical_profiles": numerical_profiles, "exact_interval": exact_interval,
          "brave_closure": brave_closure, "brave_times": brave_times,
          "feasible_supports": feasible_supports, "absolute_bounds": absolute_bounds,
          "task_fluxes": task_fluxes, "example_membership": example_membership}
