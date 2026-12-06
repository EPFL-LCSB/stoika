"""Figures for the FBA/TFA benchmark report, drawn only from analysis/*.json (measured values).

Run from the repository root after analyse_campaign.py:
    python scripts/census/benchmark/analysis/make_figures.py [--data-root DIR] [--out-dir DIR]
Writes report/figures/fig{a,b,c,d}_*.{png,pdf}. Panels b and d also read final/october_exact_exclusions.json
(erratum of 2026-12-04, final/ERRATUM_20261204.md; written by october_exact_exclusions.py).
"""
from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

import _paths  # noqa: E402  (--data-root, --out-dir: see _paths.py)

HERE = _paths.EXP / "analysis"      # recorded analysis tables (inputs)
FIG = _paths.OUT / "report" / "figures"
FIG.mkdir(parents=True, exist_ok=True)
RT = json.load(open(HERE / "run_table.json"))["runs"]
ID = json.load(open(HERE / "identity_comparisons.json"))
# review round 1: the single stuck z3 query per C/D run (killed or returned unknown), one encoding in Fig. c
STUCK = json.load(open(HERE / "review_round1_checks.json"))["stuck_query_per_run"]
OEX = json.load(open(_paths.EXP / "final" / "october_exact_exclusions.json"))
BY = {r["run_id"]: r for r in RT}
# erratum 2026-12-04: FRD7 and SUCDi certified excluded (Q) in this family at C <= 37 by the earlier direct
# exact queries (validation_targeted); evidence and corrected bounds in final/october_exact_exclusions.json
EXCL = {int(C): sorted(v) for C, v in OEX["excluded_by_size_limit"].items()}
OB = OEX["corrected_primary_bounds"]
XC = "#3A3A3A"  # certified excluded (Q)

# Okabe-Ito
OI = {"orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73", "yellow": "#F0E442", "blue": "#0072B2",
      "verm": "#D55E00", "purple": "#CC79A7", "grey": "#999999", "black": "#000000"}
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42,
                     "savefig.dpi": 200, "axes.titlesize": 9, "axes.titleweight": "bold"})
ARMS = ["A", "B", "C", "D", "E"]
ARM_LABEL = {"A": "A  FBA support enumeration", "B": "B  FBA enumeration + TFA filter",
             "C": "C  direct TFA support enumeration", "D": "D  CENSUS under TFA", "E": "E  CENSUS under FBA"}
BLOCKS = [(36, 0), (37, 0), (39, 0), (36, 1), (37, 1), (39, 1), (36, 2), (37, 2), (39, 2)]


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"{name}.{ext}", bbox_inches="tight")
    plt.close(fig)


# (a) completion status matrix -------------------------------------------------------------
def fig_a():
    col = {"completed": OI["green"], "timeout": OI["orange"], "not_started": "#EEEEEE"}
    fig, ax = plt.subplots(figsize=(7.2, 2.6))
    for i, arm in enumerate(ARMS):
        for j, (C, s) in enumerate(BLOCKS):
            r = BY[f"C{C}_s{s}_{arm}"]
            st = r["state"]
            ax.add_patch(plt.Rectangle((j, i), 0.94, 0.9, color=col[st], lw=0))
            if st == "completed":
                txt = f"{r['wall_sec_driver']:.0f} s\n{r['union_evidence']}"
            elif st == "timeout":
                txt = "≥1800 s\ncensored"
            else:
                txt = "not\nstarted"
            ax.text(j + 0.47, i + 0.45, txt, ha="center", va="center", fontsize=6,
                    color="black" if st != "not_started" else OI["grey"])
    ax.set_xlim(0, len(BLOCKS))
    ax.set_ylim(len(ARMS), 0)
    ax.set_xticks([j + 0.47 for j in range(len(BLOCKS))])
    ax.set_xticklabels([f"C={C}\nseed {s}" for C, s in BLOCKS])
    ax.set_yticks([i + 0.45 for i in range(len(ARMS))])
    ax.set_yticklabels([ARM_LABEL[a] for a in ARMS])
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.legend(handles=[Patch(color=col["completed"], label="completed (union complete; evidence shown)"),
                       Patch(color=col["timeout"], label="timeout at 1,800 s (censored)"),
                       Patch(color=col["not_started"], label="not started (6 h global limit)")],
              loc="upper center", bbox_to_anchor=(0.5, -0.28), ncol=3, frameon=False, fontsize=7)
    ax.set_title("a  Run status, main campaign (45 planned runs; 17 executed)", loc="left")
    save(fig, "figa_completion_status")


# (b) reaction-union sizes -------------------------------------------------------------------
def fig_b():
    fig, axes = plt.subplots(3, 1, figsize=(6.4, 6.2), sharex=True)
    for ax, C in zip(axes, (36, 37, 39)):
        f = ID["fba"][str(C)]
        t = ID["tfa"][str(C)]
        fba_u = f["E_union_size"]
        bars = [("E  FBA union (W+Q)", fba_u, "complete", OI["blue"])]
        if f["A_complete"]:
            bars.append(("A  FBA union (Q)", f["A_union_size"], "complete", OI["sky"]))
        else:
            bars.append(("A  FBA inner set (timeout)", f["A_union_size"], "inner", OI["sky"]))
        if C == 39:
            bars.append(("B  TFA inner set", 0, "filter not started", OI["orange"]))
        else:
            bars.append(("B  TFA inner set", t["inner_sizes"]["B"], "inner", OI["orange"]))
        bars.append(("C  TFA inner set", t["inner_sizes"]["C"], "inner", OI["verm"]))
        bars.append(("D  TFA inner set, seed 0", t["inner_sizes"]["D_seed0"], "inner", OI["purple"]))
        if "D_seed1" in t["inner_sizes"]:
            bars.append(("D  TFA inner set, seed 1", t["inner_sizes"]["D_seed1"], "inner", OI["purple"]))
        bars.append(("TFA pooled inner (post hoc)", t["post_hoc_pooled"]["inner_union_size"], "inner", OI["grey"]))
        for k, (lab, v, kind, c) in enumerate(bars):
            ax.barh(k, v, color=c, height=0.7)
            if kind == "complete":
                ax.text(v + 0.8, k, f"{v}  complete", va="center", fontsize=6)
            else:
                tfa_bar = kind == "inner" and lab.startswith(("B", "C", "D", "TFA"))
                ex = len(EXCL[C]) if tfa_bar else 0
                outer = fba_u - ex  # valid outer set: certified FBA union minus certified TFA exclusions
                ax.barh(k, max(outer - v, 0), left=v, color="white", edgecolor=c, hatch="////", height=0.7, lw=0.6)
                if ex:
                    ax.barh(k, ex, left=outer, color=XC, height=0.7, lw=0)
                note = f"{v} confirmed + {outer - v} unresolved" + (f" + {ex} excluded (Q)" if ex else "")
                if lab.startswith("B"):
                    note += " (FBA union: B's own Q-complete enumeration)"
                elif lab.startswith(("C", "D", "TFA")):
                    note += " (FBA union: A/E, cross-arm)"
                if kind == "filter not started":
                    note = "filter not started (budget used by FBA enumeration)"
                elif C == 39 and lab.startswith("A"):
                    note = f"{v} observed (equals E's certified union; A itself is incomplete)"
                ax.text(fba_u + 0.8, k, note, va="center", fontsize=6)
        ax.set_yticks(range(len(bars)))
        ax.set_yticklabels([b[0] for b in bars], fontsize=6.5)
        ax.invert_yaxis()
        ax.axvline(75, color=OI["grey"], lw=0.5, ls=":")
        ax.set_title(f"C = {C}", loc="left", fontsize=8)
        ax.set_xlim(0, 118)
    axes[-1].set_xlabel("counted reactions (|J| = 75, dotted line)")
    exl = ", ".join(EXCL[36])
    axes[-1].legend(handles=[Patch(color=OI["grey"], label="confirmed under TFA (W; colour of the arm)"),
                             Patch(facecolor="white", edgecolor=OI["grey"], hatch="////",
                                   label="unresolved: inside the valid outer set, not confirmed (U)"),
                             Patch(color=XC, label=f"certified excluded ({exl}; earlier direct queries, Q)")],
                    loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=1, frameon=False, fontsize=6.5)
    fig.suptitle("b  Reaction unions: complete FBA unions and TFA inner sets\n"
                 "    (hatched: not yet confirmed under TFA, inside a valid outer set via verified nesting;\n"
                 f"    dark: {exl} certified excluded at C = 36 and 37 by earlier direct exact queries, Q)",
                 x=0.01, ha="left", fontsize=8.5, fontweight="bold")
    fig.tight_layout()
    save(fig, "figb_union_sizes")


# (c) cost decomposition -------------------------------------------------------------------
COMPS = [("construction", OI["grey"], "construction"), ("discovery_solving", OI["blue"], "discovery / enumeration solving"),
         ("filter_solving", OI["orange"], "B filter solving"), ("witness_validation", OI["green"], "witness validation"),
         ("qualification_solving", OI["sky"], "qualification solving (z3 worker)"),
         ("proof_production_export", OI["purple"], "proof production + export (cvc5)"),
         ("independent_checking", OI["verm"], "independent proof check (Ethos)"),
         ("unattributed_harness", OI["yellow"], "unattributed runner time")]


def fig_c():
    done = [r for r in RT if r["state"] == "completed"]
    cens = [r for r in RT if r["state"] == "timeout"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 3.6), gridspec_kw={"width_ratios": [1, 1.25]})
    for ax, runs, title in ((a1, done, "completed runs"), (a2, cens, "timed-out runs (censored; lower bounds)")):
        for i, r in enumerate(runs):
            left = 0.0
            sq = STUCK.get(r["run_id"])
            for key, c, _ in COMPS:
                v = r.get(f"{key}_wall_sec") or 0.0
                if sq and key == "discovery_solving" and sq["ended"] != "killed":
                    v -= sq["inflight_sec"]  # the stuck query returned unknown and was charged to discovery
                ax.barh(i, v, left=left, color=c, height=0.7, lw=0)
                left += v
            if sq:
                ax.barh(i, sq["inflight_sec"], left=left, color="white", edgecolor=OI["black"], hatch="xxx",
                        height=0.7, lw=0.4)
                ax.text(r["wall_sec_driver"] + 135, i, "killed" if sq["ended"] == "killed" else "unknown", va="center", fontsize=5.5)
                left += sq["inflight_sec"]
            if r["state"] == "timeout":
                rest = r["wall_sec_driver"] - left
                if rest > 1:
                    ax.barh(i, rest, left=left, color=OI["yellow"], height=0.7, lw=0)
                ax.annotate("", xy=(r["wall_sec_driver"] + 120, i), xytext=(r["wall_sec_driver"], i),
                            arrowprops={"arrowstyle": "->", "lw": 0.8})
            else:
                ax.text(left + 3, i, f"{r['wall_sec_driver']:.0f} s", va="center", fontsize=6)
        ax.set_yticks(range(len(runs)))
        ax.set_yticklabels([r["run_id"] for r in runs], fontsize=6.5)
        ax.invert_yaxis()
        ax.set_xlabel("wall time (s)")
        ax.set_title(title, loc="left", fontsize=8)
    a1.set_xlim(0, 320)
    a2.set_xlim(0, 2300)
    a2.axvline(1800, color=OI["black"], lw=0.6, ls="--")
    handles = [Patch(color=c, label=lab) for _, c, lab in COMPS]
    handles.append(Patch(facecolor="white", edgecolor="black", hatch="xxx",
                         label="single stuck z3 discovery query (C, D): killed in flight, or z3 unknown at the deadline"))
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=6, bbox_to_anchor=(0.5, -0.08))
    fig.suptitle("c  Cost decomposition per run (wall time); arrows mark censoring at the 1,800 s limit",
                 x=0.01, ha="left", fontsize=9, fontweight="bold")
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    save(fig, "figc_cost_decomposition")


# (d) support counts -------------------------------------------------------------------------
def fig_d():
    fig, ax = plt.subplots(figsize=(5.2, 3.0))
    xs = {36: 0, 37: 1, 39: 2}
    for C, x in xs.items():
        A = BY[f"C{C}_s0_A"]
        t = ID["tfa"][str(C)]
        if A["enum_complete"]:
            ax.scatter(x - 0.2, A["support_count"], marker="o", s=30, color=OI["blue"], zorder=3)
            ax.text(x - 0.2, A["support_count"] * 1.25, f"{A['support_count']:,}\n(Q)", ha="center", fontsize=6)
        else:
            # largest valid FBA lower bound: A's sequence is an exact prefix of B's FBA stage at C = 39
            lb = max(BY[f"C{C}_s0_{arm}"]["support_count_lower_bound"] or 0 for arm in ("A", "B"))
            ax.scatter(x - 0.2, lb, marker="^", s=30, facecolor="white", edgecolor=OI["blue"], zorder=3)
            ax.annotate("", xy=(x - 0.2, lb * 4), xytext=(x - 0.2, lb), arrowprops={"arrowstyle": "->", "color": OI["blue"]})
            ax.text(x - 0.05, lb, f"≥{lb:,}\n(B's FBA stage;\nA: ≥{A['support_count_lower_bound']:,})", fontsize=5.5, va="center")
        # TFA lower bounds (W) and upper bound (certified FBA count)
        ph = t["post_hoc_pooled"]
        lows = [("B", t["B_feasible_W"], OI["orange"], -0.02), ("C", t["C_supports_W"], OI["verm"], 0.1),
                ("pooled", ph["n_distinct_W_supports"], OI["grey"], 0.22)]
        for lab, v, c, dx in lows:
            if v:
                ax.scatter(x + dx, v, marker="^", s=24, facecolor="white", edgecolor=c, zorder=3)
                ax.text(x + dx + 0.03, v, f"≥{v}", fontsize=5.5, va="center", color=c)
        b = ph.get("tfa_support_count_bounds")
        if b:
            up = OB[str(C)]["tfa_support_upper_corrected"]  # certified FBA count minus supports with FRD7 or SUCDi
            ax.vlines(x + 0.22, b["lower_W"], up, color=OI["grey"], lw=1.0, ls="--", zorder=2)
            ax.scatter(x + 0.22, up, marker="_", s=60, color=OI["grey"])
            ob = OB[str(C)]
            ax.text(x + 0.3, up, f"≤{up:,}\n({ob['tfa_support_upper_reported']:,} FBA − {ob['fba_supports_containing_excluded']}"
                    f" with {' or '.join(ob['excluded'])})", fontsize=5.5, va="center", color=OI["grey"])
    ax.set_yscale("log")
    ax.set_xticks(list(xs.values()))
    ax.set_xticklabels([f"C = {C}" for C in xs])
    ax.set_xlim(-0.5, 2.7)
    ax.set_ylim(0.7, 3e5)
    ax.set_ylabel("number of counted supports (log)")
    ax.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=OI["blue"], label="A: FBA support count (complete, Q)"),
                       plt.Line2D([], [], marker="^", ls="", mfc="white", mec=OI["blue"], label="FBA lower bound (timeout; largest of A, B)"),
                       plt.Line2D([], [], marker="^", ls="", mfc="white", mec=OI["orange"], label="B: W-feasible TFA supports (lower bound)"),
                       plt.Line2D([], [], marker="^", ls="", mfc="white", mec=OI["verm"], label="C: TFA supports found (lower bound)"),
                       plt.Line2D([], [], marker="^", ls="--", mfc="white", mec=OI["grey"], color=OI["grey"],
                                  label="pooled W lower bound; dashed to the valid upper bound")],
              fontsize=5.5, frameon=False, loc="upper left")
    ax.set_title("d  Support counts: FBA (A; B's FBA stage at C = 39) and TFA bounds (no TFA count is complete)", loc="left")
    save(fig, "figd_support_counts")


if __name__ == "__main__":
    fig_a()
    fig_b()
    fig_c()
    fig_d()
    print(sorted(p.name for p in FIG.iterdir()))
