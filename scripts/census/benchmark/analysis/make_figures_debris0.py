"""Figures for the debris0 sensitivity report, drawn only from measured values in this folder's JSON tables.

Same palette and conventions as the primary ``../../analysis/make_figures.py`` (Okabe-Ito; censored runs
marked). Run from the repository root after analyse_debris0.py:
  python scripts/census/benchmark/analysis/make_figures_debris0.py [--data-root DIR] [--out-dir DIR]
Writes ../report/figures/fig{a,b,c,d}_debris0_*.{png,pdf}. Panel b also reads final/october_exact_exclusions.json
and final/final_checks.json (erratum of 2026-12-04, final/ERRATUM_20261204.md).
"""
from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

import _paths  # noqa: E402  (--data-root, --out-dir: see _paths.py)

HERE = _paths.EXP / "sensitivity_debris0" / "analysis"   # recorded tables (inputs)
FIG = _paths.OUT / "sensitivity_debris0" / "report" / "figures"
FIG.mkdir(parents=True, exist_ok=True)
PA = _paths.EXP / "analysis"
RT = json.load(open(HERE / "run_table_debris0.json"))["runs"]
BY = {r["run_id"]: r for r in RT}
MP = {d["pair"]: d for d in json.load(open(HERE / "matched_pairs_debris0.json"))}
ID = json.load(open(HERE / "identity_debris0.json"))
WM = json.load(open(HERE / "witness_markers_debris0.json"))
QT = json.load(open(HERE / "query_times_debris0.json"))["runs"]
SQ = json.load(open(HERE / "stuck_queries_debris0.json"))
PID = json.load(open(PA / "identity_comparisons.json"))
OEX = json.load(open(_paths.EXP / "final" / "october_exact_exclusions.json"))
FCK = json.load(open(_paths.EXP / "final" / "final_checks.json"))
FBA_UNION = {C: set(PID["fba"]["fba_union_by_C"][str(C)]) for C in (36, 37, 39)}
# erratum 2026-12-04: certified reaction-level exclusions (Q) per (family, C). Primary: FRD7 and SUCDi at C <= 37,
# earlier direct exact queries (final/october_exact_exclusions.json). debris0: FRD7 and SUCDi at C = 36 only, the
# fixed-support diagnostic with Q-complete FBA coverage (final/final_checks.json). Different families, different certificates.
EXCL = {("primary", int(C)): set(v) for C, v in OEX["excluded_by_size_limit"].items()}
EXCL.update({("debris0", C): set() for C in (36, 37, 39)})
EXCL[("debris0", 36)] = {r for r, d in FCK["reaction_exclusion_debris0_C36"].items() if d["reaction_level_exclusion_debris0_C36"]}
XC = "#3A3A3A"  # certified excluded (Q)

OI = {"orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73", "yellow": "#F0E442", "blue": "#0072B2",
      "verm": "#D55E00", "purple": "#CC79A7", "grey": "#999999", "black": "#000000"}
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42,
                     "savefig.dpi": 200, "axes.titlesize": 9, "axes.titleweight": "bold"})
FAMC = {"primary": OI["blue"], "debris0": OI["verm"]}
ARMS = ["B", "C", "D"]
ARM_LABEL = {"B": "B  FBA enumeration + TFA filter", "C": "C  direct TFA enumeration", "D": "D  CENSUS under TFA"}
BLOCKS = [(36, 0), (37, 0), (39, 0), (36, 1), (37, 1), (39, 1), (36, 2), (37, 2), (39, 2)]
PAIRS = ["C36_s0_B", "C36_s0_C", "C36_s0_D", "C36_s1_D", "C37_s0_B", "C37_s0_C", "C37_s0_D",
         "C39_s0_B", "C39_s0_C", "C39_s0_D"]
H3_ALL = sorted(set().union(*[ID["by_C"][str(C)]["H3_list_primary"] for C in (36, 37, 39)]))
OXY = {"O2t", "CYTBD", "NADH16"}


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"{name}.{ext}", bbox_inches="tight")
    plt.close(fig)


# (a) status of the 27 planned runs ----------------------------------------------------------
def fig_a():
    col = {"timeout": OI["orange"], "not_started": "#EEEEEE"}
    fig, ax = plt.subplots(figsize=(7.2, 2.2))
    for i, arm in enumerate(ARMS):
        for j, (C, s) in enumerate(BLOCKS):
            rid = f"C{C}_s{s}_{arm}"
            r = BY[rid]
            st = r["state"]
            ax.add_patch(plt.Rectangle((j, i), 0.94, 0.9, color=col[st], lw=0))
            if rid in MP:
                ax.add_patch(plt.Rectangle((j + 0.02, i + 0.02), 0.9, 0.86, fill=False, ec=OI["black"], lw=1.0))
            if st == "timeout":
                nw = r.get("n_distinct_W_supports") or 0
                txt = f"≥1800 s\n{nw} W supp.\n{r['confirmed_reactions_W']} rxns" if nw else "≥1800 s\nno W witness"
            else:
                txt = "not\nstarted"
            ax.text(j + 0.47, i + 0.45, txt, ha="center", va="center", fontsize=5.6,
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
    ax.legend(handles=[Patch(color=col["timeout"], label="timeout at 1,800 s (censored; no union complete)"),
                       Patch(color=col["not_started"], label="not started (6 h global limit)"),
                       Patch(fill=False, ec="black", label="paired with a primary run (10 pairs)")],
              loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=3, frameon=False, fontsize=6.5)
    ax.set_title("a  Run status, debris0 family (27 planned runs; 11 executed, all censored)", loc="left")
    save(fig, "figa_debris0_status")


# (b) confirmed TFA reactions per run, primary vs debris0, against the certified FBA union -----
def fig_b():
    cols = []  # (label, C, family, set or None, note)
    for C in (36, 37, 39):
        for rid in [p for p in PAIRS if p.startswith(f"C{C}_")]:
            d = MP[rid]
            for fam in ("primary", "debris0"):
                ids = set(d[f"confirmed_ids_{fam}"])
                cols.append((f"{rid[4:]}", C, fam, ids, "" if ids else "no W"))
        if C == 36:
            cols.append(("s1_B", 36, "debris0", set(BY["C36_s1_B"]["confirmed_reaction_ids"].split("+")), "unpaired"))
        pp = set(PID["tfa"][str(C)]["post_hoc_pooled"]["inner_union"])
        vp = set(ID["by_C"][str(C)]["debris0_pooled"]["inner_union"])
        cols.append(("pooled", C, "primary", pp, ""))
        cols.append(("pooled", C, "debris0", vp, ""))
    rows = H3_ALL + sorted(FBA_UNION[39] - set(H3_ALL))
    # phase 1 (2026-12-04): taller rows and larger text so the reaction labels are legible at print size;
    # same cells, rows, columns, colours and legend as before.
    fig, ax = plt.subplots(figsize=(7.4, 11.6))
    x, xs, prevC = 0, [], None
    for lab, C, fam, ids, note in cols:
        if prevC is not None and C != prevC:
            x += 0.8
        xs.append(x)
        for i, rx in enumerate(rows):
            if rx not in FBA_UNION[C]:
                ax.add_patch(plt.Rectangle((x, i), 0.92, 0.86, fc="#E4E4E4", ec="#9A9A9A", hatch="////", lw=0))
            elif rx in EXCL[(fam, C)]:
                assert rx not in ids, (lab, C, fam, rx)
                ax.add_patch(plt.Rectangle((x, i), 0.92, 0.86, fc=XC, ec="none"))
            elif rx in ids:
                ax.add_patch(plt.Rectangle((x, i), 0.92, 0.86, fc=FAMC[fam], ec="none",
                                           alpha=1.0 if lab != "pooled" else 0.75))
            else:
                ax.add_patch(plt.Rectangle((x, i), 0.92, 0.86, fc="white", ec="#CCCCCC", lw=0.3))
        n_in = len(ids & FBA_UNION[C])
        ax.text(x + 0.46, len(rows) + 0.9, f"{n_in}", ha="center", va="top", fontsize=6.5, rotation=90)
        prevC = C
        x += 1
    ax.set_xlim(-0.2, x)
    ax.set_ylim(len(rows) + 3.2, -6.5)
    ax.set_yticks([i + 0.43 for i in range(len(rows))])
    ax.set_yticklabels(rows, fontsize=8)
    for t, rx in zip(ax.get_yticklabels(), rows):
        if rx in H3_ALL:
            t.set_color(OI["verm"] if rx in OXY else OI["black"])
            t.set_fontweight("bold")
    ax.axhline(len(H3_ALL) - 0.07, color=OI["black"], lw=0.6)
    ax.set_xticks([xx + 0.46 for xx in xs])
    ax.set_xticklabels([f"{c[0]} {'P' if c[2] == 'primary' else 'V'}" + {"no W": " *", "unpaired": " '"}.get(c[4], "") for c in cols],
                       rotation=90, fontsize=7)
    for C in (36, 37, 39):
        idx = [k for k, c in enumerate(cols) if c[1] == C]
        mid = (xs[idx[0]] + xs[idx[-1]] + 0.92) / 2
        ax.text(mid, -2.0, f"C = {C}\n(FBA union {len(FBA_UNION[C])})", ha="center", fontsize=7,
                fontweight="bold")
    ax.text(-0.2, len(rows) + 2.6, "confirmed (W) inside the FBA union, per column", fontsize=6.5, va="top")
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.legend(handles=[Patch(color=FAMC["primary"], label="confirmed (W), primary TFA (δ = 0)"),
                       Patch(color=FAMC["debris0"], label="confirmed (W), debris0"),
                       Patch(fc="white", ec="#CCCCCC", label="in the certified FBA union, not confirmed (U, not excluded)"),
                       Patch(fc="#DDDDDD", hatch="////", label="outside the certified FBA union at this C (Q, FBA)"),
                       Patch(color=XC, label="certified excluded (Q) at this C: P by earlier direct queries (C = 36, 37);\n"
                                             "V by the fixed-support diagnostic (C = 36)")],
              loc="upper center", bbox_to_anchor=(0.45, -0.085), ncol=2, frameon=False, fontsize=6.5,
              title="* run with no W witness (censored); ' unpaired debris0 run (C36_s1_B)", title_fontsize=6.5)
    ax.set_title("b  Reactions confirmed under TFA (δ = 0) per run (all runs censored: inner sets only)\n"
                 "    bold = not confirmed under primary TFA at some C (H3 list); red = O2t / CYTBD / NADH16; "
                 "P = primary, V = debris0", loc="left", fontsize=8)
    save(fig, "figb_debris0_confirmed_reactions")


# (c) time to first witness and cost decomposition per matched pair ----------------------------
COMPS = [("construction", OI["grey"], "construction"), ("discovery_solving", OI["blue"], "discovery / enumeration solving"),
         ("filter_solving", OI["orange"], "B filter solving"), ("witness_validation", OI["green"], "witness validation"),
         ("qualification_solving", OI["sky"], "qualification solving (z3 worker)"),
         ("proof_production_export", OI["purple"], "proof production + export (cvc5)"),
         ("independent_checking", OI["verm"], "independent proof check (Ethos)"),
         ("unattributed_harness", OI["yellow"], "unattributed runner time")]


def fig_c():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 4.6), gridspec_kw={"width_ratios": [1.45, 1]})
    ylabels, y = [], 0
    for rid in PAIRS:
        d = MP[rid]
        for fam in ("primary", "debris0"):
            left = 0.0
            inf = d[f"inflight_{fam}"]
            for key, c, _ in COMPS:
                v = d.get(f"{key}_wall_{fam}") or 0.0
                if key == "discovery_solving" and inf.get("ended_by") == "z3 unknown (canceled)":
                    v -= inf["sec_lower_bound"]
                a1.barh(y, v, left=left, color=c, height=0.72, lw=0)
                left += v
            if inf.get("sec_lower_bound"):
                a1.barh(y, inf["sec_lower_bound"], left=left, color="white", edgecolor=OI["black"], hatch="xxx",
                        height=0.72, lw=0.4)
                left += inf["sec_lower_bound"]
            wall = d[f"wall_{fam}"]
            if wall - left > 1:
                a1.barh(y, wall - left, left=left, color="#F2F2F2", height=0.72, lw=0)
            a1.annotate("", xy=(wall + 110, y), xytext=(wall, y), arrowprops={"arrowstyle": "->", "lw": 0.7})
            t1 = d[f"time_to_first_W_{fam}"]
            if t1 is not None:
                a1.plot([t1], [y], marker="v", color=FAMC[fam], ms=4.5, mec="black", mew=0.4, zorder=5)
            else:
                a1.text(wall + 130, y, "no W", va="center", fontsize=5.5)
            ylabels.append(f"{rid} {'P' if fam == 'primary' else 'V'}")
            y += 1
        y += 0.5
    ticks = []
    yy = 0
    for _ in PAIRS:
        ticks += [yy, yy + 1]
        yy += 2.5
    a1.set_yticks(ticks)
    a1.set_yticklabels(ylabels, fontsize=5.8)
    a1.invert_yaxis()
    a1.set_xlim(0, 2150)
    a1.axvline(1800, color=OI["black"], lw=0.6, ls="--")
    a1.set_xlabel("wall time (s); every run censored at 1,800 s")
    a1.set_title("wall-time decomposition (lower bounds)", loc="left", fontsize=8)
    # per-query native times
    yl, y = [], 0
    for rid in PAIRS:
        for fam in ("primary", "debris0"):
            q = QT.get(rid, {}).get(fam, {})
            key = "completed_discovery_native_sec" if not rid.endswith("_B") else "extension_native_sec"
            vals = (q.get(key) or {}).get("values") or []
            vals = [max(v, 1e-3) for v in vals]
            a2.scatter(vals, [y] * len(vals), s=6, color=FAMC[fam], alpha=0.55, lw=0)
            inf = MP[rid][f"inflight_{fam}"]
            if inf.get("sec_lower_bound"):
                a2.plot([inf["sec_lower_bound"]], [y], marker=">", ms=5, mfc="white", mec=FAMC[fam], mew=0.9)
            yl.append(f"{rid} {'P' if fam == 'primary' else 'V'}")
            y += 1
        y += 0.5
    a2.set_yticks(ticks)
    a2.set_yticklabels(yl, fontsize=5.8)
    a2.invert_yaxis()
    a2.set_xscale("log")
    a2.set_xlim(8e-4, 4e3)
    a2.set_xlabel("native z3 time per query (s, log)")
    a2.set_title("per query: C, D discovery; B extension", loc="left", fontsize=8)
    handles = [Patch(color=c, label=lab) for _, c, lab in COMPS]
    handles += [Patch(facecolor="white", edgecolor="black", hatch="xxx", label="step in flight at the deadline (lower bound)"),
                Patch(color="#F2F2F2", label="not attributed (killed runs: reconstruction gap)"),
                Line2D([], [], marker="v", ls="", color="grey", mec="black", label="time to first W witness"),
                Line2D([], [], marker="o", ls="", color=FAMC["primary"], label="completed query, primary"),
                Line2D([], [], marker="o", ls="", color=FAMC["debris0"], label="completed query, debris0"),
                Line2D([], [], marker=">", ls="", mfc="white", mec="black", label="in flight at deadline (censored)")]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=5.8, bbox_to_anchor=(0.5, -0.13))
    fig.suptitle("c  Matched pairs (arm, C, seed): primary (P) vs debris0 (V); single runs, n = 1 per cell",
                 x=0.01, ha="left", fontsize=9, fontweight="bold")
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    save(fig, "figc_debris0_time_and_cost")


# (d) water direction and O2t use in TFA W witnesses -----------------------------------------
CATS = [("anaerobic_uptake", OI["blue"], "no O2t, H2Ot uptake"), ("anaerobic_inactive", OI["sky"], "no O2t, H2Ot inactive"),
        ("anaerobic_export", OI["green"], "no O2t, H2Ot export"), ("aerobic_uptake", OI["yellow"], "O2t, H2Ot uptake"),
        ("aerobic_inactive", OI["orange"], "O2t, H2Ot inactive"), ("aerobic_export", OI["verm"], "O2t, H2Ot export")]


def fig_d():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 4.0), gridspec_kw={"width_ratios": [1.5, 1]})
    entries = []
    for rid in PAIRS:
        entries.append((f"{rid} P", WM["primary"].get(rid)))
        entries.append((f"{rid} V", WM["debris0"].get(rid)))
    entries.append(("C36_s1_B V (unpaired)", WM["debris0"].get("C36_s1_B")))
    entries.append(("all primary W records", WM["primary"]["ALL_RECORDS"]))
    entries.append(("all debris0 W records", WM["debris0"]["ALL_RECORDS"]))
    for i, (lab, t) in enumerate(entries):
        n = (t or {}).get("n_records", 0)
        if not n:
            a1.text(0.01, i, "no W witness (censored)", va="center", fontsize=5.5, color=OI["grey"])
            continue
        left = 0.0
        for key, c, _ in CATS:
            v = t[key] / n
            a1.barh(i, v, left=left, color=c, height=0.72, lw=0)
            left += v
        a1.text(1.01, i, f"n = {n}", va="center", fontsize=5.5)
    a1.set_yticks(range(len(entries)))
    a1.set_yticklabels([e[0] for e in entries], fontsize=5.8)
    a1.invert_yaxis()
    a1.set_xlim(0, 1.12)
    a1.set_xlabel("fraction of W witness records")
    a1.set_title("W witnesses by O2t use and H2Ot direction", loc="left", fontsize=8)
    a1.legend(handles=[Patch(color=c, label=lab) for _, c, lab in CATS], loc="upper center",
              bbox_to_anchor=(0.5, -0.2), ncol=3, frameon=False, fontsize=5.8)
    # B: the same FBA supports, in the same order, classified in both families
    bars = []
    for rid, C in (("C36_s0_B", 36), ("C37_s0_B", 37)):
        ct = MP[rid]["B_common_classified_crosstab"]
        n = MP[rid]["B_common_classified_n"]
        pW = sum(v for k, v in ct.items() if k.startswith("primary feasible"))
        pU = n - pW
        vW = sum(v for k, v in ct.items() if k.endswith("debris0 feasible"))
        vU = n - vW
        bars.append((f"C={C} primary", pW, pU, n))
        bars.append((f"C={C} debris0", vW, vU, n))
    for i, (lab, w, u, n) in enumerate(bars):
        a2.barh(i, w, color=OI["green"], height=0.65, lw=0)
        a2.barh(i, u, left=w, color="white", edgecolor=OI["black"], hatch="....", height=0.65, lw=0.4)
        a2.text(n + 2, i, f"{w} W / {u} U", va="center", fontsize=6)
    a2.set_yticks(range(len(bars)))
    a2.set_yticklabels([b[0] for b in bars], fontsize=6.5)
    a2.invert_yaxis()
    a2.set_xlim(0, 150)
    a2.set_xlabel("FBA supports classified in both families\n(first 111 at C = 36; first 28 at C = 37)", fontsize=7)
    a2.set_title("B: same supports, same order", loc="left", fontsize=8)
    a2.legend(handles=[Patch(color=OI["green"], label="W-feasible under TFA"),
                       Patch(facecolor="white", edgecolor="black", hatch="....", label="single-engine z3 UNSAT (U)")],
              loc="upper center", bbox_to_anchor=(0.5, -0.36), ncol=1, frameon=False, fontsize=6)
    fig.suptitle("d  Oxygen use and water direction in TFA (δ = 0) witnesses: primary (P) vs debris0 (V)",
                 x=0.01, ha="left", fontsize=9, fontweight="bold")
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    save(fig, "figd_debris0_water_oxygen")


if __name__ == "__main__":
    fig_a()
    fig_b()
    fig_c()
    fig_d()
    print(sorted(p.name for p in FIG.iterdir()))
