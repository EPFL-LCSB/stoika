#!/usr/bin/env python
"""CENSUS Figure: mechanisms that turn a computational limit into a biological claim.

Claim: named, reproducible mechanisms convert "not found" into "absent"; a
stated rule prevents it.  Each diagnostic runs only on the case that exhibits
it.

Five panels, three mechanisms and the rule that prevents them:

    topology_grouping  mechanism, WRONG OBJECT -- collapsing flux-coupled
                       components into one pool slot makes the master minimise
                       coupled GROUPS, and two of three components are then
                       established falsely
    dense_phi_cut      mechanism, NUMERICAL -- the engine's own warning, run on
                       the cases CENSUS has.  It does not reproduce on them,
                       which is the result this panel reports
    pruned_status      mechanism, INFERENCE -- feasibility of the probe MILP is
                       NON-MONOTONE in the right-hand side of a <= row, so a
                       status read as an absence proof is reporting the row's
                       conditioning, not the biology
    threshold_margin   attribution -- WHY that component: the case's growth
                       threshold separates EX_2dhglcn_e from failure by 0.794 %
                       of its own attainable growth, and the next tightest by
                       8.850 %
    decision_rule      consequence -- the rule that decides the coverage state
                       before a run, read off the code and tested on 312
                       held-out arms

Letter-free: the manifest assigns letters and the grid.
"""

from __future__ import annotations

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib.patches as mpatches  # noqa: E402
import numpy as np  # noqa: E402

from _lib.kit import (  # noqa: E402
    FONT_SIZE_ANNOTATION,
    FONT_SIZE_AXIS_LABEL,
    PUBLICATION_COLORS,
    REPO,
    PanelContext,
    evidence,
    load_json,
    rel,
    setup_axes,
)

# ---------------------------------------------------------------------------
THRESHOLD = evidence("probe_transport", "threshold_precision.json")
DIAG_DIR = evidence("soundness_replay")
DIAG = [
    DIAG_DIR / "scan_probe_diagnosis_EX_2dhglcn_e_seed2.json",
    DIAG_DIR / "scan_probe_diagnosis_EX_glc__D_e_seed1.json",
]
SEED_PANEL = evidence("probe_transport", "t4_scan_seed_panel.tsv")
PILOT = "method_pilot"
T8 = evidence(PILOT, "t8_certified_pilot.json")
DECISION = evidence(PILOT, "decision_rule.json")

SOURCES = [THRESHOLD, *DIAG, SEED_PANEL, T8, DECISION]

BAD = PUBLICATION_COLORS["accent_orange"]
GOOD = PUBLICATION_COLORS["secondary_green"]
BLUE = PUBLICATION_COLORS["substrate"]
INK = "#1F1F1F"

SHORT_ARM = {
    "backbone.maxflip": "backbone maxflip",
    "backbone.probing.two_pass": "probing, two-pass",
}

#: the sweep, ordered by the right-hand side it puts on the parsimony row.
#: "no row" is not a right-hand side at all and sits apart from the ladder.
_LADDER = [
    ("no_parsimony_row", "row\nomitted"),
    ("rhs_p_floor_x1.01", "$P_{\\mathrm{floor}}$\n$\\times 1.01$"),
    ("rhs_1e4", "$10^{4}$"),
    ("rhs_1e6", "$10^{6}$"),
    ("rhs_1e12", "$10^{12}$"),
    ("rhs_as_the_scan_used_it", "row omitted\n(as run)"),
]


def load() -> dict:
    return {
        "threshold": load_json(THRESHOLD),
        "threshold_path": rel(THRESHOLD),
        "diagnoses": [(load_json(p), rel(p)) for p in DIAG],
        "t8": load_json(T8), "t8_path": rel(T8),
        "decision": load_json(DECISION), "decision_path": rel(DECISION),
    }


# ---------------------------------------------------------------------------
# a -- the wrong object
# ---------------------------------------------------------------------------
def _topology_grouping(ax, ctx: PanelContext) -> None:
    """Minimising coupled GROUPS is not minimising counted COMPONENTS.

    Fixture F2 is four reactions with ``J = {a, b, c}``: ``a`` makes the target
    directly, ``b`` makes an intermediate and ``c`` converts it.  The
    inclusion-minimal supports are ``{a}`` and ``{b, c}``; the strict
    minimum-cardinality family is ``{{a}}``, so ``k* = 1`` and ``A* = {a}``.

    ``b`` and ``c`` are flux-coupled -- the intermediate has one producer and
    one consumer -- so ``preprocess_for_enumeration`` collapses them into a
    single pool slot.  The master then minimises the number of active SLOTS, on
    which ``{a}`` and ``{b, c}`` tie, and the merged answer establishes ``b``
    and ``c``: two components the reference proves absent.  ``k*`` is not even
    derivable afterwards, because the ``z*`` it returns is over a pool of two.

    The control is the second arm.  ``backbone.probing.two_pass`` is correct at
    BOTH settings, so this is a property of the arm and the flag together and
    not of the flag alone -- which is why the diagnostic has to name the arm
    that exhibits it.
    """
    d = ctx.data
    origin = d["t8_path"]
    rows = [r for r in d["t8"]["rows"]
            if r.get("block") == "diag_topology_grouping"]
    arms = ["backbone.maxflip", "backbone.probing.two_pass"]
    by = {(r["method_id"], r["topology_grouping"]): r for r in rows}

    ax.set_xlim(-0.05, 2.05)
    ax.set_ylim(len(arms) - 0.40, -1.75)
    ax.axis("off")
    for j, g in enumerate((False, True)):
        ax.text(j + 0.5, -1.30,
                f"topology grouping\n{'ON' if g else 'OFF'}",
                ha="center", va="center", fontsize=4.0, color="#555555",
                linespacing=1.4)

    for i, mid in enumerate(arms):
        for j, g in enumerate((False, True)):
            r = by[(mid, g)]
            wrong = bool(r["false_established"])
            ax.add_patch(mpatches.Rectangle((j + 0.05, i - 0.36), 0.90, 0.72,
                                            fc=BAD if wrong else "#DCE9F5",
                                            ec="#FFFFFF", lw=0.9))
            members = "{a, b, c}" if r["n_a_minus"] == 3 else "{a}"
            ax.text(j + 0.5, i - 0.10, f"$A^{{-}}$ = {members}",
                    ha="center", va="center", fontsize=4.2,
                    color="#FFFFFF" if wrong else "#20476B")
            detail = (f"falsely establishes "
                      f"{', '.join(r['false_established'])}"
                      if wrong else f"$k^{{*}}$ = {r['k_star']}, correct")
            ax.text(j + 0.5, i + 0.16, detail, ha="center", va="center",
                    fontsize=3.5,
                    color="#FFE9E0" if wrong else "#7A7A7A")
            ctx.src.src("topology_grouping", mid, f"grouping={g}",
                        r["n_a_minus"], "|A-|", origin,
                        false_established="; ".join(r["false_established"]),
                        k_star=r["k_star"], n_solves=r["n_solves"],
                        verdict_valid=r["verdict"]["valid"])
        ax.text(-0.08, i, SHORT_ARM.get(mid, mid), ha="right", va="center",
                fontsize=4.0, color=INK)

    ax.text(1.0, len(arms) - 0.05,
            "F2: $J$ = {a, b, c}, $k^{*}$ = 1, $A^{*}$ = {a} by an exhaustive "
            "subset reference.\n$b$ and $c$ are flux-coupled, so the "
            "preprocessing collapses them into one slot",
            ha="center", va="center", fontsize=3.6, color="#555555",
            linespacing=1.5)
    ax.set_title('Topology grouping',
                 fontsize=4.3, loc="left", color="#555555", pad=2)


# ---------------------------------------------------------------------------
# b -- the numerical mechanism that did not reproduce
# ---------------------------------------------------------------------------
def _dense_phi_cut(ax, ctx: PanelContext) -> None:
    """The engine's own warning, run on the cases CENSUS has.

    ``strategy_runners.py`` says the legacy dense flip-forcing cut "can let
    MILP presolve certify a false infeasibility and silently under-count the
    support at biological flux scales".  Run on both biological cases at
    ``sparse_phi`` True and False, it does not: the dense form returns the same
    ``A-`` on the shipped-inputs case and a LARGER one on the carbon case, at
    five times the solves, and both bounds are sound against the reference.

    This panel is a negative result and is here because it defines a boundary.
    The warning is the engine's and is not withdrawn -- it names a flux scale,
    and a 12-exchange uptake problem may simply not reach it.  What is
    established is that the failure mode cannot be exhibited on the cases this
    chapter has, so the chapter must not inherit it as a demonstrated CENSUS
    defect.
    """
    d = ctx.data
    origin = d["t8_path"]
    rows = [r for r in d["t8"]["rows"]
            if r.get("block") == "diag_dense_phi_cut"]
    cases = [("iJN1462_uptake_only", "shipped inputs", 3),
             ("iJN1462_carbon_uptake_only", "carbon sources", 10)]
    by = {(r["case_id"], r["sparse_phi"]): r for r in rows}

    xs = np.arange(len(cases))
    width = 0.34
    for k, (sparse, label, col) in enumerate(
            ((True, "sparse (correct form)", BLUE),
             (False, "dense (the legacy form)", BAD))):
        a_minus = [by[(cid, sparse)]["n_a_minus"] for cid, _l, _r in cases]
        solves = [by[(cid, sparse)]["n_solves"] for cid, _l, _r in cases]
        pos = xs + (k - 0.5) * width
        ax.bar(pos, a_minus, width=width * 0.88, color=col, ec="none",
               label=label, zorder=3)
        for x, v, ns in zip(pos, a_minus, solves, strict=False):
            ax.text(x, v + 0.18, f"{v}\n({ns} solves)", ha="center",
                    va="bottom", fontsize=3.5, color=INK, linespacing=1.3)
        for (cid, _l, _r) in cases:
            r = by[(cid, sparse)]
            ctx.src.src("dense_phi_cut", f"sparse_phi={sparse}", cid,
                        r["n_a_minus"], "|A-|", origin,
                        n_solves=r["n_solves"], n_a_plus=r["n_a_plus"],
                        terminal_state=r["terminal_state"],
                        verdict_valid=r["verdict"]["valid"])
    for i, (_cid, _lab, refv) in enumerate(cases):
        ax.plot([i - 0.42, i + 0.42], [refv, refv], color="#777777", lw=0.8,
                ls=(0, (3, 2)), zorder=4)
        ax.text(i + 0.44, refv, f"$|A^{{*}}|$ = {refv}", va="center",
                fontsize=3.7, color="#777777")

    ax.set_xticks(xs)
    ax.set_xticklabels([lab for _c, lab, _r in cases], fontsize=4.0)
    ax.set_ylabel("$|A^{-}|$  established", fontsize=FONT_SIZE_AXIS_LABEL)
    ax.set_ylim(0, 17.5)
    ax.set_xlim(-0.6, len(cases) - 0.2)
    ax.set_yticks([0, 5, 10])
    ax.tick_params(labelsize=FONT_SIZE_ANNOTATION)
    setup_axes(ax)
    ax.legend(fontsize=3.6, frameon=False, loc="upper left",
              bbox_to_anchor=(-0.02, 1.00), handlelength=0.8,
              labelspacing=0.18, borderpad=0.05, handletextpad=0.3)
    ax.text(-0.55, 13.3,
            "the documented under-count does NOT reproduce here:\n"
            "the dense form found the same or MORE, and every\n"
            "bound stayed sound", ha="left", va="top", fontsize=3.5,
            color=BAD, linespacing=1.55)
    ax.set_title('Dense-cut control',
                 fontsize=4.3, loc="left", color="#555555", pad=2)


# ---------------------------------------------------------------------------
# e -- the rule
# ---------------------------------------------------------------------------
def _decision_rule(ax, ctx: PanelContext) -> None:
    """Which coverage state to expect, decided before the run.

    The rule is read off the code, not fitted: the residual certification pass
    is what converts the unresolved remainder into ``certified_absent``,
    ``per_reaction_scan`` is self-certifying by construction, and every
    ``backbone.*`` runner derives its exclusions from its own probing.  So::

        A+ = J  iff  superset pipeline  AND  certified = False
                     AND  not per_reaction_scan

    It is then tested against every arm this project has recorded and none of
    which was used to state it.  Each bar is one cell of the rule; the number
    on it is how many of those arms had ``A+ = J``, and the rule's prediction
    is the cell's colour.  There is no partial bar, which is the result: the
    coverage state is DECIDED, not estimated.

    What the rule does not predict is cost, which is the instance's business.
    That is the boundary, and it is what the previous panels measure.
    """
    d = ctx.data
    doc = d["decision"]
    origin = d["decision_path"]
    order = ["superset, certified OFF", "superset, certified ON",
             "superset, self-certifying", "not the superset pipeline"]
    cells = doc["cells"]

    y = np.arange(len(order))
    for i, key in enumerate(order):
        c = cells[key]
        frac = c["a_plus_is_everything"] / c["n"]
        predicted = c["predicted_a_plus_is_everything"]
        ax.barh(i, c["n"], height=0.60, color="#EFEFEF", ec="#DDDDDD", lw=0.4,
                zorder=2)
        ax.barh(i, c["a_plus_is_everything"], height=0.60,
                color=BAD if predicted else "#EFEFEF", ec="none", zorder=3)
        ax.text(c["n"] + 3, i,
                f"{c['a_plus_is_everything']} of {c['n']} had $A^{{+}} = J$",
                va="center", fontsize=3.7,
                color=BAD if predicted else "#555555")
        ax.text(2, i + 0.40, f"{len(c['methods'])} method(s), "
                             f"{c['n_wrong']} mispredicted",
                va="center", fontsize=3.3, color="#888888")
        ctx.src.src("decision_rule", key, "a_plus_is_everything",
                    c["a_plus_is_everything"], "n_arms", origin,
                    n=c["n"], predicted=predicted, n_wrong=c["n_wrong"],
                    methods="; ".join(c["methods"]), fraction=round(frac, 4))

    ax.set_yticks(y)
    ax.set_yticklabels(order, fontsize=3.9)
    ax.get_yticklabels()[0].set_color(BAD)
    ax.set_xlabel("recorded arms", fontsize=FONT_SIZE_AXIS_LABEL, labelpad=1.5)
    ax.set_xlim(0, 220)
    ax.set_xticks([0, 50, 100, 150])
    ax.invert_yaxis()
    ax.set_ylim(len(order) - 0.25, -1.95)
    ax.tick_params(axis="x", labelsize=FONT_SIZE_ANNOTATION)
    setup_axes(ax)

    o = doc["overall"]
    srcs = " · ".join(f"{k.replace('_', ' ')} {v['n']}"
                      for k, v in sorted(doc["by_source"].items()))
    ax.text(0, -1.20,
            f"{o['n']} held-out arms — {srcs}\naccuracy {o['accuracy']:.4f}: "
            f"{o['TP']} predicted $A^{{+}} = J$ and had it, {o['TN']} "
            f"predicted bounded and were;\nno false positive, no false "
            f"negative",
            ha="left", va="center", fontsize=3.4, color="#555555",
            linespacing=1.6)
    for src_name, t in doc["by_source"].items():
        ctx.src.src("decision_rule", src_name, "accuracy", t["accuracy"],
                    "accuracy", origin, n=t["n"], TP=t["TP"], TN=t["TN"],
                    FP=t["FP"], FN=t["FN"])
    ax.set_title('Reporting-rule validation',
                 fontsize=4.0, loc="left", color="#555555", pad=2)


# ---------------------------------------------------------------------------
# c -- a status is not a proof, because the status is not stable
# ---------------------------------------------------------------------------
def _pruned_status(ax, ctx: PanelContext) -> None:
    """The same probe, the same model, six right-hand sides on one <= row.

    Each cell is one solve of the probe that asks whether the component can be
    active.  A ``<=`` row with a larger right-hand side constrains strictly
    less, so feasibility can only ever be gained as the ladder moves right --
    and it is not: ``EX_2dhglcn_e`` at seed 2 is infeasible at ``1e6`` and
    feasible again at ``1e12``, while ``EX_glc__D_e`` at seed 1 is feasible at
    ``1e6`` and infeasible at ``1e12``.  Two different probes, the inversion
    one step apart, and both of them impossible if the status meant what it
    says.

    The mechanism is the row itself: 5 858 unit coefficients against a
    right-hand side eight or fourteen decades larger than the quantity it
    bounds.  The lesson the 2026-09 phase drew from this is a rule, not a
    tolerance: a constraint is neutralised by REMOVING it, never by inflating
    its right-hand side.  The first column is the removal, and it agrees with
    the run.
    """
    d = ctx.data
    diagnoses = d["diagnoses"]
    n_rows = len(diagnoses)

    ax.set_xlim(-0.66, len(_LADDER) - 0.34)
    ax.set_ylim(n_rows - 0.38, -0.62)

    for ri, (doc, origin) in enumerate(diagnoses):
        variants = doc["variants"]
        for ci, (key, _label) in enumerate(_LADDER):
            v = variants[key]
            status = str(v["status"])
            reaches = bool(v["reaches_T"])
            if status == "infeasible":
                fc, txt, tc = BAD, "INFEASIBLE", "#FFFFFF"
            elif reaches:
                fc, txt, tc = "#DCE9F5", "feasible", "#20476B"
            else:
                fc, txt, tc = "#F2E3C8", f"{v['objective']:.0f} < T", "#7A5A20"
            ax.add_patch(mpatches.Rectangle(
                (ci - 0.44, ri - 0.34), 0.88, 0.68, fc=fc, ec="#FFFFFF",
                lw=0.9))
            ax.text(ci, ri, txt, ha="center", va="center",
                    fontsize=3.9 if len(txt) > 8 else 4.4, color=tc)
            ctx.src.src("pruned_status", doc["component"], key,
                        0 if status == "infeasible" else 1,
                        "probe_feasible", origin,
                        seed=doc["seed"], solver_status=status,
                        parsimony_row_rhs=v["parsimony_row_rhs"],
                        n_terms_in_row=v["n_terms_in_row"],
                        objective=v["objective"], target_T=v["target_T"])
        ax.text(-0.56, ri - 0.09, doc["component"], ha="right", va="center",
                fontsize=4.5, color=INK, family="monospace")
        ax.text(-0.56, ri + 0.15, f"seed {doc['seed']}", ha="right",
                va="center", fontsize=3.9, color="#888888")

    ax.set_xticks(range(len(_LADDER)))
    ax.set_xticklabels([lbl for _k, lbl in _LADDER], fontsize=4.2,
                       linespacing=1.2)
    ax.set_yticks([])
    ax.set_xlabel("right-hand side of the parsimony row "
                  "(5 858 unit coefficients), loosening to the right",
                  fontsize=4.7, labelpad=2.0)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)

    ax.set_title(
        'Pruned stopping states',
        fontsize=4.4, loc="left", color=BAD, linespacing=1.6, pad=4)


# ---------------------------------------------------------------------------
# d -- why that component
# ---------------------------------------------------------------------------
def _threshold_margin(ax, ctx: PanelContext) -> None:
    """All twelve carbon sources against the case's own growth threshold.

    The case asks which single source supports growth at
    ``0.1 * mu_ref = 0.5542 / h``.  Ten do; the answer is a union of ten and
    ``k* = 1``.  ``EX_2dhglcn_e`` clears the bar by 0.794 % of the growth it
    attains alone, and the next tightest member by 8.850 % -- an order of
    magnitude of headroom between the first member and the second.

    That is the attribution: the component the scan falsely excludes is not an
    arbitrary one.  It is the member whose membership rests on the smallest
    margin in the case, so a probe whose feasibility is decided at the third
    decimal will decide THIS one wrongly first.

    The margin is expressed against each component's OWN attainable growth.
    The same headroom is a different number against the threshold (408.6 %
    for the widest, 1.4 % for the tightest) or against ``mu_ref``; the file
    carries all three and the denominator is stated because the '0.79 %'
    quoted on 2026-09-14 was this one.
    """
    d = ctx.data
    doc = d["threshold"]
    origin = d["threshold_path"]
    rows = sorted(doc["per_component"],
                  key=lambda r: r["margin_pct_of_own_growth"])
    y = np.arange(len(rows))
    vals = [r["margin_pct_of_own_growth"] for r in rows]
    cols = [BLUE if r["in_exact_union"] else "#C9C9C9" for r in rows]

    ax.barh(y, vals, height=0.62, color=cols, ec="none", zorder=3)
    ax.axvline(0.0, color=INK, lw=0.7, zorder=4)
    for i, r in enumerate(rows):
        v = r["margin_pct_of_own_growth"]
        ax.text(v + (1.6 if v >= 0 else -1.6), i, f"{v:+.2f}",
                va="center", ha="left" if v >= 0 else "right",
                fontsize=3.7, color=INK)
        ctx.src.src("threshold_margin", r["exchange_id"], "margin_pct_own_growth",
                    round(v, 4), "margin % of own growth", origin,
                    growth_alone=r["growth_alone"],
                    threshold=r["threshold"],
                    in_exact_union=r["in_exact_union"],
                    meets_requirement_alone=r["meets_requirement_alone"],
                    margin_pct_of_threshold=r["margin_pct_of_threshold"])

    ax.set_yticks(y)
    ax.set_yticklabels([r["exchange_id"] for r in rows], fontsize=4.1,
                       family="monospace")
    tightest = next(r for r in rows if r["in_exact_union"])
    for tick, r in zip(ax.get_yticklabels(), rows, strict=False):
        if r["exchange_id"] == tightest["exchange_id"]:
            tick.set_color(BAD)
    ax.set_xlabel("growth margin over the case threshold, "
                  "as % of the component's own attainable growth",
                  fontsize=4.7, labelpad=2.0)
    ax.set_xlim(-118, 118)
    ax.tick_params(axis="x", labelsize=FONT_SIZE_ANNOTATION)
    setup_axes(ax)

    second = [r for r in rows if r["in_exact_union"]][1]
    ax.annotate(
        f"the member the scan falsely excludes\nclears by "
        f"{tightest['margin_pct_of_own_growth']:.3f} %; the next\n"
        f"tightest, {second['exchange_id']}, by "
        f"{second['margin_pct_of_own_growth']:.3f} %",
        xy=(tightest["margin_pct_of_own_growth"] + 1.5,
            rows.index(tightest)),
        xytext=(-97, 2.4),
        fontsize=3.8, color=BAD, linespacing=1.55, va="center",
        arrowprops=dict(arrowstyle="-|>", lw=0.5, color=BAD,
                        shrinkA=2, shrinkB=2,
                        connectionstyle="arc3,rad=-0.30"))

    handles = [
        mpatches.Patch(fc=BLUE, ec="none",
                       label=f"in the exact $A^{{*}}$ "
                             f"({sum(r['in_exact_union'] for r in rows)} of "
                             f"{len(rows)})"),
        mpatches.Patch(fc="#C9C9C9", ec="none",
                       label="below the threshold alone"),
    ]
    ax.legend(handles=handles, fontsize=3.7, frameon=False, ncol=2,
              loc="upper center", bbox_to_anchor=(0.5, 1.09),
              handlelength=0.8, columnspacing=0.9, labelspacing=0.18,
              borderpad=0.05, handletextpad=0.3)
    ax.set_title(
        'Growth-threshold margins',
        fontsize=4.3, loc="left", color="#555555", pad=11)


# ---------------------------------------------------------------------------
PANELS = {
    "topology_grouping": _topology_grouping,
    "dense_phi_cut": _dense_phi_cut,
    "pruned_status": _pruned_status,
    "threshold_margin": _threshold_margin,
    "decision_rule": _decision_rule,
}
