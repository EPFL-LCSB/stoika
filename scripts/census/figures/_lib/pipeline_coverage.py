#!/usr/bin/env python
"""CENSUS Figure: coverage is a property of the pipeline, not of the strategy.

Claim: what a method can report is separate from whether its completeness claim
is evidenced, and the thing that decides an outer bound is the pipeline it runs
in rather than the algorithm inside it.

    registry_roles    setup -- the 30 candidates by role, and which of them the
                      2026-09 registry contained
    eligibility       principal comparison -- what each arm reports natively,
                      what its public result exposes, and whether its
                      completeness claim is evidenced on every arm it ran
    certified_switch  THE DECISIVE PANEL -- the same arms, the same cases, the
                      same shared context, with the residual certification pass
                      off and on
    converged_by      mechanism -- what the arms stopped ON, beside the
                      effective cap that bounds what a seeder can pay
    bounds_agreement  boundary -- agreement is not redundancy: which arms
                      returned identical bounds, and the zero-supports caveat
                      that makes "same answer" a weaker statement than it reads

Letter-free: the manifest assigns letters and the grid.
"""

from __future__ import annotations

from collections import defaultdict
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
    load_tsv,
    rel,
    setup_axes,
)

PHASE = "probe_transport"
PILOT = "method_pilot"
CANDIDATES = evidence(PHASE, "strategy_candidates_v2.json")
ELIGIBILITY = evidence(PHASE, "t4_eligibility_matrix.tsv")
CERT_AUDIT = evidence(PHASE, "certified_flag_audit.json")
TERMINAL = evidence(PHASE, "terminal_states.json")
REDUNDANCY = evidence(PHASE, "redundancy_check.json")
SUPPORTS_SEM = evidence(PHASE, "supports_semantics.json")
T3 = evidence(PILOT, "t3_calibration.json")
T8 = evidence(PILOT, "t8_certified_pilot.json")

SOURCES = [CANDIDATES, ELIGIBILITY, CERT_AUDIT, TERMINAL, REDUNDANCY,
           SUPPORTS_SEM, T3, T8]

BAD = PUBLICATION_COLORS["accent_orange"]
GOOD = PUBLICATION_COLORS["secondary_green"]
BLUE = PUBLICATION_COLORS["substrate"]
TEAL = PUBLICATION_COLORS["secondary_teal"]
PURPLE = PUBLICATION_COLORS["secondary_purple"]
INK = "#1F1F1F"

ROLE_COLOUR = {
    "union_closer": BLUE, "union_discovery": TEAL, "partition": PURPLE,
    "family_enumerator": GOOD, "single_witness": "#9E9E9E",
    "AXIS": "#C9C9C9", "DIAGNOSTIC": BAD, "unavailable": "#E0E0E0",
}
ROLE_ORDER = ["union_closer", "union_discovery", "partition",
              "family_enumerator", "single_witness", "AXIS", "DIAGNOSTIC",
              "unavailable"]
ROLE_LABEL = {
    "union_closer": "union closure", "union_discovery": "union discovery",
    "partition": "partition", "family_enumerator": "family enumeration",
    "single_witness": "single witness", "AXIS": "axis (a parameterisation)",
    "DIAGNOSTIC": "diagnostic (a failure mode)", "unavailable": "unavailable",
}
SHORT = {
    "superset.per_reaction_scan": "per-reaction scan",
    "superset.maxflip": "maxflip",
    "superset.max_coverage": "max coverage",
    "superset.expansion": "expansion",
    "superset.convergence_kbest": "convergence k-best",
    "superset.exhaustive_enumeration": "exhaustive enum.",
    "backbone.probing.two_pass": "probing, two-pass",
    "backbone.probing.proof_first_concurrent": "probing, proof-first",
    "backbone.maxflip": "backbone maxflip",
    "backbone.maxflip.concurrent4": "backbone maxflip ×4",
    "backbone.hybrid_lprefix_probe": "hybrid L-prefix",
    "backbone.hybrid_maxflip_probe": "hybrid maxflip",
    "census.family_enumeration": "family enumeration",
}


def load() -> dict:
    return {
        "candidates": load_json(CANDIDATES),
        "candidates_path": rel(CANDIDATES),
        "eligibility": load_tsv(ELIGIBILITY),
        "eligibility_path": rel(ELIGIBILITY),
        "cert_audit": load_json(CERT_AUDIT),
        "cert_audit_path": rel(CERT_AUDIT),
        "terminal": load_json(TERMINAL),
        "terminal_path": rel(TERMINAL),
        "redundancy": load_json(REDUNDANCY),
        "redundancy_path": rel(REDUNDANCY),
        "supports_sem": load_json(SUPPORTS_SEM),
        "supports_sem_path": rel(SUPPORTS_SEM),
        "t3": load_json(T3), "t3_path": rel(T3),
        "t8": load_json(T8), "t8_path": rel(T8),
    }


# ---------------------------------------------------------------------------
# a -- the registry, by role
# ---------------------------------------------------------------------------
def _registry_roles(ax, ctx: PanelContext) -> None:
    """Thirty candidates, and what each kind of answer is.

    The bar is split at the 2026-09 registry: the solid part is what was
    available then, the hatched part what the model-reduction workflow audit and this phase
    added.  The one number the chapter turns on is the solid part of the
    family-enumeration bar, which is zero.
    """
    d = ctx.data
    cand = d["candidates"]
    origin = d["candidates_path"]
    rows = cand["rows"]
    in_reg = defaultdict(int)
    total = defaultdict(int)
    for r in rows:
        total[r["role"]] += 1
        if r["in_2026_09_registry"] == "yes":
            in_reg[r["role"]] += 1

    y = np.arange(len(ROLE_ORDER))
    for i, role in enumerate(ROLE_ORDER):
        n_reg, n_tot = in_reg[role], total[role]
        col = ROLE_COLOUR[role]
        ax.barh(i, n_reg, height=0.62, color=col, ec="none", zorder=3)
        ax.barh(i, n_tot - n_reg, left=n_reg, height=0.62, color=col,
                alpha=0.30, ec=col, lw=0.4, hatch="///", zorder=3)
        label = f"{n_reg} + {n_tot - n_reg}" if n_tot > n_reg else str(n_reg)
        ax.text(n_tot + 0.25, i, label, va="center", fontsize=4.4,
                color=BAD if (role == "family_enumerator" and n_reg == 0)
                else INK,
                fontweight="bold" if (role == "family_enumerator"
                                      and n_reg == 0) else "normal")
        ctx.src.src("registry_roles", role, ROLE_LABEL[role], n_tot,
                    "n_candidates", origin, n_in_2026_09_registry=n_reg)

    ax.set_yticks(y)
    ax.set_yticklabels([ROLE_LABEL[r] for r in ROLE_ORDER], fontsize=4.3)
    for tick, role in zip(ax.get_yticklabels(), ROLE_ORDER, strict=False):
        tick.set_color(ROLE_COLOUR[role] if role in ("union_closer",
                                                     "union_discovery",
                                                     "partition",
                                                     "family_enumerator")
                       else "#666666")
    ax.set_xlabel("candidate arms", fontsize=FONT_SIZE_AXIS_LABEL, labelpad=1.5)
    ax.set_xlim(0, 9.6)
    ax.set_xticks(range(0, 10, 2))
    ax.invert_yaxis()
    ax.tick_params(axis="x", labelsize=FONT_SIZE_ANNOTATION)
    setup_axes(ax)
    ax.annotate("no family enumerator\nin the 2026-09 registry",
                xy=(0.12, ROLE_ORDER.index("family_enumerator")),
                xytext=(3.1, ROLE_ORDER.index("family_enumerator") + 1.35),
                fontsize=4.2, color=BAD, linespacing=1.4,
                arrowprops=dict(arrowstyle="-|>", lw=0.5, color=BAD,
                                shrinkA=1, shrinkB=2))
    ax.set_title('Strategy roles',
                 fontsize=4.3, loc="left", color="#555555", pad=2)


# ---------------------------------------------------------------------------
# b -- what each arm reports, and whether its claim is evidenced
# ---------------------------------------------------------------------------
_REPORT_FILL = {
    "per-component classification": BLUE,
    "union discovery": TEAL,
    "partition": PURPLE,
    "unavailable": "#E0E0E0",
}


def _eligibility(ax, ctx: PanelContext) -> None:
    """Native answer, exposed answer, and whether the claim is evidenced.

    The three columns were one column until the 2026-09-22 review: ``reports``
    ran together what an algorithm COMPUTES and what its public result object
    CARRIES OUT.  ``superset.maxflip`` computes a partition and exposes a union
    entry with the partition sizes in metadata; reading the exposed object as
    the native one is how a union came to be recorded as a support on 36 arms.

    ``claim evidenced`` is true only when EVERY arm of that method terminated
    in a state that licenses its completeness claim.  One arm short makes the
    method's union a lower bound, not a blemish on an otherwise complete
    result.
    """
    d = ctx.data
    origin = d["eligibility_path"]
    rows = [r for r in d["eligibility"] if int(r["arms_ran"]) > 0]
    rows.sort(key=lambda r: (r["reports_native"], r["method_id"]))

    ax.set_xlim(-0.04, 3.32)
    ax.set_ylim(len(rows) + 1.35, -2.10)
    ax.axis("off")
    heads = ["computes", "exposes", "claim evidenced\non every arm"]
    for j, h in enumerate(heads):
        ax.text(j + 0.5, -1.35, h, ha="center", va="center", fontsize=3.5,
                color="#555555", linespacing=1.45)

    for i, r in enumerate(rows):
        native, exposed = r["reports_native"], r["reports_exposed"]
        ev = r["completeness_claim_evidenced"] == "True"
        elig = r["eligibility"]
        for j, (txt, fill) in enumerate((
                (native, _REPORT_FILL.get(native, "#EEEEEE")),
                (exposed.split(" (")[0], _REPORT_FILL.get(
                    exposed.split(" (")[0], "#EEEEEE")),
        )):
            ax.add_patch(mpatches.Rectangle((j + 0.05, i - 0.34), 0.90, 0.68,
                                            fc=fill, ec="#FFFFFF", lw=0.8))
            short = {"per-component classification": "classification",
                     "union + support witnesses": "union + witnesses",
                     "union + exclusions": "union + exclusions",
                     "union entry": "union entry"}.get(txt, txt)
            ax.text(j + 0.5, i, short, ha="center", va="center",
                    fontsize=3.4 if len(short) > 14 else 3.9,
                    color="#FFFFFF" if fill in (BLUE, TEAL, PURPLE) else "#777777")
        ax.add_patch(mpatches.Rectangle((2.05, i - 0.34), 0.90, 0.68,
                                        fc=GOOD if ev else "#F4DCCF",
                                        ec="#FFFFFF", lw=0.8))
        ax.text(2.50, i, "yes" if ev else "no", ha="center", va="center",
                fontsize=4.2, color="#FFFFFF" if ev else BAD)
        ax.text(-0.10, i, SHORT.get(r["method_id"], r["method_id"]),
                ha="right", va="center", fontsize=3.9,
                color=BAD if elig == "quarantined" else INK)
        if elig == "quarantined":
            ax.text(3.06, i, "Q", ha="center", va="center", fontsize=4.0,
                    color=BAD, fontweight="bold")
        ctx.src.src("eligibility", r["method_id"], "reports_native", native,
                    "computes", origin, reports_exposed=exposed,
                    claim_evidenced=ev, eligibility=elig,
                    arms_ran=int(r["arms_ran"]),
                    ambiguous_stop_arms=int(r["ambiguous_stop_arms"]))

    ax.text(1.5, len(rows) + 0.75,
            "computing a partition and EXPOSING a union entry is how a union\n"
            "became a support on 36 arms.  Q = quarantined",
            ha="center", va="center", fontsize=3.6, color="#555555",
            linespacing=1.5)
    ax.set_title('Eligible conclusions',
                 fontsize=4.3, loc="left", color="#555555", pad=2)


# ---------------------------------------------------------------------------
# c -- the decisive panel
# ---------------------------------------------------------------------------
def _certified_switch(ax, ctx: PanelContext) -> None:
    """The residual certification pass, off and on, on the identical case.

    Each pair is one arm on one case, at ``certified=False`` then ``True``,
    over the same seed and the same shared Stage-1-3 context, so exactly one
    thing differs.  The grey band is the reference ``|A*|`` and the thin line
    is ``|J|``.

    At off, every superset arm reports ``A+ = |J|`` and excludes nothing.  At
    on, every one of them reports ``A+`` equal to the reference exactly.  The
    pass also DISCOVERS: several arms' ``A-`` rises as well, which is why it is
    budgeted computation and not a relabelling of what was already known.
    """
    d = ctx.data
    origin = d["t8_path"]
    rows = [r for r in d["t8"]["rows"]
            if r.get("block") == "certified_control"
            and r.get("certified") is not None]
    cases = ["iJN1462_uptake_only", "iJN1462_carbon_uptake_only"]
    case_label = {"iJN1462_uptake_only": "shipped inputs",
                  "iJN1462_carbon_uptake_only": "carbon sources"}
    methods = [m for m in ("superset.expansion", "superset.max_coverage",
                           "superset.maxflip", "superset.convergence_kbest",
                           "superset.exhaustive_enumeration")]
    by = {(r["case_id"], r["method_id"], r["certified"]): r for r in rows}
    ref = {}
    for r in d["t8"]["rows"]:
        if r.get("block") == "family_on_biology":
            ref[r["case_id"]] = r["n_a_minus"]

    x = 0
    ticks, labels, boundaries = [], [], []
    for ci, cid in enumerate(cases):
        n_j = 12
        start = x
        for mid in methods:
            off, on = by[(cid, mid, False)], by[(cid, mid, True)]
            # The bar is |A+|; the dot on it is |A-|.  A span from A- to A+
            # vanishes when the bracket closes, which is exactly the case the
            # panel exists to show.
            ax.bar(x - 0.19, off["n_a_plus"], width=0.34, color="#C7C7C7",
                   ec="none", zorder=2)
            ax.bar(x + 0.19, on["n_a_plus"], width=0.34, color=GOOD,
                   ec="none", zorder=2)
            ax.plot([x - 0.19], [off["n_a_minus"]], marker="o", ms=2.2,
                    mfc=INK, mec="#FFFFFF", mew=0.3, zorder=5)
            ax.plot([x + 0.19], [on["n_a_minus"]], marker="o", ms=2.2,
                    mfc=INK, mec="#FFFFFF", mew=0.3, zorder=5)
            ax.text(x, off["n_a_plus"] + 0.35,
                    f"−{off['n_a_plus'] - on['n_a_plus']}", ha="center",
                    va="bottom", fontsize=3.6, color=GOOD)
            ticks.append(x)
            labels.append(SHORT[mid])
            ctx.src.bracket("certified_switch", f"{mid}@{cid}", "certified=off",
                            a_minus=off["n_a_minus"], a_plus=off["n_a_plus"],
                            origin=origin, n_excluded=off["n_excluded"],
                            n_solves=off["n_solves"])
            ctx.src.bracket("certified_switch", f"{mid}@{cid}", "certified=on",
                            a_minus=on["n_a_minus"], a_plus=on["n_a_plus"],
                            origin=origin, n_excluded=on["n_excluded"],
                            n_solves=on["n_solves"])
            x += 1
        ax.plot([start - 0.45, x - 0.55], [n_j, n_j], color="#DDDDDD", lw=0.6,
                zorder=0)
        ax.add_patch(mpatches.Rectangle(
            (start - 0.45, ref[cid] - 0.16), (x - 0.55) - (start - 0.45), 0.32,
            fc="#BFBFBF", ec="none", zorder=1))
        boundaries.append((start + x - 1) / 2)
        if ci == 0:
            x += 0.6
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels, fontsize=3.7, rotation=38, ha="right")
    ax.set_ylabel("counted components", fontsize=FONT_SIZE_AXIS_LABEL)
    ax.set_ylim(0, 15.2)
    ax.set_yticks([0, 3, 6, 9, 12])
    ax.tick_params(labelsize=FONT_SIZE_ANNOTATION)
    setup_axes(ax)
    for bx, cid in zip(boundaries, cases, strict=False):
        ax.text(bx, 14.3, f"iJN1462 {case_label[cid]}  ·  $|A^{{*}}|$ = "
                          f"{ref[cid]}", ha="center", va="center",
                fontsize=4.0, color="#555555")
    handles = [
        mpatches.Patch(fc="#C7C7C7", ec="none", label="$|A^{+}|$ certified OFF"),
        mpatches.Patch(fc=GOOD, ec="none", label="$|A^{+}|$ certified ON"),
        __import__("matplotlib").lines.Line2D(
            [], [], marker="o", ls="", ms=2.6, mfc=INK, mec="none",
            label="$|A^{-}|$"),
        mpatches.Patch(fc="#BFBFBF", ec="none", label="reference $|A^{*}|$"),
    ]
    ax.legend(handles=handles, fontsize=4.0, frameon=False, ncol=3,
              loc="upper center", bbox_to_anchor=(0.5, 1.13),
              handlelength=0.9, columnspacing=1.0, handletextpad=0.4,
              borderpad=0.05)
    ax.set_title('Residual verification',
                 fontsize=4.0, loc="left", color="#777777", pad=13)


# ---------------------------------------------------------------------------
# d -- what the arms stopped on, and what bounded them
# ---------------------------------------------------------------------------
def _converged_by(ax, ctx: PanelContext) -> None:
    """The stopping states of the 252 replay arms, and the cap behind them.

    ``ambiguous_stop:cutoff`` is the label this project introduced where the
    engine wrote ``polytope_exhausted`` regardless of why the loop stopped.
    The inset states the bound that actually binds a seeder: ``K_EFFECTIVE =
    min(K, 2|J|, k_hard_cap)``, so a requested ``K`` of 10⁹ buys 2|J| and no
    more, and a cell narrower than that would measure the budget.
    """
    d = ctx.data
    origin = d["terminal_path"]
    counts = dict(d["terminal"]["terminal_state_counts"])
    order = ["proven_complete", "maxflip_proven_complete", "scan_complete",
             "polytope_exhausted", "max_coverage_zero", "convergence",
             "ambiguous_stop:cutoff"]
    col = {"proven_complete": BLUE, "maxflip_proven_complete": BLUE,
           "scan_complete": BLUE, "polytope_exhausted": GOOD,
           "max_coverage_zero": "#E6B25A", "convergence": "#E6B25A",
           "ambiguous_stop:cutoff": BAD}
    y = np.arange(len(order))
    vals = [counts.get(k, 0) for k in order]
    ax.barh(y, vals, height=0.58, color=[col[k] for k in order], ec="none",
            zorder=3)
    for i, (k, v) in enumerate(zip(order, vals, strict=False)):
        ax.text(v + 2.2, i, str(v), va="center", fontsize=4.2,
                color=BAD if k.startswith("ambiguous") else INK)
        ctx.src.src("converged_by", k, "n_arms", v, "n_arms", origin)
    ax.set_yticks(y)
    ax.set_yticklabels([k.replace("_", " ") for k in order], fontsize=3.8,
                       family="monospace")
    ax.get_yticklabels()[-1].set_color(BAD)
    ax.set_xlabel(f"arms of {sum(counts.values())}",
                  fontsize=FONT_SIZE_AXIS_LABEL, labelpad=1.5)
    ax.set_xlim(0, 168)
    ax.set_xticks([0, 50, 100, 150])
    ax.invert_yaxis()
    ax.set_ylim(len(order) - 0.3, -1.35)
    ax.tick_params(axis="x", labelsize=FONT_SIZE_ANNOTATION)
    setup_axes(ax)

    # the effective cap, from the pilot's own plan
    cells = d["t3"]["plan"]["cells"]
    caps = sorted({(c["n_counted"], c["effective_cap_2J"]) for c in cells})
    txt = " · ".join(f"$|J|$={j} → {cap}" for j, cap in caps)
    ax.text(0, -1.05,
            f"$K_{{\\mathrm{{EFFECTIVE}}}} = \\min(K,\\,2|J|,\\,k_{{\\rm hard}})$ "
            f"— requested $K = 10^{{9}}$ buys: {txt}",
            ha="left", va="center", fontsize=3.7, color="#555555")
    for j, cap in caps:
        ctx.src.src("converged_by", "effective_cap", j, cap, "K_EFFECTIVE",
                    d["t3_path"], requested_K="10**9")
    ax.set_title('Stopping criteria',
                 fontsize=4.3, loc="left", color="#555555", pad=2)


# ---------------------------------------------------------------------------
# e -- agreement is not redundancy
# ---------------------------------------------------------------------------
def _bounds_agreement(ax, ctx: PanelContext) -> None:
    """Which arms returned identical bounds, and what that does not mean.

    The first draft of the selection memo cut five of six backbone arms on the
    strength of a redundancy signature that included "same supports".  All six
    report ZERO supports, so that component was vacuous and the finding is only
    that they agreed on the bounds they reported.  Two of them share
    ``persistent_variable_scan`` outright, so one pair is not two constructions
    at all.  The costs differ 2.4×, which is the reason to retain rather than
    cut.
    """
    d = ctx.data
    red = d["redundancy"]
    sem = d["supports_sem"]
    origin = d["redundancy_path"]

    pairs = [p for p in red["identical_pairs"]
             if p["a"].startswith("backbone") and p["b"].startswith("backbone")]
    members = sorted({m for p in pairs for m in (p["a"], p["b"])})
    n = len(members)
    idx = {m: i for i, m in enumerate(members)}
    ident = {(idx[p["a"]], idx[p["b"]]) for p in pairs}

    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(n - 0.5, -0.5)
    for i in range(n):
        for j in range(n):
            if i == j:
                fc = "#F2F2F2"
            elif (min(i, j), max(i, j)) in ident or (i, j) in ident \
                    or (j, i) in ident:
                fc = GOOD
            else:
                fc = "#FFFFFF"
            ax.add_patch(mpatches.Rectangle((j - 0.46, i - 0.46), 0.92, 0.92,
                                            fc=fc, ec="#DDDDDD", lw=0.4))
    shares = ("backbone.probing.two_pass", "superset.per_reaction_scan")
    for p in pairs:
        ctx.src.src("bounds_agreement", f"{p['a']}|{p['b']}", "rows_identical",
                    p["rows_identical"], "n_rows", origin, rows=p["rows"])

    ax.set_xticks(range(n))
    ax.set_xticklabels([SHORT.get(m, m) for m in members], fontsize=3.2,
                       rotation=40, ha="right")
    ax.set_yticks(range(n))
    ax.set_yticklabels([SHORT.get(m, m) for m in members], fontsize=3.4)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)

    zero_sup = [m for m in members
                if (sem["per_method"].get(m) or {}).get("arms_with_supports", 0) == 0]
    ax.set_ylim(n + 0.4, -3.45)
    ax.text(-0.5, -0.75,
            f"green = identical $A^{{-}}$, $A^{{+}}$ and terminal state on all "
            f"{pairs[0]['rows']} rows.\nAll {len(zero_sup)} report ZERO "
            f"supports, so 'same answer' is agreement on BOUNDS;\n"
            f"and {SHORT[shares[0]]} shares persistent_variable_scan with the "
            f"quarantined scan",
            ha="left", va="bottom", fontsize=3.5, color="#555555",
            linespacing=1.55)
    ctx.src.src("bounds_agreement", "supports_caveat", "arms_with_supports", 0,
                "n_arms", d["supports_sem_path"],
                methods="; ".join(zero_sup))
    ax.set_title('Agreement with references',
                 fontsize=4.3, loc="left", color="#555555", pad=2)


# ---------------------------------------------------------------------------
PANELS = {
    "registry_roles": _registry_roles,
    "eligibility": _eligibility,
    "certified_switch": _certified_switch,
    "converged_by": _converged_by,
    "bounds_agreement": _bounds_agreement,
}
