#!/usr/bin/env python
"""CENSUS method schematic, on an exhaustible toy family.

Setup, not a claim.  Four panels, each a different part of one statement --
*CENSUS bounds the union of all networks within a reaction budget, and only
checked evidence moves a bound*:

    toy_family      the object: fixture F1 has 16 minimum networks (k* = 4)
                    but their union A(4) holds 8 of its 9 counted reactions;
                    the ninth is a blocked decoy in no network
    bound_traces    the inner set A- and outer set A+ against solver calls for
                    enumeration (17 calls), membership queries (6) and CENSUS
                    expansion (3) -- all three close at |A(4)| = 8
    evidence_gate   which evidence may move a bound: an exactly audited point
                    adds to A-, a doubly-UNSAT and proof-checked refutation
                    removes from A+, anything else leaves the reaction
                    unresolved
    budget_nesting  why an uncertain minimum still gives valid bounds:
                    H_{L+m} within H_{k*+m} within H_{U+m}

The toy and trace panels read the recorded F1 controls
(``results/census/first_figures/exact_reference/exact_controls.json``); the evidence and size examples
are schematics that draw no recorded number.  The 2026-09-29 version of this
figure (the strict-minimum union A* and an internal strategy inventory) is in
``figures/census/fig1_inputs/``.

The panels are letter-free.  ``figures/census/manifest.yaml`` assigns the
letters and the geometry; nothing here knows which figure the panels land in.
"""

from __future__ import annotations

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib.patches as mpatches  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

from _lib.kit import (  # noqa: E402
    CENSUS_STATES,
    INK,
    OUTLINE,
    PT,
    REPO,
    UNRESOLVED_FILL,
    PanelContext,
    load_json,
    mm_axes,
    rel,
    style_axes,
)

# ---------------------------------------------------------------------------
# sources
# ---------------------------------------------------------------------------
EXACT_CONTROLS = REPO / "results/census/first_figures/exact_reference/exact_controls.json"
SOURCES = [EXACT_CONTROLS]

FIXTURE = "f1_alternative_combinations"
GREY_TEXT = "#4D4D4D"
CELL_ON = "#4D4D4D"
CELL_OFF = "#F2F2F2"

#: the three comparators panel b draws, in the order of the panels
_METHODS = [
    ("ref.enumeration", "Enumeration"),
    ("ref.direct_membership", "Reaction tests"),
    ("ref.batched_discovery", "CENSUS"),
]


def load() -> dict:
    controls = load_json(EXACT_CONTROLS)
    fx = next(f for f in controls["fixtures"] if f["fixture"] == FIXTURE)
    sr = fx["subset_reference"]
    # the numbers the schematic states, checked against the recorded truth
    assert sr["k_star"] == 4 and sr["family_size"] == 16, sr
    assert len(sr["union"]) == 8 and len(fx["counted"]) == 9, sr
    assert fx["analytic_agreement_all"] and fx["k_star_two_routes_agree"]
    return {"fixture": fx, "path": rel(EXACT_CONTROLS)}


def _box(ax, x, y, w, h, text, *, fc="#FFFFFF", ec=OUTLINE, tc=INK,
         fontsize=PT.BODY, lw=0.6, ls="-", weight="normal"):
    ax.add_patch(mpatches.FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2",
        fc=fc, ec=ec, lw=lw, ls=ls, mutation_aspect=1))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
            fontsize=fontsize, color=tc, linespacing=1.25, fontweight=weight)


def _arrow(ax, x0, y0, x1, y1, *, ls="-", color=INK, lw=0.8):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", lw=lw, color=color,
                                linestyle=ls, shrinkA=0, shrinkB=0,
                                mutation_scale=7))


# ---------------------------------------------------------------------------
# a -- many networks, small union
# ---------------------------------------------------------------------------
def _toy_family(ax, ctx: PanelContext) -> None:
    fx = ctx.data["fixture"]
    origin = ctx.data["path"]
    sr = fx["subset_reference"]
    counted = list(fx["counted"])
    family = [set(s) for s in sr["family"]]
    union = set(sr["union"])
    k_star = sr["k_star"]
    n_fam = len(family)
    ctx.title = "Alternative minimal subnetworks"
    w, h = mm_axes(ax)

    # ---- the toy network: four either-or requirements and a blocked decoy
    ax.text(0, h - 1.0, "Toy network", fontsize=PT.BODY, color=GREY_TEXT,
            va="top")
    ys = [h - 9.0 - 8.7 * i for i in range(4)]
    for i, yp in enumerate(ys, start=1):
        for name, dy in ((f"a{i}", 2.2), (f"b{i}", -2.2)):
            ax.text(5.5, yp + dy, name, ha="right", va="center",
                    fontsize=PT.BODY, color=INK)
            _arrow(ax, 6.5, yp + dy, 15.6, yp + 0.35 * dy, lw=0.7)
        ax.text(18.0, yp, f"P{i}", ha="center", va="center", fontsize=PT.BODY,
                bbox=dict(boxstyle="circle,pad=0.18", fc="#FFFFFF", ec=OUTLINE,
                          lw=0.6))
        _arrow(ax, 20.6, yp, 30.2, (ys[1] + ys[2]) / 2 + (yp - (ys[1] + ys[2]) / 2) * 0.18,
               lw=0.7)
    yd = (ys[1] + ys[2]) / 2
    _box(ax, 30.6, yd - 5.2, 13.5, 10.4, "Demand\nP1–P4")
    # the decoy
    y_dec = ys[-1] - 7.4
    ax.text(5.5, y_dec, "d", ha="right", va="center", fontsize=PT.BODY,
            color=INK)
    _arrow(ax, 6.5, y_dec, 15.6, y_dec, lw=0.7)
    ax.text(18.0, y_dec, "X", ha="center", va="center", fontsize=PT.BODY,
            bbox=dict(boxstyle="circle,pad=0.18", fc="#FFFFFF", ec=OUTLINE,
                      lw=0.6))
    ax.text(21.5, y_dec, "blocked", ha="left", va="center",
            fontsize=PT.BODY, color=GREY_TEXT, linespacing=1.15)

    # ---- the family: one column per minimum network
    cw, rh = 3.85, 3.8
    x0 = 62.0
    y_top = h - 6.0
    for j, c in enumerate(counted):
        yc = y_top - (j + 0.5) * rh
        ax.text(x0 - 1.6, yc, c, ha="right", va="center", fontsize=PT.BODY)
        for n, S in enumerate(family):
            on = c in S
            ax.add_patch(mpatches.Rectangle(
                (x0 + n * cw + 0.25, yc - rh / 2 + 0.25), cw - 0.5, rh - 0.5,
                fc=CELL_ON if on else CELL_OFF, ec="none"))
    for n, S in enumerate(family):
        ctx.src.src("toy_family", f"network_{n + 1}", n + 1, len(S),
                    "support_size", origin, members=" ".join(sorted(S)))
    x_end = x0 + n_fam * cw
    ax.text((x0 + x_end) / 2, y_top + 1.2,
            f"{n_fam} subnetworks",
            ha="center", va="bottom", fontsize=PT.BODY)
    y_bot = y_top - len(counted) * rh
    ax.text(x0 + cw / 2, y_bot - 1.0, "1", ha="center", va="top",
            fontsize=PT.BODY, color=GREY_TEXT)
    ax.text(x_end - cw / 2, y_bot - 1.0, str(n_fam), ha="center", va="top",
            fontsize=PT.BODY, color=GREY_TEXT)
    ax.text((x0 + x_end) / 2, y_bot - 1.0, "network", ha="center", va="top",
            fontsize=PT.BODY, color=GREY_TEXT)

    # ---- the union column A(C) at C = k*
    xu = x_end + 6.5
    ax.text(xu + cw / 2, y_top + 1.2, rf"$A({k_star})$", ha="center",
            va="bottom", fontsize=PT.MATH)
    for j, c in enumerate(counted):
        yc = y_top - (j + 0.5) * rh
        inside = c in union
        st = CENSUS_STATES["witnessed" if inside else "excluded"]
        ax.add_patch(mpatches.Rectangle(
            (xu + 0.25, yc - rh / 2 + 0.25), cw - 0.5, rh - 0.5,
            fc=CENSUS_STATES["required"]["fc"] if inside else st["fc"],
            ec="none" if inside else OUTLINE, lw=0.5))
        ctx.src.src("toy_family", "union_membership", c, int(inside),
                    "in A(k*)", origin,
                    n_networks_containing=sum(1 for S in family if c in S))
    ctx.src.src("toy_family", "reference", FIXTURE, k_star, "k*", origin)
    ctx.src.src("toy_family", "reference", FIXTURE, n_fam, "n_minimum_networks",
                origin)
    ctx.src.bracket("toy_family", "reference", FIXTURE, a_minus=len(union),
                    a_plus=len(union), origin=origin)
    # brace text
    yb_top = y_top - 0.3
    yb_bot = y_top - 8 * rh + 0.3
    xb = xu + cw + 1.6
    ax.plot([xb, xb + 0.9, xb + 0.9, xb], [yb_top, yb_top, yb_bot, yb_bot],
            color=INK, lw=0.6)
    per = {sum(1 for S in family if c in S) for c in union}
    assert len(per) == 1, per
    ax.text(xb + 2.2, (yb_top + yb_bot) / 2,
            f"{len(union)} reactions",
            ha="left", va="center", fontsize=PT.BODY, linespacing=1.2)
    ax.text(xb + 2.2, y_top - 8.5 * rh, "absent", ha="left", va="center",
            fontsize=PT.BODY, color=GREY_TEXT)
    ax.text(xu + cw / 2, y_bot - 1.0, rf"$C$ = $k$* = {k_star}", ha="center",
            va="top", fontsize=PT.BODY, color=GREY_TEXT)


# ---------------------------------------------------------------------------
# b -- the bracket closes; how fast depends on the query
# ---------------------------------------------------------------------------
def _bound_traces(ax, ctx: PanelContext) -> None:
    fx = ctx.data["fixture"]
    origin = ctx.data["path"]
    n_counted = len(fx["counted"])
    n_union = len(fx["subset_reference"]["union"])
    ctx.title = "Direct search and enumeration"
    ax.axis("off")
    max_calls = max(fx["comparators"][m]["solver_calls"] for m, _ in _METHODS)

    n = len(_METHODS)
    gap = 0.085
    width = (1.0 - gap * (n - 1)) / n
    for k, (mid, name) in enumerate(_METHODS):
        cmp_ = fx["comparators"][mid]
        events = cmp_["events"]
        sub = ax.inset_axes((k * (width + gap), 0.0, width, 1.0))
        calls = [0] + [e["solver_calls"] for e in events]
        inner = [0] + [e["n_a_minus"] for e in events]
        outer = [n_counted] + [e["n_a_plus"] for e in events]
        sub.fill_between(calls, inner, outer, step="post", color=UNRESOLVED_FILL,
                         lw=0, zorder=1)
        sub.step(calls, outer, where="post", color=INK, lw=1.3, zorder=3)
        sub.step(calls, inner, where="post", color=INK, lw=1.3, ls=(0, (3, 1.6)),
                 zorder=3)
        wit = [e for e in events if e["evidence_state"] == "witness_accepted"]
        sub.plot([e["solver_calls"] for e in wit], [e["n_a_minus"] for e in wit],
                 "o", ms=3.6, color=CENSUS_STATES["witnessed"]["fc"], mec=INK,
                 mew=0.4, zorder=4, clip_on=False)
        last = events[-1]
        sub.plot(last["solver_calls"], last["n_a_plus"], "s", ms=5.5,
                 color="#6E6E6E", mec=INK, mew=0.5, zorder=6, clip_on=False)
        sub.set_xlim(-0.6, max_calls + 0.9)
        sub.set_ylim(-0.4, n_counted + 1.35)
        sub.set_xticks([0, 5, 10, 15])
        sub.set_yticks([0, 2, 4, 6, 8])
        style_axes(sub)
        sub.set_xlabel("solver calls", fontsize=PT.LABEL, labelpad=2)
        if k == 0:
            sub.set_ylabel("reaction count", fontsize=PT.LABEL, labelpad=2)
        n_sup = cmp_["n_supports"]
        sub.text(0.0, 1.03, name,
                 transform=sub.transAxes, ha="left", va="bottom",
                 fontsize=PT.BODY, fontweight="bold")
        if k == 0:
            sub.text(10.5, n_counted + 0.2, r"$A^{+}$", ha="left",
                     va="bottom", fontsize=PT.MATH)
            sub.text(2.9, 2.6, r"$A^{-}$", ha="left", va="center",
                     fontsize=PT.MATH)
            sub.annotate("unresolved", xy=(2.0, 6.9), xytext=(8.0, 4.6),
                         ha="left", va="center", fontsize=PT.BODY, color=INK,
                         arrowprops=dict(arrowstyle="-", lw=0.6, color=INK,
                                         shrinkA=1, shrinkB=0))
        for c, lo, hi in zip(calls, inner, outer, strict=True):
            ctx.src.src("bound_traces", mid, c, lo, "|A-|", origin)
            ctx.src.src("bound_traces", mid, c, hi, "|A+|", origin)
        ctx.src.bracket("bound_traces", mid, cmp_["solver_calls"],
                        a_minus=cmp_["n_a_minus"], a_plus=cmp_["n_a_plus"],
                        origin=origin, terminal_state=cmp_["terminal_state"],
                        n_supports=n_sup, family_closed=cmp_["family_closed"])
        if k == n - 1:
            handles = [
                Line2D([], [], ls="none", marker="o", ms=3.6,
                       color=CENSUS_STATES["witnessed"]["fc"], mec=INK, mew=0.4,
                       label="feasible"),
                Line2D([], [], ls="none", marker="s", ms=5.5, color="#6E6E6E",
                       mec=INK, mew=0.5, label="complete"),
            ]
            sub.legend(handles=handles, loc="center right",
                       bbox_to_anchor=(1.0, 0.50), frameon=False,
                       fontsize=PT.BODY, handletextpad=0.3, borderaxespad=0.2,
                       labelspacing=0.3)


# ---------------------------------------------------------------------------
# c -- the evidence gate
# ---------------------------------------------------------------------------
def _evidence_gate(ax, ctx: PanelContext) -> None:
    ctx.title = "What confirms or excludes a reaction?"
    w, h = mm_axes(ax)
    bh = 10.0
    y_a, y_b, y_u = h - bh, (h - bh) / 2, 0.0

    # Each row is independent; failed checks never cross a success arrow.
    _box(ax, 0, y_a, 36, bh, "Feasible\nflux values")
    _box(ax, 46, y_a, 49, bh, "Exact check:\nall constraints")
    st = CENSUS_STATES["witnessed"]
    _box(ax, w - 28, y_a, 28, bh, "Confirmed\n$A^{-}$", fc=st["fc"], ec=st["fc"],
         tc=st["tc"], fontsize=PT.MATH)
    _arrow(ax, 36, y_a + bh / 2, 46, y_a + bh / 2)
    _arrow(ax, 95, y_a + bh / 2, w - 28, y_a + bh / 2)

    _box(ax, 0, y_b, 36, bh, "Any additional\nreaction possible?")
    _box(ax, 46, y_b, 38, bh, "Z3 + cvc5:\ninfeasible")
    _box(ax, 94, y_b, 28, bh, "Ethos:\nproof accepted")
    st = CENSUS_STATES["excluded"]
    _box(ax, w - 28, y_b, 28, bh, "Excluded\nfrom $A^{+}$", fc=st["fc"],
         ec=OUTLINE, tc=st["tc"], fontsize=PT.MATH)
    for start, stop in [(36, 46), (84, 94), (122, w - 28)]:
        _arrow(ax, start, y_b + bh / 2, stop, y_b + bh / 2)

    _box(ax, 0, y_u, 49, bh, "Time limit or\nunsuccessful check", ls=(0, (3, 2)))
    st = CENSUS_STATES["unresolved"]
    _box(ax, w - 28, y_u, 28, bh, "Unresolved", fc=st["fc"], ec=OUTLINE,
         tc=st["tc"])
    _arrow(ax, 49, y_u + bh / 2, w - 28, y_u + bh / 2, ls=(0, (3, 2)))


# ---------------------------------------------------------------------------
# d -- budget nesting
# ---------------------------------------------------------------------------
def _budget_nesting(ax, ctx: PanelContext) -> None:
    ctx.title = "Minimum size, permitted size and reaction bounds"
    w, h = mm_axes(ax)
    left, right = w * .235, w * .755
    ax.text(left, h - 1, "Known minimum", ha="center", va="top", fontsize=PT.BODY,
            fontweight="bold")
    ax.text(left, h - 7, r"$k^\star=10,\ m=2\ \Rightarrow\ C=12$",
            ha="center", va="top", fontsize=PT.MATH)
    for i, size in enumerate([10, 11, 12]):
        _box(ax, left - 28 + i * 19, 9, 18, 6, str(size), fc="#F2F2F2")
    ax.text(left, 2, r"$A^-(12)\ \subseteq\ A(12)\ \subseteq\ A^+(12)$",
            ha="center", va="center", fontsize=PT.MATH)

    ax.text(right, h - 1, "Illustrative uncertain minimum", ha="center", va="top",
            fontsize=PT.BODY, fontweight="bold")
    ax.text(right, h - 7, r"$10\leq k^\star\leq11,\ m=2$",
            ha="center", va="top", fontsize=PT.MATH)
    ax.text(right, 12, r"$C=k^\star+2\ \in\{12,13\}$", ha="center", va="center",
            fontsize=PT.MATH)
    ax.text(right, 2, r"$A^-(12)\ \subseteq\ A(k^\star+2)\ \subseteq\ A^+(13)$",
            ha="center", va="center", fontsize=PT.MATH)


# ---------------------------------------------------------------------------
PANELS = {
    "toy_family": _toy_family,
    "bound_traces": _bound_traces,
    "evidence_gate": _evidence_gate,
    "budget_nesting": _budget_nesting,
}
