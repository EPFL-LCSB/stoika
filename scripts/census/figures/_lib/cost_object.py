#!/usr/bin/env python
"""CENSUS Figure: cost tracks the object requested, not the method chosen.

Claim: on matched families with the same union, cost separates discovery from
proof; the effective cap, not the family size, bounds what a seeder pays.

    matched_pair     setup -- the pair, which holds J, k* and A* fixed by name
                     and varies only |F_min|
    cost_by_family   principal comparison -- native solves per arm across the
                     pair: does cost move with |F_min| when the union is held
                     fixed?
    cost_biological  control -- the same arms on the two biological cases,
                     where the answer is not known in advance
    discovery_proof  mechanism -- the same arm before and after the residual
                     certification pass: what discovery costs, and what proof
                     costs on top of it
    budget_rules     boundary -- the two budgets, and what each licenses: a cap
                     reached is a lower bound, never completeness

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
    PanelContext,
    evidence,
    load_json,
    rel,
    setup_axes,
)

PHASE = "probe_transport"
PILOT = "method_pilot"
T3 = evidence(PILOT, "t3_calibration.json")
T8 = evidence(PILOT, "t8_certified_pilot.json")
ARM_COST = evidence(PHASE, "arm_cost_table.json")

SOURCES = [T3, T8, ARM_COST]

BAD = PUBLICATION_COLORS["accent_orange"]
GOOD = PUBLICATION_COLORS["secondary_green"]
BLUE = PUBLICATION_COLORS["substrate"]
TEAL = PUBLICATION_COLORS["secondary_teal"]
PURPLE = PUBLICATION_COLORS["secondary_purple"]
INK = "#1F1F1F"

#: One colour per role.  The first version gave the two partition arms the
#: same purple and the two seeders the same teal, which made the panel a
#: picture of two lines rather than of five -- and the whole point is that the
#: five behave differently.
ROLE_COLOUR = {
    "direct_probing": PURPLE,
    "maxflip": "#000000",
    "expansion": TEAL,
    "max_coverage": BLUE,
    "family_enumeration": GOOD,
}
ROLE_LABEL = {
    "direct_probing": "direct probing", "maxflip": "backbone maxflip",
    "expansion": "expansion", "max_coverage": "max coverage",
    "family_enumeration": "family enumeration",
}
ROLE_ORDER = ["direct_probing", "maxflip", "expansion", "max_coverage",
              "family_enumeration"]
CELLS = [("cal_matched_coupled_q4", 4, 2), ("cal_matched_independent_q4", 4, 16),
         ("cal_matched_coupled_q8", 8, 2), ("cal_matched_independent_q8", 8, 256)]


def load() -> dict:
    return {"t3": load_json(T3), "t3_path": rel(T3),
            "t8": load_json(T8), "t8_path": rel(T8),
            "arm_cost": load_json(ARM_COST), "arm_cost_path": rel(ARM_COST)}


def _t3(d):
    """``(fixture, role, certified) -> row``, with the cert-off arm preferred."""
    by = {}
    for r in d["t3"]["rows"]:
        by[(r["fixture"], r["role"], r["certified"])] = r
    return by


def _base(by, fixture, role):
    """The arm's own run: cert-off where the flag applies, else the one run."""
    return by.get((fixture, role, False)) or by.get((fixture, role, None))


# ---------------------------------------------------------------------------
# a -- the pair
# ---------------------------------------------------------------------------
def _matched_pair(ax, ctx: PanelContext) -> None:
    """One quantity varies, and it is named at the top of every column.

    The previous ladder varied union and family through one parameter and did
    not isolate either: two complementary supports covered its whole union, so
    union discovery on it was degenerate.  Here the two halves share their
    counted universe BY NAME -- the same reaction ids, not merely the same
    count -- and differ only in how many ways ``q`` components can be chosen.
    """
    d = ctx.data
    by = _t3(d)
    origin = d["t3_path"]
    ax.set_xlim(-0.05, 4.12)
    ax.set_ylim(5.45, -1.35)
    ax.axis("off")

    fields = [("$|J|$", "n_counted"), ("$k^{*}$", "width"),
              ("$|A^{*}|$", "union_size"), ("$|F_{\\min}|$", "family_size"),
              ("blocked decoys", "n_blocked_decoys"),
              ("above-minimum route", "n_above_minimum")]
    for ci, (fixture, q, fam) in enumerate(CELLS):
        row = _base(by, fixture, "direct_probing")
        coupled = "coupled" in fixture
        ax.add_patch(mpatches.FancyBboxPatch(
            (ci + 0.06, -1.14), 0.88, 0.62, boxstyle="round,pad=0.02",
            fc="#DCE9F5" if coupled else "#FDE3C8", ec="#999999", lw=0.5))
        ax.text(ci + 0.5, -0.83, f"q = {q}\n{'coupled' if coupled else 'independent'}",
                ha="center", va="center", fontsize=4.0, linespacing=1.4)
        for fi, (_label, key) in enumerate(fields):
            val = row[key]
            hot = key == "family_size"
            ax.text(ci + 0.5, fi, str(val), ha="center", va="center",
                    fontsize=5.4 if hot else 4.6,
                    color=BAD if hot else INK,
                    fontweight="bold" if hot else "normal")
            ctx.src.src("matched_pair", fixture, key, val, _label, origin)
    for fi, (label, _key) in enumerate(fields):
        ax.text(-0.08, fi, label, ha="right", va="center", fontsize=4.2,
                color=BAD if _key == "family_size" else "#555555")

    ax.annotate("", xy=(2.0, -1.28), xytext=(0.0, -1.28),
                arrowprops=dict(arrowstyle="-", lw=0.5, color="#999999"))
    ax.annotate("", xy=(4.0, -1.28), xytext=(2.0, -1.28),
                arrowprops=dict(arrowstyle="-", lw=0.5, color="#999999"))
    ax.set_title('Matched reference families',
                 fontsize=4.3, loc="left", color="#555555", pad=2)


# ---------------------------------------------------------------------------
# b -- the principal comparison
# ---------------------------------------------------------------------------
def _cost_by_family(ax, ctx: PanelContext) -> None:
    """Native solves against the family size, with the union held fixed.

    Read the two halves of each pair against each other, not the widths
    against each other: ``|J|`` changes between widths and nothing else does
    within a pair.  ``direct_probing`` moves 16 → 28 with the universe and not
    at all with the family; ``family_enumeration`` costs ``|F_min| + 2`` in
    every cell.  A method whose cost does not move between the halves is paying
    for the union; the one whose cost moves by two orders of magnitude is
    paying for the family, because that is what it was asked for.
    """
    d = ctx.data
    by = _t3(d)
    origin = d["t3_path"]
    xs = np.arange(len(CELLS))
    for role in ROLE_ORDER:
        ys = []
        for fixture, _q, _f in CELLS:
            r = _base(by, fixture, role)
            ys.append(r["n_solves"])
            ctx.src.src("cost_by_family", role, fixture, r["n_solves"],
                        "native_solves", origin,
                        family_size=r["family_size"],
                        n_counted=r["n_counted"],
                        call_block=r["call_block"],
                        budget_rule=r["budget_rule"])
        ax.plot(xs, ys, marker="o", ms=2.6, lw=1.0,
                color=ROLE_COLOUR[role], label=ROLE_LABEL[role],
                zorder=4 if role == "family_enumeration" else 3)
        ax.text(xs[-1] + 0.10, ys[-1], str(ys[-1]), va="center", fontsize=4.0,
                color=ROLE_COLOUR[role])

    ax.set_yscale("log")
    ax.set_xticks(xs)
    ax.set_xticklabels(
        [f"q={q}, $|J|$={15 if q == 4 else 27}\n$|F_{{\\min}}|$={f}"
         for _fx, q, f in CELLS], fontsize=3.7, linespacing=1.35)
    ax.set_ylabel("native solves", fontsize=FONT_SIZE_AXIS_LABEL)
    ax.set_xlim(-0.35, len(CELLS) - 0.35)
    ax.set_ylim(1.6, 900)
    ax.tick_params(labelsize=FONT_SIZE_ANNOTATION)
    setup_axes(ax)
    for x in (0.5, 2.5):
        ax.axvline(x, color="#E4E4E4", lw=0.5, zorder=0)
    ax.axvline(1.5, color="#BBBBBB", lw=0.5, ls=(0, (3, 2)), zorder=0)
    ax.legend(fontsize=3.6, frameon=False, ncol=3, loc="upper center",
              bbox_to_anchor=(0.5, 1.05), handlelength=1.0,
              columnspacing=0.7, handletextpad=0.3, labelspacing=0.15,
              borderpad=0.05)
    ax.set_title('Cost of enumeration and direct search',
                 fontsize=4.3, loc="left", color="#555555", pad=13)


# ---------------------------------------------------------------------------
# c -- the control: a case whose answer is not known in advance
# ---------------------------------------------------------------------------
def _cost_biological(ax, ctx: PanelContext) -> None:
    """The same arms on the two biological cases.

    The fixtures calibrate the SHAPE of the cost; this says what it is on a
    real model, where the family is not constructed and the thermodynamic and
    mass-balance structure is the model's own.  ``|F_min|`` is 1 on the
    shipped-inputs case and 10 on the carbon case, and the family enumerator
    again pays about ``|F_min|``, while the seeders pay a number set by the
    twelve counted exchanges.
    """
    d = ctx.data
    origin = d["t8_path"]
    rows = d["t8"]["rows"]
    cases = [("iJN1462_uptake_only", "shipped inputs\n$|F_{\\min}|$ = 1"),
             ("iJN1462_carbon_uptake_only", "carbon sources\n$|F_{\\min}|$ = 10")]
    arms = [("superset.expansion", "expansion", TEAL, False),
            ("superset.max_coverage", "max coverage", TEAL, False),
            ("superset.maxflip", "maxflip", PURPLE, False),
            ("backbone.probing.two_pass", "direct probing", PURPLE, None),
            ("census.family_enumeration", "family enumeration", GOOD, None)]
    by = {(r["case_id"], r["method_id"], r.get("certified")): r
          for r in rows}

    width = 0.15
    for ai, (mid, label, col, cert) in enumerate(arms):
        vals = []
        for ci, (cid, _l) in enumerate(cases):
            r = by.get((cid, mid, cert))
            vals.append(r["n_solves"] if r else 0)
            if r:
                ctx.src.src("cost_biological", mid, cid, r["n_solves"],
                            "native_solves", origin,
                            certified=cert, wall_sec=r["wall_sec"],
                            n_a_minus=r["n_a_minus"], n_a_plus=r["n_a_plus"])
        pos = np.arange(len(cases)) + (ai - 2) * width
        ax.bar(pos, vals, width=width * 0.9, color=col, ec="none",
               label=label, zorder=3)
        for x, v in zip(pos, vals, strict=False):
            ax.text(x, v + 0.35, str(v), ha="center", va="bottom",
                    fontsize=3.7, color=INK)

    ax.set_xticks(np.arange(len(cases)))
    ax.set_xticklabels([lab for _c, lab in cases], fontsize=4.0,
                       linespacing=1.3)
    ax.set_ylabel("native solves", fontsize=FONT_SIZE_AXIS_LABEL)
    ax.set_ylim(0, 24)
    ax.tick_params(labelsize=FONT_SIZE_ANNOTATION)
    setup_axes(ax)
    ax.legend(fontsize=3.6, frameon=False, ncol=2, loc="upper left",
              bbox_to_anchor=(0.01, 1.00), handlelength=0.8,
              columnspacing=0.7, handletextpad=0.3, labelspacing=0.18,
              borderpad=0.05)
    ax.set_title('Restricted biological cases',
                 fontsize=4.3, loc="left", color="#555555", pad=2)


# ---------------------------------------------------------------------------
# d -- discovery versus proof
# ---------------------------------------------------------------------------
def _discovery_proof(ax, ctx: PanelContext) -> None:
    """What was spent finding witnesses, and what was spent proving closure.

    The same arm, off then on: the off run's solves are discovery, and the
    difference is the residual certification pass.  Proof is the larger share
    on the carbon case and the smaller one on the fixtures, which is the point
    -- the split is a property of the instance, not of the method, and a single
    completion-time ranking over runs that stopped for different reasons hides
    it entirely.
    """
    d = ctx.data
    bars = []
    for fixture, q, fam in CELLS:
        by = _t3(d)
        for role in ("expansion", "max_coverage"):
            off = by[(fixture, role, False)]
            on = by[(fixture, role, True)]
            bars.append((f"q={q} $|F|$={fam} · {ROLE_LABEL[role]}",
                         off["n_solves"], on["n_solves"] - off["n_solves"],
                         d["t3_path"], f"{fixture}/{role}"))
    for cid, short in (("iJN1462_uptake_only", "inputs"),
                       ("iJN1462_carbon_uptake_only", "carbon")):
        by8 = {(r["case_id"], r["method_id"], r.get("certified")): r
               for r in d["t8"]["rows"]}
        for mid, lab in (("superset.expansion", "expansion"),
                         ("superset.max_coverage", "max coverage")):
            off = by8[(cid, mid, False)]
            on = by8[(cid, mid, True)]
            bars.append((f"iJN1462 {short} · {lab}", off["n_solves"],
                         on["n_solves"] - off["n_solves"], d["t8_path"],
                         f"{cid}/{mid}"))

    y = np.arange(len(bars))
    disc = [b[1] for b in bars]
    proof = [b[2] for b in bars]
    ax.barh(y, disc, height=0.62, color="#BBBBBB", ec="none", zorder=3,
            label="discovery (certified off)")
    ax.barh(y, proof, left=disc, height=0.62, color=GOOD, ec="none", zorder=3,
            label="proof (the residual pass)")
    for i, b in enumerate(bars):
        ax.text(b[1] + b[2] + 0.25, i, f"{b[1]}+{b[2]}", va="center",
                fontsize=3.7, color=INK)
        ctx.src.src("discovery_proof", b[4], "discovery", b[1],
                    "native_solves", b[3])
        ctx.src.src("discovery_proof", b[4], "proof", b[2],
                    "native_solves", b[3])
    ax.set_yticks(y)
    ax.set_yticklabels([b[0] for b in bars], fontsize=3.4)
    ax.set_xlabel("native solves", fontsize=FONT_SIZE_AXIS_LABEL, labelpad=1.5)
    ax.set_xlim(0, 17)
    ax.invert_yaxis()
    ax.set_ylim(len(bars) - 0.3, -0.75)
    ax.tick_params(axis="x", labelsize=FONT_SIZE_ANNOTATION)
    setup_axes(ax)
    ax.legend(fontsize=3.6, frameon=False, loc="upper right",
              bbox_to_anchor=(1.0, 0.99), handlelength=0.8,
              labelspacing=0.18, borderpad=0.05, handletextpad=0.3)
    ax.set_title('Search and verification costs',
                 fontsize=4.3, loc="left", color="#555555", pad=2)


# ---------------------------------------------------------------------------
# e -- the two budgets, and what a cap licenses
# ---------------------------------------------------------------------------
def _budget_rules(ax, ctx: PanelContext) -> None:
    """What each arm was allowed, and what it used.

    A seeder's block follows its own bound, ``2|J| + 8``, because a block below
    ``2|J|`` would stop the arm before its algorithm does and the measurement
    would be of the budget.  A family enumerator's follows the ANSWER,
    ``|F_min| + 1 + 8``, because that is what a proof costs.  Giving both the
    same block would have capped the enumerator at 30 on a fixture whose family
    has 256 members -- the confusion between the union's size and the family's
    that the whole comparison exists to separate.

    No arm here reached its cap, so no bar is a lower bound.  Had one, the
    guide's rule applies: ``converged_by = "cap"`` licenses a lower bound and
    never completeness.
    """
    d = ctx.data
    by = _t3(d)
    origin = d["t3_path"]
    entries = []
    for fixture, q, fam in CELLS:
        for role in ROLE_ORDER:
            r = _base(by, fixture, role)
            entries.append((f"q={q} $|F|$={fam}", ROLE_LABEL[role],
                            r["call_block"], r["n_solves"], r["budget_rule"],
                            ROLE_COLOUR[role], fixture, role))

    y = np.arange(len(entries))
    ax.barh(y, [e[2] for e in entries], height=0.68, color="#EDEDED",
            ec="#CCCCCC", lw=0.4, zorder=2)
    ax.barh(y, [e[3] for e in entries], height=0.68,
            color=[e[5] for e in entries], ec="none", zorder=3)
    for i, e in enumerate(entries):
        ax.text(e[2] + 3, i, f"{e[3]} of {e[2]}", va="center", fontsize=3.4,
                color="#555555")
        ctx.src.src("budget_rules", f"{e[6]}/{e[7]}", "call_block", e[2],
                    "reserved", origin, used=e[3], budget_rule=e[4])
    ax.set_yticks(y)
    ax.set_yticklabels([f"{e[0]}  {e[1]}" for e in entries], fontsize=3.2)
    ax.set_xscale("log")
    ax.set_xlim(1, 3000)
    ax.set_xlabel("native calls — grey = reserved, colour = used",
                  fontsize=4.2, labelpad=1.5)
    ax.invert_yaxis()
    ax.tick_params(axis="x", labelsize=FONT_SIZE_ANNOTATION)
    setup_axes(ax)
    ax.set_title('Computational limits',
                 fontsize=4.0, loc="left", color="#555555", pad=2)


# ---------------------------------------------------------------------------
PANELS = {
    "matched_pair": _matched_pair,
    "cost_by_family": _cost_by_family,
    "cost_biological": _cost_biological,
    "discovery_proof": _discovery_proof,
    "budget_rules": _budget_rules,
}
