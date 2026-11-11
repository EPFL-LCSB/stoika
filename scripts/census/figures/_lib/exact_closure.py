#!/usr/bin/env python
"""CENSUS Figure: where the truth is knowable, the answer is exact.

Claim: on instances with an exhaustible reference, the qualified strategies
return exactly ``A*``.

    case_inventory   setup -- the seven timed cases, with |J|, k*, |A*|,
                     |F_min| and how each reference was obtained
    brackets         principal comparison -- |A-| and |A+| per method and case,
                     against the reference |A*| they must bracket
    verdict_counts   control -- the two soundness failures the reference can
                     detect, and the one conservative failure it also detects,
                     counted per method
    terminal_states  robustness -- what the 252 arms stopped ON, in the
                     evidence vocabulary rather than the engine's
    seed_panel       boundary -- the one arm where exactness fails, over all
                     eight seeds and both guards

Letter-free: the manifest assigns letters and the grid.
"""

from __future__ import annotations

from collections import Counter, defaultdict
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

# ---------------------------------------------------------------------------
PHASE = "probe_transport"
REPLAY = REPO / "results/census/soundness_replay/runs/replay_common_profile.json"
CASE_TSV = REPO / "results/census/soundness_replay/case_inventory.tsv"
EXACT_CONTROLS = REPO / "results/census/first_figures/exact_reference/exact_controls.json"
REF_INPUTS = REPO / "results/census/first_figures/exact_reference/ijn1462_subset_reference.json"
REF_CARBON = REPO / "results/census/first_figures/exact_reference/ijn1462_carbon_subset_reference.json"
TERMINAL = evidence(PHASE, "terminal_states.json")
SEED_PANEL = evidence(PHASE, "t4_scan_seed_panel.tsv")
CANDIDATES = evidence(PHASE, "strategy_candidates_v2.json")

SOURCES = [REPLAY, CASE_TSV, EXACT_CONTROLS, REF_INPUTS, REF_CARBON,
           TERMINAL, SEED_PANEL, CANDIDATES]

BAD = PUBLICATION_COLORS["accent_orange"]
GOOD = PUBLICATION_COLORS["secondary_green"]
BLUE = PUBLICATION_COLORS["substrate"]
INK = "#1F1F1F"

#: the twelve arms, grouped by the role the retyped registry gives them
ROLE_COLOUR = {
    "union_closer": BLUE,
    "union_discovery": PUBLICATION_COLORS["secondary_teal"],
    "partition": PUBLICATION_COLORS["secondary_purple"],
    "family_enumerator": GOOD,
    "single_witness": "#9E9E9E",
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
}

CASE_SHORT = {
    "f1_alternative_combinations": "F1",
    "f2_minimum_vs_inclusion_minimal": "F2",
    "f3_always_sometimes_never": "F3",
    "f4_internal_signed_net": "F4",
    "f5a_empty_support_is_valid": "F5a",
    "iJN1462_uptake_only": "iJN1462\nshipped inputs",
    "iJN1462_carbon_uptake_only": "iJN1462\ncarbon sources",
}


def load() -> dict:
    replay = load_json(REPLAY)
    controls = load_json(EXACT_CONTROLS)
    truth: dict[str, dict] = {}
    for f in controls["fixtures"]:
        sr = f["subset_reference"]
        truth[f["fixture"]] = {
            "k_star": sr["k_star"], "union": sr["union"],
            "family_size": sr["family_size"], "calls": sr["calls"],
            "scope": sr["completeness_scope"],
        }
    for path, cid in ((REF_INPUTS, "iJN1462_uptake_only"),
                      (REF_CARBON, "iJN1462_carbon_uptake_only")):
        sr = load_json(path)["variants"]["uptake_only"]
        truth[cid] = {"k_star": sr["k_star"], "union": sr["union"],
                      "family_size": sr["family_size"], "calls": sr["calls"],
                      "scope": sr["completeness_scope"]}

    roles = {r["candidate_id"]: r["role"]
             for r in load_json(CANDIDATES)["rows"]}

    arms: list[dict] = []
    for c in replay["cases"]:
        if c.get("state") == "skipped":
            continue
        for mid, e in (c.get("entries") or {}).items():
            if e.get("state") != "ran":
                continue
            arms.append({"case_id": c["case_id"], "seed": c["seed"],
                         "method_id": mid, "n_counted": c["n_counted"], **e})
    return {
        "arms": arms,
        "truth": truth,
        "roles": roles,
        "cases": load_tsv(CASE_TSV),
        "terminal": load_json(TERMINAL),
        "seeds": load_tsv(SEED_PANEL),
        "replay_path": rel(REPLAY),
        "case_tsv_path": rel(CASE_TSV),
        "terminal_path": rel(TERMINAL),
        "seed_path": rel(SEED_PANEL),
        "controls_path": rel(EXACT_CONTROLS),
    }


def _methods(data) -> list[str]:
    """The twelve arms, ordered by role so the panel reads as a taxonomy."""
    order = ["union_closer", "union_discovery", "partition"]
    present = sorted({a["method_id"] for a in data["arms"]})
    return sorted(present, key=lambda m: (order.index(data["roles"][m])
                                          if data["roles"][m] in order else 9,
                                          m))


def _timed_cases(data) -> list[str]:
    seen = []
    for a in data["arms"]:
        if a["case_id"] not in seen:
            seen.append(a["case_id"])
    fixtures = [c for c in seen if c.startswith("f")]
    bio = [c for c in seen if not c.startswith("f")]
    return sorted(fixtures) + sorted(bio)


# ---------------------------------------------------------------------------
# a -- the cases, and how each reference was obtained
# ---------------------------------------------------------------------------
def _case_inventory(ax, ctx: PanelContext) -> None:
    """Seven timed cases, five analytic and two biological.

    The last two columns are what make the rest of the figure readable.  Each
    reference is complete for every cardinality up to ``k*``, and it cost a
    number of LPs that tracks the counted universe rather than ``2**|J|``: the
    carbon case closed at 13 and the shipped-inputs case at 299, neither of
    them near the 4 096 subsets of a 12-component universe, because deciding
    cardinalities 0..k* is enough to fix ``F_min``.

    ``|F_min|`` and ``|A*|`` are printed side by side because they are the two
    sizes the chapter keeps apart: F1 has 16 supports over a union of 8, and
    the carbon case has 10 supports over a union of 10 -- same number, and for
    the opposite reason (k* = 1, so every support is a single component).
    """
    d = ctx.data
    cases = _timed_cases(d)
    origin = d["case_tsv_path"]
    n_counted = {a["case_id"]: a["n_counted"] for a in d["arms"]}

    cols = [
        ("case", 0.00, "left"),
        ("kind", 2.30, "left"),
        ("$|J|$", 4.30, "center"),
        ("$k^{*}$", 5.05, "center"),
        ("$|F_{\\min}|$", 5.90, "center"),
        ("$|A^{*}|$", 6.75, "center"),
        ("reference", 7.85, "center"),
        ("decided cardinalities", 9.40, "center"),
    ]
    ax.set_xlim(-0.10, 10.15)
    ax.set_ylim(len(cases) - 0.40, -1.45)
    ax.axis("off")

    for label, x, ha in cols:
        ax.text(x, -0.95, label, ha=ha, va="center", fontsize=4.7,
                color="#555555")
    ax.plot([-0.10, 10.15], [-0.58, -0.58], color="#BBBBBB", lw=0.5)

    for i, cid in enumerate(cases):
        t = d["truth"][cid]
        kind = "analytic fixture" if cid.startswith("f") else "biological case"
        if i % 2 == 0:
            ax.add_patch(mpatches.Rectangle((-0.10, i - 0.40), 10.25, 0.80,
                                            ec="none", fc="#F6F6F6"))
        scope = t["scope"].replace("complete for cardinalities ", "")
        scope = scope.replace(" counted components", " counted")
        values = [
            (CASE_SHORT[cid].replace("\n", " "), 0.00, "left", 4.8, INK),
            (kind, 2.30, "left", 4.2, "#888888"),
            (str(n_counted[cid]), 4.30, "center", FONT_SIZE_ANNOTATION, INK),
            (str(t["k_star"]), 5.05, "center", FONT_SIZE_ANNOTATION, INK),
            (str(t["family_size"]), 5.90, "center", FONT_SIZE_ANNOTATION, INK),
            (str(len(t["union"])), 6.75, "center", FONT_SIZE_ANNOTATION, INK),
            (f"{t['calls']} LPs", 7.85, "center", 4.8, INK),
            (scope, 9.40, "center", 4.1, "#888888"),
        ]
        for txt, x, ha, fs, col in values:
            ax.text(x, i, txt, ha=ha, va="center", fontsize=fs, color=col)
        ctx.src.src("case_inventory", cid, "k_star", t["k_star"], "k*", origin)
        ctx.src.src("case_inventory", cid, "family_size", t["family_size"],
                    "|F_min|", origin)
        ctx.src.src("case_inventory", cid, "union_size", len(t["union"]),
                    "|A*|", origin, reference_calls=t["calls"],
                    completeness_scope=t["scope"], n_counted=n_counted[cid])

    ax.set_title(
        'Reference cases',
        fontsize=4.7, loc="left", color="#555555", pad=3)


# ---------------------------------------------------------------------------
# b -- the brackets
# ---------------------------------------------------------------------------
def _brackets(ax, ctx: PanelContext) -> None:
    """Each arm's ``[|A-|, |A+|]`` against the reference ``|A*|``.

    A segment is one arm at one seed; three seeds are drawn on top of each
    other, so a segment that looks single is three that agreed.  The grey bar
    is the reference.  An arm is EXACT when its segment collapses onto the bar;
    it is conservative when the segment's top sits above it; it is UNSOUND -- a
    violation rather than a cost -- when any part of the segment sits below it,
    and the only such case in the panel is the scan on the carbon case.
    """
    d = ctx.data
    origin = d["replay_path"]
    cases = _timed_cases(d)
    methods = _methods(d)
    per = defaultdict(list)
    for a in d["arms"]:
        per[(a["case_id"], a["method_id"])].append(a)

    span = 0.86
    step = span / max(len(methods) - 1, 1)
    for i, cid in enumerate(cases):
        truth = len(d["truth"][cid]["union"])
        n_j = next(a["n_counted"] for a in d["arms"] if a["case_id"] == cid)
        ax.add_patch(mpatches.Rectangle(
            (i - span / 2 - 0.06, truth - 0.11), span + 0.12, 0.22,
            fc="#BFBFBF", ec="none", zorder=1))
        ax.plot([i - span / 2 - 0.06, i + span / 2 + 0.06], [n_j, n_j],
                color="#DDDDDD", lw=0.6, zorder=0)
        ctx.src.src("brackets", "reference", CASE_SHORT[cid].replace("\n", " "),
                    truth, "|A*|", d["controls_path"], n_counted=n_j)
        for j, mid in enumerate(methods):
            x = i - span / 2 + j * step
            for a in per[(cid, mid)]:
                am, ap = a["n_a_minus"], a["n_a_plus"]
                valid = (a.get("verdict") or {}).get("valid", True)
                col = BAD if valid is False else ROLE_COLOUR[d["roles"][mid]]
                ax.plot([x, x], [am, ap], color=col, lw=0.9,
                        solid_capstyle="butt", zorder=3, alpha=0.9)
                ax.plot([x], [am], marker="o", ms=1.7, mfc=col, mec="none",
                        zorder=4)
                ax.plot([x], [ap], marker="_", ms=2.6, mec=col, mew=0.8,
                        zorder=4)
                ctx.src.bracket(
                    "brackets", mid, f"{CASE_SHORT[cid]} seed {a['seed']}",
                    a_minus=am, a_plus=ap, origin=origin,
                    reference_union=truth, valid=valid,
                    terminal_state=a.get("terminal_state"))

    ax.set_xticks(range(len(cases)))
    ax.set_xticklabels([CASE_SHORT[c] for c in cases],
                       fontsize=4.8, linespacing=1.2)
    ax.set_ylabel("counted components", fontsize=FONT_SIZE_AXIS_LABEL)
    ax.set_ylim(-0.7, 13.6)
    ax.tick_params(labelsize=FONT_SIZE_ANNOTATION)
    setup_axes(ax)

    handles = [
        mpatches.Patch(fc="#BFBFBF", ec="none", label="reference $|A^{*}|$"),
        *[mpatches.Patch(fc=ROLE_COLOUR[r], ec="none", label=lbl)
          for r, lbl in (("union_closer", "union closure"),
                         ("union_discovery", "union discovery"),
                         ("partition", "partition"))],
        mpatches.Patch(fc=BAD, ec="none", label="unsound bracket"),
    ]
    ax.legend(handles=handles, fontsize=4.4, frameon=False, ncol=5,
              loc="upper center", bbox_to_anchor=(0.5, 1.16),
              handlelength=1.0, columnspacing=1.2, handletextpad=0.4,
              borderpad=0.05)
    ax.set_title(
        'Reaction-set bounds',
        fontsize=4.4, loc="left", color="#777777", pad=15)


# ---------------------------------------------------------------------------
# c -- what the reference can detect, counted
# ---------------------------------------------------------------------------
def _verdict_counts(ax, ctx: PanelContext) -> None:
    """Three failures the exact reference can detect, and which occurred.

    They are not the same kind of thing and the panel keeps them apart:

    * ``A- \\ A*`` -- a component ESTABLISHED that the reference proves absent.
      Unsound.  Zero on all 252 arms.
    * ``A* \\ A+`` -- a true member the outer bound EXCLUDES.  Unsound, and the
      failure that quarantines ``superset.per_reaction_scan``.
    * ``A* \\ A-`` -- a true member never exhibited.  NOT unsound: a bracket
      that does not close is a cost, not an error.  Nine arms carry it, all on
      the carbon case, up to 8 of the 10 true members unestablished.

    The third column is why the plan's "0 on every accepted arm" needed
    correcting: it holds for the two soundness columns and not for this one,
    and the difference between them is the difference between a wrong answer
    and an incomplete one.
    """
    d = ctx.data
    origin = d["replay_path"]
    methods = _methods(d)
    counts = {m: Counter() for m in methods}
    worst = dict.fromkeys(methods, 0)
    for a in d["arms"]:
        v = a.get("verdict") or {}
        m = a["method_id"]
        counts[m]["arms"] += 1
        if v.get("n_false_established_members"):
            counts[m]["false_established"] += 1
        if v.get("valid") is False:
            counts[m]["unsound_outer"] += 1
        n_missed = v.get("n_missed_true_members") or 0
        if n_missed:
            counts[m]["not_established"] += 1
            worst[m] = max(worst[m], n_missed)

    series = [
        ("false_established", "$A^{-}\\setminus A^{*}$\nestablished but absent",
         True),
        ("unsound_outer", "$A^{*}\\setminus A^{+}$\ntrue member excluded", True),
        ("not_established", "$A^{*}\\setminus A^{-}$\ntrue member not exhibited",
         False),
    ]
    ax.set_xlim(-0.04, 3.30)
    ax.set_ylim(len(methods) - 0.45, -2.60)
    ax.axis("off")

    for j, (_key, label, _unsound) in enumerate(series):
        ax.text(j + 0.5, -1.62, label, ha="center", va="center", fontsize=3.4,
                color="#555555", linespacing=1.45)

    for i, m in enumerate(methods):
        for j, (key, _label, unsound) in enumerate(series):
            n = counts[m][key]
            if n == 0:
                fc, tc = "#F2F2F2", "#AAAAAA"
            elif unsound:
                fc, tc = BAD, "#FFFFFF"
            else:
                fc, tc = "#CFCFCF", INK
            ax.add_patch(mpatches.Rectangle((j + 0.05, i - 0.36), 0.90, 0.72,
                                            fc=fc, ec="#FFFFFF", lw=0.8))
            ax.text(j + 0.5, i, str(n), ha="center", va="center",
                    fontsize=5.2, color=tc)
            ctx.src.src("verdict_counts", m, key, n, "n_arms", origin,
                        arms=counts[m]["arms"], worst_missed=worst[m])
        ax.text(-0.10, i, SHORT[m], ha="right", va="center", fontsize=4.2,
                color=ROLE_COLOUR[d["roles"][m]])
        if worst[m]:
            ax.text(3.08, i, f"≤{worst[m]}", ha="center", va="center",
                    fontsize=3.9, color="#777777")
    ax.text(3.08, -1.62, "worst\nmiss", ha="center", va="center", fontsize=3.4,
            color="#555555", linespacing=1.45)

    ax.set_title(
        'Classification errors and incomplete sets',
        fontsize=4.3, loc="left", color="#555555", pad=3, linespacing=1.5)


# ---------------------------------------------------------------------------
# d -- what the arms stopped on
# ---------------------------------------------------------------------------
#: The engine's terminal states, grouped by WHAT THEY EVIDENCE.  The grouping
#: is the whole content of the panel, so it is written out rather than derived
#: from a prefix: `polytope_exhausted` and `ambiguous_stop:cutoff` differ by one
#: solver status and by everything that matters.
_EVIDENCE_GROUPS = [
    ("engine completion label",
     ["proven_complete", "maxflip_proven_complete", "scan_complete"], BLUE),
    ("engine polytope-exhaustion label", ["polytope_exhausted"], GOOD),
    ("engine coverage/convergence label",
     ["max_coverage_zero", "convergence"], "#E6B25A"),
    ("a lower bound: stopped on a pruned status",
     ["ambiguous_stop:cutoff"], BAD),
]


def _terminal_states(ax, ctx: PanelContext) -> None:
    """252 arms, in the evidence vocabulary rather than the engine's.

    The bottom bar is the one the chapter turns on.  Twelve arms stopped when
    the solver returned ``CUTOFF`` -- a pruned tree, not a proved infeasibility
    -- and the engine nonetheless recorded ``family enumeration exhausted``
    against them.  They returned 4, 2 and 10 supports on a case whose reference
    family has 10 members.

    No bar reads "the family is proved complete", because no arm in the 2026-09
    registry enumerates a family at all.
    """
    d = ctx.data
    origin = d["terminal_path"]
    counts = dict(d["terminal"]["terminal_state_counts"])
    placed = {s for _, states, _ in _EVIDENCE_GROUPS for s in states}
    missing = sorted(set(counts) - placed)
    assert not missing, f"terminal state(s) with no evidence group: {missing}"

    labels, values, colours, details = [], [], [], []
    for label, states, col in _EVIDENCE_GROUPS:
        v = sum(counts.get(s, 0) for s in states)
        labels.append(label)
        values.append(v)
        colours.append(col)
        details.append(", ".join(f"{s} {counts[s]}" for s in states
                                 if s in counts))
        ctx.src.src("terminal_states", label, "n_arms", v, "n_arms", origin,
                    engine_states="; ".join(f"{s}={counts.get(s, 0)}"
                                            for s in states))

    y = np.arange(len(labels))
    ax.barh(y, values, height=0.46, color=colours, ec="none", zorder=3)
    for i, v in enumerate(values):
        ax.text(v + 3.0, y[i], str(v), va="center", fontsize=4.6, color=INK)
        ax.text(2.0, y[i] + 0.42, details[i], va="center", fontsize=3.5,
                color="#888888")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=4.2, linespacing=1.2)
    ax.set_xlabel(f"arms of {sum(counts.values())}",
                  fontsize=FONT_SIZE_AXIS_LABEL, labelpad=1.5)
    ax.set_xlim(0, 260)
    ax.set_xticks([0, 50, 100, 150, 200, 250])
    ax.invert_yaxis()
    ax.set_ylim(len(labels) - 0.25, -0.62)
    ax.tick_params(axis="x", labelsize=FONT_SIZE_ANNOTATION)
    setup_axes(ax)
    ax.set_title('Stopping states',
                 fontsize=4.5, loc="left", color="#555555", pad=2)


# ---------------------------------------------------------------------------
# e -- the boundary
# ---------------------------------------------------------------------------
def _seed_panel(ax, ctx: PanelContext) -> None:
    """The one arm where exactness fails, over all eight seeds and both guards.

    ``superset.per_reaction_scan`` on the carbon case excludes
    ``EX_2dhglcn_e`` -- a component the reference proves IS a member -- at
    seeds 2 and 6.  It does so with the pruned-status guard ON and with it OFF,
    which is the panel's point: the guard changes the number of ``CUTOFF``
    statuses observed (2 to 1) and changes nothing about the answer, so the
    status was never the cause.  The replay saw three seeds of the eight and
    met the failure once; reading its rate off three seeds would have put it at
    1 in 3 rather than 2 in 8.
    """
    d = ctx.data
    origin = d["seed_path"]
    rows = d["seeds"]
    guards = ["repaired", "legacy"]
    seeds = sorted({int(r["seed"]) for r in rows})
    by = {(r["guard"], int(r["seed"])): r for r in rows}

    ax.set_xlim(-0.55, len(seeds) - 0.45)
    ax.set_ylim(len(guards) - 0.5, -1.15)
    for gi, g in enumerate(guards):
        for si, s in enumerate(seeds):
            r = by[(g, s)]
            sound = r["sound_outer_bound"] == "True"
            ax.add_patch(mpatches.Rectangle(
                (si - 0.44, gi - 0.36), 0.88, 0.72,
                fc="#EDF3F8" if sound else BAD, ec="#FFFFFF", lw=0.9))
            ax.text(si, gi - 0.08, f"{r['n_a_minus']}/{r['n_a_plus']}",
                    ha="center", va="center", fontsize=4.4,
                    color=INK if sound else "#FFFFFF")
            ax.text(si, gi + 0.19,
                    f"{r['n_cutoff_status']} cutoff · {r['n_solves']} solves",
                    ha="center", va="center", fontsize=3.5,
                    color="#888888" if sound else "#FFE9E0")
            if not sound:
                ax.text(si, gi - 0.27, r["falsely_excluded"], ha="center",
                        va="center", fontsize=3.5, color="#FFFFFF")
            ctx.src.src("seed_panel", g, s, int(r["n_a_plus"]), "|A+|", origin,
                        n_a_minus=int(r["n_a_minus"]),
                        sound_outer_bound=sound,
                        falsely_excluded=r["falsely_excluded"],
                        n_cutoff_status=int(r["n_cutoff_status"]),
                        n_solves=int(r["n_solves"]))

    ax.set_xticks(range(len(seeds)))
    ax.set_xticklabels([str(s) for s in seeds], fontsize=FONT_SIZE_ANNOTATION)
    ax.set_yticks(range(len(guards)))
    ax.set_yticklabels(["pruned-status\nguard ON", "guard OFF\n(legacy)"],
                       fontsize=4.4, linespacing=1.2)
    ax.set_xlabel("solver seed", fontsize=FONT_SIZE_AXIS_LABEL, labelpad=1.5)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)

    n_bad = sum(1 for r in rows if r["sound_outer_bound"] != "True")
    ax.text(len(seeds) / 2 - 0.5, -0.92,
            f"superset.per_reaction_scan · iJN1462 carbon sources · reference "
            f"$|A^{{*}}|$ = 10 · {n_bad} of {len(rows)} runs exclude a true "
            f"member, at the SAME seeds under both guards",
            ha="center", va="center", fontsize=4.4, color=BAD)


# ---------------------------------------------------------------------------
PANELS = {
    "case_inventory": _case_inventory,
    "brackets": _brackets,
    "verdict_counts": _verdict_counts,
    "terminal_states": _terminal_states,
    "seed_panel": _seed_panel,
}
