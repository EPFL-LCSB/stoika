#!/usr/bin/env python3
"""Render the guardrail figures from completed evidence; never construct or solve a model.

All outputs are new derivatives in guardrails/. The complete previous
four-route construction figure is retained as S11, and previous supplementary
artwork is copied byte for byte. Exact component stacks use the actual median
ranked trial, not separately computed component medians.
"""
from __future__ import annotations

from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import statistics as st
import textwrap

ROOT = Path(__file__).resolve().parents[4]


def _recorded_names():
    """(folder here, folder as recorded) from recorded_paths.json, longest first."""
    import json
    import os
    spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), "recorded_paths.json")
    with open(spec, encoding="utf-8") as handle:
        prefixes = json.load(handle)["prefixes"]
    pairs = [(new.rstrip("/"), old.rstrip("/")) for old, new in prefixes.items()
             if old.startswith(("results/", "configs/", "data/"))]
    return sorted(pairs, key=lambda pair: -len(pair[0]))


_RECORDED_NAMES = _recorded_names()


def recorded_name(rel):
    """Name a path of this layout as the measurement records name it (the
    working layout they were measured in); other paths are returned unchanged."""
    for new, old in _RECORDED_NAMES:
        if rel == new or rel.startswith(new + "/"):
            return old + rel[len(new):]
    return rel

OUT = ROOT / "figures/strata/guardrails"
RES = ROOT / "results/strata/guardrails"
os.environ["MPLCONFIGDIR"] = str(ROOT / ".cache/strata_mplconfig")
os.environ.setdefault("SOURCE_DATE_EPOCH", "0")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Patch, Rectangle
from matplotlib.text import Text
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
import numpy as np

WIDTH = 170 / 25.4
STRATA, COBRA, NATIVE = "#0072B2", "#E69F00", "#777777"
INK, MUTED, GRID = "#183047", "#4d5b66", "#e5eaed"
PHASE = {"startup": "#b0b0b0", "load": "#56B4E9", "prepare": "#CC79A7",
         "formulate": "#009E73", "translate": "#E69F00", "solve": "#0072B2",
         "extract_check": "#D55E00", "combined": "#6d6d6d"}
ORDER = ["strata__cache", "cobra__union", "cobra__cache", "native__artifact_members"]
NAMES = {"strata__cache": "STRATA\nretained per model", "cobra__cache": "COBRApy\nretained per model",
         "cobra__union": "COBRApy\none combined model", "native__artifact_members": "Gurobi\nsaved solver files"}
COLORS = {k: STRATA if k.startswith("strata") else COBRA if k.startswith("cobra") else NATIVE for k in ORDER}
INPUTS, FIGURES = {}, {}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read(path):
    p = ROOT / path
    INPUTS[recorded_name(str(p.relative_to(ROOT)))] = sha(p)
    return json.loads(p.read_text())


def clean(ax, horizontal=False):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(direction="out", length=3, width=.65, colors=MUTED, labelsize=8.5)
    ax.set_axisbelow(True)
    ax.grid(axis="x" if horizontal else "y", color=GRID, lw=.6)
    for spine in ax.spines.values():
        spine.set_color("#8b98a2")
        spine.set_linewidth(.6)


def panel(fig, x, y, letter, title):
    fig.text(x, y, letter, ha="left", va="top", weight="bold", fontsize=11, color=INK)
    fig.text(x + .035, y, title, ha="left", va="top", weight="bold", fontsize=10, color=INK)


def box(ax, xy, wh, text, color=INK, face="#f5f8fa", size=9, weight="normal", ha="center"):
    x, y = xy
    w, h = wh
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.008,rounding_size=.015",
                              lw=.9, ec=color, fc=face, clip_on=False))
    ax.text(x + w / 2 if ha == "center" else x + .018, y + h / 2, text,
            ha=ha, va="center", color=INK, fontsize=size, weight=weight, linespacing=1.3)


def arrow(ax, a, b, color=MUTED):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=9, lw=.8, color=color))


def save(fig, stem, labels, panels, facts, data=None):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    canvas = fig.bbox
    small, outside = [], []
    for t in fig.findobj(match=Text):
        if not t.get_visible() or not t.get_text().strip():
            continue
        if t.get_fontsize() < 8.49:
            small.append(t.get_text())
        b = t.get_window_extent(renderer)
        if b.x0 < -1 or b.y0 < -1 or b.x1 > canvas.width + 1 or b.y1 > canvas.height + 1:
            outside.append(t.get_text())
    qa = {"passed": not small and not outside, "minimum_text_pt": 8.5,
          "text_below_minimum": small, "text_outside_canvas": outside,
          "canvas_mm": [170, fig.get_figheight() * 25.4]}
    if not qa["passed"]:
        raise ValueError(stem + " QA failed: " + json.dumps(qa))
    formats = {}
    for ext in ["pdf", "svg", "png"]:
        path = OUT / f"{stem}.{ext}"
        metadata = ({"Creator": "STRATA PI revision figure producer", "CreationDate": None, "ModDate": None}
                    if ext == "pdf" else {"Creator": "STRATA PI revision figure producer", "Date": None}
                    if ext == "svg" else {"Software": "STRATA PI revision figure producer"})
        fig.savefig(path, dpi=600, metadata=metadata, bbox_inches=None)
        formats[ext] = {"path": recorded_name(str(path.relative_to(ROOT))), "sha256": sha(path)}
    FIGURES[stem] = {"latex_labels": labels, "pdf": formats["pdf"]["path"],
                     "output_sha256": formats["pdf"]["sha256"], "formats": formats,
                     "panels": panels, "caption_facts": facts, "plotted_data": data or {}, "qa": qa}
    plt.close(fig)


def workflow():
    fig = plt.figure(figsize=(WIDTH, 6.3))
    panel(fig, .025, .98, "A", "From a metabolic network to checked fluxes")
    a = fig.add_axes([.035, .38, .93, .55]); a.axis("off")
    operations = [
        ("startup", "1  Startup", "Start Python and import the libraries."),
        ("load", "2  Load", "Read reactions, metabolites, stoichiometry and bounds."),
        ("prepare", "3  Prepare", "Attach and transform thermodynamic data (TFA only)."),
        ("formulate", "4  Formulate", "Specify FBA/TFA variables, constraints and objective."),
        ("translate", "5  Translate", "Create the solver model from those specifications."),
        ("solve", "6  Solve", "Maximize or minimize the chosen objective."),
        ("extract_check", "7  Extract / check", "Retrieve fluxes; check balance, bounds and objective.")]
    for i, (key, title, definition) in enumerate(operations):
        y = .89 - i * .139
        a.add_patch(Rectangle((.005, y), .98, .111, lw=.6, ec="#cbd5dc", fc="white"))
        a.add_patch(Rectangle((.005, y), .015, .111, lw=0, fc=PHASE[key]))
        a.text(.038, y+.0555, title, ha="left", va="center", fontsize=9, weight="bold", color=INK)
        a.text(.32, y+.0555, definition, ha="left", va="center", fontsize=8.5, color=INK)
        if i < 6:
            arrow(a, (.14, y-.002), (.14, y-.024))
    panel(fig, .025, .345, "B", "Which part of the workflow was timed?")
    b = fig.add_axes([.035, .095, .93, .21]); b.axis("off")
    x0, w = .28, .096
    for j, (key, title, _) in enumerate(operations):
        b.add_patch(Rectangle((x0+j*w, .79), w-.005, .15, fc=PHASE[key], ec="white"))
        b.text(x0+j*w+w/2, .865, str(j+1), ha="center", va="center", fontsize=9,
               color="white" if key in ["solve", "extract_check"] else INK, weight="bold")
    for y, name, active, color in [(.52, "Fixed-problem\nconstruction", [3,4], PHASE["combined"]),
                                   (.28, "Complete cohort\nfirst use", [0,1,3,4,5,6], "#d8e6ec"),
                                   (.04, "Two later conditions\nin the same process", [5,6], "#d8e6ec")]:
        b.text(.255, y+.08, name, ha="right", va="center", fontsize=8.5, color=INK)
        for j in active:
            b.add_patch(Rectangle((x0+j*w, y), w-.005, .16, fc=color, ec="white", hatch="///" if y>.5 else None, lw=.6))
        if y < .1:
            b.add_patch(Rectangle((x0+3*w, y), 2*w-.005, .16, fc="white",
                                  ec=PHASE["formulate"], lw=.9))
            b.text(x0+4*w-.0025, y+.08, "Update only", ha="center", va="center",
                   fontsize=8.5, color=INK)
    fig.text(.035, .055, "The fixed problem is already specified. Cohort models are FBA; no thermodynamic preparation.", fontsize=8.5, color=MUTED)
    fig.text(.035, .026, "Later conditions also update bounds and objectives. Joint timers remain joint in the analysis.", fontsize=8.5, color=MUTED)
    save(fig, "fig1_workflow", ["fig:architecture", "fig:workflow"],
         ["A: seven concrete workflow operations", "B: measured boundaries"],
         {"scope": "Conceptual diagram; widths do not encode measured durations.",
          "fixed_problem": "Biological formulation and lossless coefficient export precede the timer. Recreating generic mathematical objects and translating them to Gurobi are included. Source startup/loading/preparation, original biological formulation, solve and checks are excluded.",
          "cohort": "First use includes process imports, verification, loading, combined framework construction, bound/objective updates, optimization, full-flux checking and output. Native first use also charges file preparation. Later-condition times are subsets of first use; the outlined Update only block denotes bound/objective updates to an existing solver model, not reconstruction or a fresh biological formulation.",
          "joint_timers": "Tested COBRApy reader combines loading and initial solver construction; STRATA cohort timings also aggregate loading, formulation and translation. No fabricated separation is plotted.",
          "palette_source": "STRATA operation palette", "phase_palette": PHASE},
         {"operations": operations})


def construction():
    fig = plt.figure(figsize=(WIDTH, 5.9))
    handles = [Patch(fc=COBRA, label="optlang / Gurobi"), Patch(fc=STRATA, label="STRATA / Gurobi")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.52, 1), ncol=2, frameon=False, fontsize=9)
    plotted = {}
    for ri, (pc, letter, name) in enumerate([("lp", "A", "FBA linear problems"), ("milp", "B", "TFA mixed-integer problems")]):
        top = .915 - ri * .385
        panel(fig, .025, top, letter, name)
        for ci, (case, title) in enumerate([("PUB_EC", "E. coli"), ("PUB_SC", "Yeast"), ("PUB_HS", "Human")]):
            d = read(f"results/strata/benchmark/solve_and_extraction/bench_{case}_{pc}.json")
            cells = {r: [x["wall_s"] for x in d["records"] if x["kind"]=="construction" and x["route"]==r] for r in ["P", "S"]}
            assert all(len(v)==5 for v in cells.values())
            ax = fig.add_axes([.10 + ci*.303, top-.29, .235, .235])
            maximum = max(v for vv in cells.values() for v in vv)
            for j, (route, color) in enumerate([("P", COBRA), ("S", STRATA)]):
                values = cells[route]; median = st.median(values)
                ax.bar(j, median, width=.58, color=color, alpha=.88, zorder=2)
                ax.errorbar(j, median, yerr=[[median-min(values)], [max(values)-median]], fmt="none", color=INK, lw=.7, capsize=2, zorder=3)
                ax.scatter(j+np.linspace(-.09,.09,5), values, s=8, color=INK, zorder=4, alpha=.65)
                ax.text(j, max(values)+maximum*.065, f"{median:.3f}", ha="center", va="bottom", fontsize=8.5, color=INK)
            ax.set_ylim(0, maximum*1.30)
            ax.set_xticks([0,1], ["optlang", "STRATA"])
            ax.set_title(title, fontsize=9, pad=8)
            if ci==0: ax.set_ylabel("Construction time (s)", fontsize=9)
            clean(ax)
            saved = st.median(cells["P"])-st.median(cells["S"])
            ax.text(.5, -.29, f"{saved:.3f} s saved per build", transform=ax.transAxes, ha="center", fontsize=8.5, color=INK, weight="bold")
            plotted[f"{case}/{pc}"]={"values_s":cells,"absolute_s_saved":saved,"ratio_optlang_over_strata":st.median(cells['P'])/st.median(cells['S'])}
    fig.text(.035, .065, "Already specified problem → mathematical objects + solver model. Linear axes; scale varies by model.", fontsize=8.5, color=MUTED)
    fig.text(.035, .032, "Five builds per route. Direct Gurobi controls, solver times and extraction are retained in Figure S11.", fontsize=8.5, color=MUTED)
    save(fig, "fig2_construction", ["fig:construction"], ["A: three FBA problems", "B: three TFA problems"],
         {"boundary": "Complete in-process builder invocation from an already loaded identical lossless registry through native update. No source loading, thermodynamic preparation, original biological formulation/export, process startup, solve or extraction/check.",
          "statistics": "Bar = median; error bar = observed min–max; dots = all five construction repetitions. Independent linear y scales, seconds.",
          "comparison": "Supported optlang empty constraints plus set_linear_coefficients (route P) versus STRATA generic mathematical objects plus production Gurobi translator (route S). Both receive identical previously specified LP/TFA coefficients; no claim of independent preparation equivalence.",
          "controls": "All original four-route measurements and panels copied without modification to S11. Direct Gurobi remains faster in construction.",
          "timer_source": "scripts/strata/benchmark/arch_bench.py; scripts/strata/benchmark/arch_routes.py"}, plotted)


def cohort_design():
    fig = plt.figure(figsize=(WIDTH, 6.25))
    panel(fig, .025, .98, "A", "One workload, four ways to construct and retain solver models")
    a=fig.add_axes([.035,.70,.93,.215]);a.axis("off")
    box(a,(.005,.31),(.29,.58),"100 independent\nmetabolic models",size=10,weight="bold")
    box(a,(.355,.31),(.26,.58),"3 nutrient-bound\nconditions",size=10,weight="bold")
    box(a,(.675,.31),(.315,.58),"1, 3, 10 or 30\nrequested maximizations",size=9.5,weight="bold")
    arrow(a,(.30,.60),(.35,.60));arrow(a,(.62,.60),(.67,.60))
    a.text(.5,.08,"Growth first; secretion capacity at ≥90% of that growth optimum.",ha="center",fontsize=9,color=INK)
    panel(fig,.025,.67,"B","Construction and reuse strategies")
    b=fig.add_axes([.035,.11,.93,.51]);b.axis("off")
    cards=[(.005,.525,.475,.445,"STRATA: retained per model",STRATA,"members"),
           (.515,.525,.475,.445,"COBRApy: retained per model",COBRA,"members"),
           (.005,.025,.475,.445,"COBRApy: one combined model",COBRA,"union"),
           (.515,.025,.475,.445,"Gurobi: saved solver files",NATIVE,"files")]
    for x,y,w,h,title,color,kind in cards:
        box(b,(x,y),(w,h),"",color=color,face="white")
        b.text(x+w/2,y+h-.055,title,ha="center",va="center",fontsize=9,weight="bold",color=INK)
        if kind=="members":
            for j,t in enumerate(["M1","M2","…","M100"]):
                box(b,(x+.025+j*.109,y+.18),(.097,.13),t,color=color,face="#f4f7f9",size=8.5)
            b.text(x+w/2,y+.085,"Construct once; update bounds\nand objectives in memory.",ha="center",va="center",fontsize=8.5,color=INK)
        elif kind=="union":
            box(b,(x+.03,y+.17),(.415,.15),"M1   |   M2   |   …   |   M100",color=color,size=8.5)
            b.text(x+w/2,y+.077,"Activate one member; close bounds\nof the other members.",ha="center",va="center",fontsize=8.5,color=INK)
        else:
            box(b,(x+.025,y+.19),(.175,.11),"MPS files",color=NATIVE,size=9)
            box(b,(x+.28,y+.19),(.17,.11),"Solver models",color=NATIVE,size=8.5)
            arrow(b,(x+.205,y+.245),(x+.275,y+.245))
            b.text(x+w/2,y+.077,"Build and save once; load and retain.\nFile preparation charged on first use.",ha="center",va="center",fontsize=8.5,color=INK)
    fig.text(.035,.067,"Every strategy uses the same Gurobi settings and full-flux checks after construction.",fontsize=8.5,color=MUTED)
    fig.text(.035,.032,"Three paired technical blocks: 48 fresh jobs. Missing endpoints and non-growing states remain explicit.",fontsize=8.5,color=MUTED)
    p=read("configs/strata/cohort/query_budget/pilot_policy.json")
    s=read("results/strata/cohort/query_budget/confirm/summary.json")
    save(fig,"fig3_cohort_design",["fig:cohort_design"],["A: model/condition/objective design","B: four construction and reuse strategies"],
         {"models":100,"conditions":3,"requested_budgets":[1,3,10,30],"technical_blocks":3,"full_jobs":48,
          "scope":"100 independent models, not an ecological community with cross-feeding. Combined-model strategy is a computational union with member masks; other members have closed bounds.",
          "objectives":"Condition-specific growth maximization first; selected secretion-capacity maximizations subject to at least90% of accepted growth optimum minus1e-7. Unavailable selected endpoints are not replaced; secretion queries are skipped after nonpositive growth. Requested budget is not actual accepted solve count.",
          "reuse":"Retained bounds, objective updates, warm solver state and exact-state memoization are allowed; no forced identical re-solves or artificial topology changes.",
          "files":"Independent direct Gurobi matrix-API producer writes member MPS models and source/name/hash sidecars, no saved basis or solution. Preparation charged to first use; query-budget native figure uses a derived preparation+worker sum.",
          "protocol":"configs/strata/cohort/query_budget/pilot_policy.json"},
         {"counts_per_budget":s["parity"].get("counts_per_budget",s.get("counts_per_budget",{})),"conditions":p["conditions"],"requested_vs_executed_scope":s.get("interpretation_scope")})


def query_budget(payload):
    rows=payload["rows"]; budgets=[1,3,10,30];blocks=[0,1,2]
    armmap={"strata_cache":"strata__cache","cobra_cache":"cobra__cache","cobra_union":"cobra__union","native_files":"native__artifact_members"}
    by={(r['budget'],r['block'],armmap[r['strategy']]):r for r in rows}
    assert len(by)==48
    fig=plt.figure(figsize=(WIDTH,6.45))
    markers={"strata__cache":"o","cobra__cache":"s","cobra__union":"^","native__artifact_members":"D"}
    lines={"strata__cache":"-","cobra__cache":":","cobra__union":"-","native__artifact_members":"--"}
    fig.legend(handles=[Line2D([],[],c=COLORS[a],marker=markers[a],ls=lines[a],label=NAMES[a].replace('\n',': '),ms=4) for a in ORDER],
               loc="upper center",bbox_to_anchor=(.53,1),ncol=2,frameon=False,fontsize=8.5,columnspacing=1.2)
    def points(ax,cells,color,marker,line):
        med=np.asarray([st.median(c) for c in cells]);lo=[min(c) for c in cells];hi=[max(c) for c in cells]
        ax.plot(budgets,med,c=color,marker=marker,ls=line,ms=4,lw=1.1)
        ax.errorbar(budgets,med,yerr=[med-lo,np.asarray(hi)-med],fmt="none",ecolor=color,lw=.7,capsize=2)
    def xaxis(ax,short=False):
        ax.set_xscale("log");ax.set_xlim(.8,37);ax.xaxis.set_major_locator(FixedLocator(budgets));ax.xaxis.set_major_formatter(FixedFormatter([str(x)for x in budgets]));ax.xaxis.set_minor_locator(NullLocator());ax.set_xlabel("Requested maximizations" if short else "Requested maximizations per model and condition",fontsize=9);clean(ax)
    panel(fig,.025,.905,"A","Complete first-use time")
    a=fig.add_axes([.12,.535,.84,.30])
    for arm in ORDER:points(a,[[by[q,k,arm]['first_use_s'] for k in blocks]for q in budgets],COLORS[arm],markers[arm],lines[arm])
    a.set_ylim(0,max(r['first_use_s']for r in rows)*1.12);a.set_ylabel("Elapsed time (s)",fontsize=9);xaxis(a)
    a.text(.025,.025,"11.05–66.08 s saved versus the faster tested COBRApy strategy",transform=a.transAxes,fontsize=8.5,color=INK)
    panel(fig,.025,.415,"B","Faster COBRApy / STRATA")
    panel(fig,.54,.415,"C","Construction share")
    b=fig.add_axes([.12,.135,.335,.21]);c=fig.add_axes([.64,.135,.32,.21])
    best={q:min(['cobra__cache','cobra__union'],key=lambda arm:st.median(by[q,k,arm]['first_use_s']for k in blocks))for q in budgets}
    ratios=[[by[q,k,best[q]]['first_use_s']/by[q,k,'strata__cache']['first_use_s']for k in blocks]for q in budgets]
    points(b,ratios,COBRA,'o','-');b.axhline(1,c=MUTED,ls='--',lw=.7);b.set_ylim(.9,max(v for cell in ratios for v in cell)*1.12);b.set_ylabel("Elapsed-time ratio",fontsize=9);xaxis(b,True)
    fractions={}
    for arm in ["strata__cache","cobra__union","cobra__cache"]:
        cells=[[100*by[q,k,arm]['construction_s']/by[q,k,arm]['first_use_s']for k in blocks]for q in budgets]
        fractions[arm]=cells;points(c,cells,COLORS[arm],markers[arm],lines[arm])
    c.set_ylim(0,100);c.set_ylabel("Construction / first use (%)",fontsize=9);xaxis(c,True)
    fig.text(.035,.052,"Points: medians; intervals: observed min–max over three paired technical blocks.",fontsize=8.5,color=MUTED)
    fig.text(.035,.022,"Saved-file first use includes separately timed preparation. Connecting lines are not predictions.",fontsize=8.5,color=MUTED)
    save(fig,"fig4_query_budget",["fig:query_budget"],["A: full first use","B: paired fastest-COBRApy ratios","C: construction share"],
         {"statistics":"A: median and min–max of three actual jobs per strategy/budget. B: select faster COBRApy strategy by its median at each budget, then plot the three within-block ratios to STRATA; points are medians of those ratios, not ratios of medians. C: construction/fullfirstuse percentage per actualjob, median and min–max.",
          "unchanged_numeric_evidence":True,"native":"Preparation-inclusive native elapsed time is an explicit derived sum of separately measured common preparation and budget worker wall times. It is not one enclosing timer.",
          "savings":"Reduction in medians versus faster tested COBRApy:11.0473707,14.9913856,36.9960255,66.0791671 seconds at1,3,10,30 requested maximizations.",
          "scope":"One host; exploratory technical workload characterization. Common native optimization after own-framework construction. Full source-flux checks and witness writing charged. No crossover extrapolation."},
         {"rows":rows,"selected_cobra":best,"paired_ratios":ratios,"construction_percent":fractions})


def cohort(audit):
    raw=[r for r in audit['phase_breakdown']['raw_trials'] if r['campaign']=='C4']
    by=defaultdict(list)
    for r in raw:by[r['arm']].append(r)
    categories=[("inputs_setup","Input reading + condition setup",PHASE['load'],"//"),
                ("construction","Problem construction / file loading",PHASE['combined'],"///"),
                ("updates_checks","Updates, input checks + answer handling",PHASE['formulate'],"//"),
                ("solve","Optimization",PHASE['solve'],None),
                ("extract_check","Flux extraction + checking",PHASE['extract_check'],None),
                ("other","Other overhead (residual)",PHASE['startup'],None)]
    def full_components(r):
        c={"inputs_setup":r['common_input_loading_and_audit_setup_s']+r['union_coordinates_and_serialization_s'],
           "construction":r['own_framework_loading_construction_or_file_reload_s'],
           "updates_checks":r['solver_input_checks_and_growth_floor_setup_s']+r['condition_bound_updates_and_checks_s']+r['objective_and_growth_floor_updates_s'],
           "solve":r['optimization_wall_s'],"extract_check":r['full_flux_extraction_and_check_s']}
        if r['arm']=='native__artifact_members':
            prep=read(f"results/strata/cohort/confirmation/confirm/artifacts_b{r['block']}/members_preparation.json")
            c['inputs_setup']+=prep['common_source_read_seconds']
            c['construction']+=sum(v['construction_seconds']for v in prep['members'].values())
            c['updates_checks']+=sum(v['input_gate_seconds']for v in prep['members'].values())
        c['other']=r['total_firstuse_s']-sum(c.values())
        assert min(c.values())>=0 and abs(sum(c.values())-r['total_firstuse_s'])<1e-7
        return c
    def later_components(r):
        p=r['later_two_condition_components'];c={"inputs_setup":0.,"construction":p['construction_s'],
           "updates_checks":p['input_checks_and_floor_setup_s']+p['condition_bound_updates_and_checks_s']+p['objective_and_growth_floor_updates_s'],
           "solve":p['optimization_wall_s'],"extract_check":p['full_flux_extraction_and_check_s']}
        c['other']=p['total_s']-sum(c.values());assert min(c.values())>=-1e-6
        return c
    chosen={arm:sorted(by[arm],key=lambda r:r['total_firstuse_s'])[2]for arm in ORDER}
    later={arm:sorted(by[arm],key=lambda r:r['later_two_condition_components']['total_s'])[2]for arm in ORDER}
    stacks={'firstuse':{arm:full_components(chosen[arm])for arm in ORDER},'later':{arm:later_components(later[arm])for arm in ORDER}}
    fig=plt.figure(figsize=(WIDTH,7.55))
    panel(fig,.025,.985,"A","First use: all three conditions, including construction")
    panel(fig,.025,.705,"B","Two later conditions on retained solver models")
    panel(fig,.025,.435,"C","Peak memory of the worker processes")
    a=fig.add_axes([.235,.765,.72,.175]);b=fig.add_axes([.235,.49,.72,.17]);c=fig.add_axes([.235,.225,.72,.17])
    plotdata={}
    for ax,kind,sel,boundary in [(a,'firstuse',chosen,'total_firstuse_s'),(b,'later',later,'later')]:
        for i,arm in enumerate(ORDER):
            left=0
            for key,_,color,hatch in categories:
                value=stacks[kind][arm][key]
                if value>0:ax.barh(i,value,left=left,height=.58,color=color,edgecolor='white',lw=.55,hatch=hatch)
                left+=value
            values=[r['total_firstuse_s']if kind=='firstuse'else r['later_two_condition_components']['total_s']for r in by[arm]]
            med=st.median(values);assert abs(left-med)<1e-7
            ax.errorbar(med,i,xerr=[[med-min(values)],[max(values)-med]],fmt='none',ecolor=INK,lw=.8,capsize=2,zorder=4)
            ax.scatter(values,i+np.linspace(-.12,.12,len(values)),s=9,color=INK,zorder=5)
            ax.text(max(values)+max(v for aa in ORDER for v in [rr['total_firstuse_s']if kind=='firstuse'else rr['later_two_condition_components']['total_s']for rr in by[aa]])*.025,i,f'{med:.2f}',va='center',fontsize=8.5,color=INK)
            plotdata.setdefault(kind,{})[arm]={'median_total_s':med,'total_values_s':values,'component_trial_block':sel[arm]['block'],'components_s':stacks[kind][arm]}
        maximum=max(rr['total_firstuse_s']if kind=='firstuse'else rr['later_two_condition_components']['total_s']for arm in ORDER for rr in by[arm])
        ax.set_xlim(0,maximum*1.15);ax.set_ylim(3.65,-.65);ax.set_yticks(range(4),[NAMES[x]for x in ORDER]);ax.set_xlabel('Elapsed time (s)',fontsize=9);clean(ax,True);ax.tick_params(axis='y',length=0)
        ax.set_xticks([0,20,40,60,80,100] if kind=='firstuse' else [0,5,10,15,20])
    memory={}
    for i,arm in enumerate(ORDER):
        values=[]
        for r in by[arm]:
            value=r['memory']['execution_local_worker_peak_mib']
            if arm=='native__artifact_members':
                prep=read(f"results/strata/cohort/confirmation/confirm/artifacts_b{r['block']}/members_preparation.json")
                value=max(value,prep['execution_local_memory_before_final_write']['VmHWM_bytes']/2**20)
            values.append(value)
        med=st.median(values);c.barh(i,med,height=.58,color=COLORS[arm],alpha=.88)
        c.errorbar(med,i,xerr=[[med-min(values)],[max(values)-med]],fmt='none',ecolor=INK,lw=.8,capsize=2)
        c.scatter(values,i+np.linspace(-.12,.12,5),s=9,color=INK,zorder=3)
        c.text(max(values)+55,i,f'{med:,.0f}',va='center',fontsize=8.5,color=INK);memory[arm]={'values_mib':values,'median_mib':med}
    c.set_xlim(0,2700);c.set_ylim(3.65,-.65);c.set_yticks(range(4),[NAMES[x]for x in ORDER]);c.set_xlabel('Peak process memory (MiB)',fontsize=9);clean(c,True);c.tick_params(axis='y',length=0)
    c.set_xticks([0,500,1000,1500,2000,2500])
    handles=[Patch(fc=color,ec='white',hatch=hatch,label=label)for _,label,color,hatch in categories]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.095),ncol=2,frameon=False,fontsize=8.5,columnspacing=1.2,handlelength=1.8)
    fig.text(.035,.073,'Stacks: trial with median total time for each strategy. Dots: all five trials.',fontsize=8.5,color=MUTED)
    fig.text(.035,.045,'Hatching marks combined operations. No thermodynamic preparation is needed for these FBA models.',fontsize=8.5,color=MUTED)
    fig.text(.035,.017,'Saved-file memory is the larger of preparation and analysis process peaks, not their sum.',fontsize=8.5,color=MUTED)
    save(fig,'fig5_cohort',['fig:cohort'],['A: exact first-use decomposition','B: exact later-condition decomposition','C: nonadditive process peak memory'],
         {'cohort':'Historical independent C4:100models,3conditions,5pairedtechnicalblocks,20jobs. Distinct from the newer query-budget campaign.',
          'statistics':'A/B: stacked components from the actual median-ranked total trial for that strategy/boundary; all5totaldots and observedmin–max shown. Component medians are not stacked. Median-ranked block can differ between firstuse andlaterconditions. A andB overlapping intervals: B is included inA.',
          'components':'Input reading + condition setup includes common source/condition-matrix setup plus union coordinate generation/serialization; construction/file loading includes own-framework load+formulate+translate, or native producer construction+query file loading. Updates, input checks + answer handling includes initial native input checks and growth-floor creation, bound switching, and the checked-answer interval minus optimization and full-flux extraction/checking. This last difference includes objective/floor updates, status handling and other small per-answer work; it is not a pure setter timer. Optimization is measured wall time around optimize; extract/check is measured full-flux retrieval+source checks. Other overhead (residual) is total elapsed time minus the identified components, including process imports/verification/final metadata, cleanup, file I/O and remaining bookkeeping.',
          'native':'Preparation-inclusive native firstuse uses single enclosing producerlaunch→queryworkerexit timer. Independently recorded producer source-read/construction/inputcheck components are included; remaining producer time remains other. No basis/solution saved.',
          'memory':'Linux /proc/self/status VmHWM through cleanup beforefinalJSONwrite, executionlocalprocesspeak. For sequential nativeproducer/query workers take max, excluding coordinator. Not additive and not attributable to elementaryoperations.',
          'palette':'Inherited old phase colors; combined construction gray hatch, input/setup sky-blue hatch, updates/input checks/answer handling green hatch, optimization blue, flux checking vermillion, other overhead residual gray. These groups do not imply recovery of seven separate phase timers.',
          'component_sum_checks':'Every A/B component stack asserted to sum to its exact measured median total within1e-7seconds.'},
         {'timing':plotdata,'memory':memory,'component_categories':categories})


def copy_supplement(previous):
    mapping={k:k for k in previous['figures']if k.startswith('figS')}
    mapping['fig2_construction']='figS11_direct_controls'
    mapping['fig1_architecture']='figS12_architecture'
    for old,new in mapping.items():
        item=json.loads(json.dumps(previous['figures'][old]));formats={}
        for ext,source in item['formats'].items():
            path=ROOT/source['path'];assert sha(path)==source['sha256'];INPUTS[recorded_name(str(path.relative_to(ROOT)))]=sha(path)
            target=OUT/f'{new}.{ext}';shutil.copyfile(path,target);assert sha(target)==sha(path)
            formats[ext]={'path':recorded_name(str(target.relative_to(ROOT))),'sha256':sha(target)}
        item.update(formats=formats,pdf=formats['pdf']['path'],output_sha256=formats['pdf']['sha256'],editorial_origin={'operation':'byte-identical copy','source_stem':old,'source_pdf_sha256':previous['figures'][old]['output_sha256']})
        if new=='figS11_direct_controls':item['latex_labels']=['fig:direct_controls']
        if new=='figS12_architecture':item['latex_labels']=['fig:architecture_detail']
        FIGURES[new]=item


def integrate_guardrails():
    d=read('results/strata/guardrails/manifest_guardrails.json')
    formats={}
    for path,digest in d['outputs'].items():
        p=ROOT/path;assert sha(p)==digest
        INPUTS[path]=digest;formats[p.suffix[1:]]={'path':path,'sha256':digest}
    for path,digest in {**d['input_sha256'],**d['source_sha256']}.items():
        assert sha(ROOT/path)==digest;INPUTS[path]=digest
    FIGURES['figS13_guardrails']={'latex_labels':['fig:guardrails'],'pdf':formats['pdf']['path'],
      'output_sha256':formats['pdf']['sha256'],'formats':formats,
      'panels':['A: supported update scope','B: controlled synthetic checks'],
      'caption_facts':{'caption':d['caption'],'limitations':d['limitations'],
                       'new_solver_calls':d['new_solver_calls'],'native_solver_initializations':d['native_solver_initializations']},
      'plotted_data':d['plotted_counts'],
      'qa':{'passed':not d['text_under_minimum'] and not d['text_outside_canvas'],
            'minimum_text_pt':d['minimum_font_pt'],'canvas_mm':[d['width_mm'],d['height_mm']],
            'text_below_minimum':d['text_under_minimum'],'text_outside_canvas':d['text_outside_canvas']},
      'editorial_origin':{'operation':'new controlled guardrail illustration','manifest':'results/strata/guardrails/manifest_guardrails.json'}}


def main():
    OUT.mkdir(parents=True,exist_ok=True);RES.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.family':'Liberation Sans','font.size':9,'axes.labelsize':9,'xtick.labelsize':8.5,'ytick.labelsize':8.5,'legend.fontsize':8.5,
                         'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','hatch.linewidth':.35,'figure.facecolor':'white','savefig.facecolor':'white','axes.unicode_minus':True})
    previous=read('results/strata/figure_manifests/workload/figure_manifest.json')
    payload=read('results/strata/figure_manifests/workload/paper_payload.json')
    audit=read('results/strata/guardrails/timing_audit.json')
    workflow();construction();cohort_design();query_budget(payload);cohort(audit);copy_supplement(previous);integrate_guardrails()
    for path,digest in INPUTS.items():assert sha(ROOT/path)==digest,f'Input changed: {path}'
    manifest={'schema_version':1,'created_utc':datetime.now(timezone.utc).isoformat(),'producer':recorded_name(str(Path(__file__).relative_to(ROOT))),
              'producer_sha256':sha(Path(__file__)),'new_solver_calls':0,'historical_sources_modified':False,'input_sha256':INPUTS,
              'main_order':['fig1_workflow','fig2_construction','fig3_cohort_design','fig4_query_budget','fig5_cohort'],
              'supplementary_order':[k for k in FIGURES if k.startswith('figS')],'figures':FIGURES,
              'style':{'width_mm':170,'new_figure_minimum_text_pt':8.5,'framework_colors':{'STRATA':STRATA,'optlang_COBRApy':COBRA,'direct_Gurobi':NATIVE},'phase_colors':PHASE,
                       'historical_supplementary_copied_unchanged':True},'tables_data':previous.get('tables_data',{})}
    path=RES/'figure_manifest.json';path.write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({'status':'passed','new_main_figures':5,'copied_supplementary':12,'new_supplementary':1,'manifest':recorded_name(str(path.relative_to(ROOT))),'inputs':len(INPUTS),'new_solver_calls':0},indent=2))


if __name__=='__main__':main()
