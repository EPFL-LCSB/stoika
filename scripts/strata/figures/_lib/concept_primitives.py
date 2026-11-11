#!/usr/bin/env python3
"""Draw the two revised conceptual figures from audited, existing evidence.

All artwork is original vector geometry.  No models are constructed or solved.
Earlier artwork, scientific data and manuscript sources are read-only.
"""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path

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

OUT = ROOT / "figures/strata/concept_figures"
RES = ROOT / "results/strata/concept_figures"
os.environ["MPLCONFIGDIR"] = str(ROOT / ".cache/strata_mplconfig")
os.environ.setdefault("SOURCE_DATE_EPOCH", "0")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import (
    Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, PathPatch,
    Polygon, Rectangle,
)
from matplotlib.path import Path as MplPath
from matplotlib.text import Text

W, MIN_PT = 170.0, 8.5
INK, MUTED, GRID = "#183047", "#4d5b66", "#e5eaed"
STRATA, COBRA, NATIVE = "#0072B2", "#E69F00", "#777777"
PHASE = {
    "startup": "#b0b0b0", "load": "#56B4E9", "prepare": "#CC79A7",
    "formulate": "#009E73", "translate": "#E69F00", "solve": "#0072B2",
    "extract_check": "#D55E00", "combined": "#6d6d6d",
}
FIGURES, INPUTS = {}, {}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    p = ROOT / path
    INPUTS[recorded_name(str(p.relative_to(ROOT)))] = sha(p)
    return json.loads(p.read_text())


def pale(color, fraction=.10):
    return tuple(1 - fraction * (1 - c) for c in to_rgb(color))


def figure(height):
    fig = plt.figure(figsize=(W / 25.4, height / 25.4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, W), ylim=(height, 0))
    ax.axis("off")
    return fig, ax


def text(ax, x, y, label, size=MIN_PT, bold=False, color=INK,
         ha="left", va="top", **kw):
    return ax.text(x, y, label, fontsize=size,
                   fontweight="bold" if bold else "normal", color=color,
                   ha=ha, va=va, linespacing=1.17, **kw)


def panel(ax, y, letter, title):
    text(ax, 3.5, y, letter, size=11, bold=True)
    text(ax, 10.5, y + .25, title, size=9.8, bold=True)


def box(ax, x, y, w, h, color=GRID, fill="white", radius=1.4, lw=.8):
    patch = FancyBboxPatch((x, y), w, h,
                          boxstyle=f"round,pad=0,rounding_size={radius}",
                          linewidth=lw, edgecolor=color, facecolor=fill)
    ax.add_patch(patch)
    return patch


def line(ax, points, color=INK, lw=.9, **kw):
    return ax.plot([p[0] for p in points], [p[1] for p in points],
                   color=color, linewidth=lw, solid_capstyle="round", **kw)


def arrow(ax, x0, y0, x1, y1, color=MUTED, lw=.8, scale=8):
    patch = FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                            mutation_scale=scale, linewidth=lw,
                            color=color, shrinkA=0, shrinkB=0)
    ax.add_patch(patch)
    return patch


def network(ax, cx, cy, scale=1, color=PHASE["load"], dark=INK, flux=False):
    """Small metabolite/reaction drawing; links are illustrative, not data."""
    pts = [(-5,-.5),(-2.3,-3.0),(1.1,-1.4),(4.8,-3.2),
           (-1.3,2.1),(3.2,2.9),(6,.5)]
    edges = [(0,1),(1,2),(2,3),(2,4),(4,5),(3,6),(5,6)]
    for i,j in edges:
        x0,y0 = pts[i]; x1,y1=pts[j]
        if flux:
            arrow(ax,cx+x0*scale,cy+y0*scale,cx+x1*scale,cy+y1*scale,
                  color=color,lw=1.2,scale=5)
        else:
            line(ax,[(cx+x0*scale,cy+y0*scale),(cx+x1*scale,cy+y1*scale)],dark,.8)
    for x,y in pts:
        ax.add_patch(Circle((cx+x*scale,cy+y*scale),.82*scale,
                            fc=pale(color,.32),ec=color,lw=.8))


def bacterium(ax, cx, cy, w=19, h=10, color=PHASE["load"], tilt=0,
              with_network=True):
    """Rod-shaped cell, double membrane and original internal network."""
    # The cell is deliberately not an enclosing rectangle/card.
    angle=math.radians(tilt)
    trans=matplotlib.transforms.Affine2D().rotate_around(cx,cy,angle)+ax.transData
    outer=FancyBboxPatch((cx-w/2,cy-h/2),w,h,
                         boxstyle=f"round,pad=0,rounding_size={h/2}",
                         ec=color,fc=pale(color,.09),lw=1.05,transform=trans)
    inner=FancyBboxPatch((cx-w/2+.8,cy-h/2+.8),w-1.6,h-1.6,
                         boxstyle=f"round,pad=0,rounding_size={(h-1.6)/2}",
                         ec=color,fc="none",lw=.4,alpha=.62,transform=trans)
    ax.add_patch(outer); ax.add_patch(inner)
    if with_network:
        # Rotate the internal network in the same coordinate frame.
        local=[(-.31,0),(-.12,-.22),(.08,-.08),(.29,-.24),
               (-.05,.24),(.26,.22)]
        edges=[(0,1),(1,2),(2,3),(2,4),(4,5)]
        coords=[(cx+x*w,cy+y*h)for x,y in local]
        for i,j in edges:
            artists=line(ax,[coords[i],coords[j]],color,.7)
            for a in artists:a.set_transform(trans)
        for x,y in coords:
            ax.add_patch(Circle((x,y),.58,ec=color,fc="white",lw=.65,transform=trans))


def terminal(ax,cx,cy,color):
    box(ax,cx-6.7,cy-4.8,13.4,9.6,color=color,fill=pale(color,.12),radius=.9)
    line(ax,[(cx-6.5,cy-2.7),(cx+6.5,cy-2.7)],color,.65)
    for i in range(3):ax.add_patch(Circle((cx-5.1+i*1.3,cy-3.7),.3,fc=color,ec="none"))
    line(ax,[(cx-4.5,cy-1),(cx-2.4,cy+.7),(cx-4.5,cy+2.4)],INK,1.1)
    line(ax,[(cx-.4,cy+2.5),(cx+3.9,cy+2.5)],INK,1.1)


def thermo_data(ax,cx,cy,color):
    # A sheet of data and a simple thermometer make preparation concrete.
    box(ax,cx-6.5,cy-5.4,9.2,10.5,color=color,fill=pale(color,.08),radius=.6)
    for i in range(4):
        line(ax,[(cx-5.1,cy-3.6+2.1*i),(cx+.9,cy-3.6+2.1*i)],color,.65)
    for j in range(2):
        line(ax,[(cx-3.0+2.0*j,cy-3.7),(cx-3.0+2.0*j,cy+2.8)],color,.45)
    box(ax,cx+3.5,cy-4.9,2.1,8,color=color,fill="white",radius=1)
    line(ax,[(cx+4.55,cy-2.8),(cx+4.55,cy+2.6)],color,1.2)
    ax.add_patch(Circle((cx+4.55,cy+3.5),1.6,ec=color,fc=pale(color,.42),lw=.85))


def mathematical_problem(ax,cx,cy,color):
    box(ax,cx-6.5,cy-5.5,13,11,color=color,fill=pale(color,.07),radius=.7)
    # Three variables and their coefficient links, rather than tiny text.
    for i in range(3):
        x=cx-4+i*4
        ax.add_patch(Circle((x,cy-2.3),1.25,ec=color,fc=pale(color,.23),lw=.8))
        line(ax,[(x,cy-.8),(cx-3.6+i*2.5,cy+2.7)],color,.65)
    for y in [cy+1.0,cy+3.2]:
        line(ax,[(cx-4.7,y),(cx+4.7,y)],color,.8)
    line(ax,[(cx+2.9,cy+.2),(cx+4.7,cy+1),(cx+2.9,cy+1.8)],color,.65)


def matrix(ax,cx,cy,color):
    line(ax,[(cx-6.6,cy-5.5),(cx-7.5,cy-5.5),(cx-7.5,cy+5.5),(cx-6.6,cy+5.5)],color,1.05)
    line(ax,[(cx+6.6,cy-5.5),(cx+7.5,cy-5.5),(cx+7.5,cy+5.5),(cx+6.6,cy+5.5)],color,1.05)
    occupied={(0,0),(0,3),(1,1),(1,2),(2,0),(2,2),(3,1),(3,3)}
    for r in range(4):
        for c in range(4):
            ax.add_patch(Rectangle((cx-5.5+c*3,cy-4.8+r*2.6),2,1.7,
                                   ec="none",fc=color if (r,c)in occupied else pale(color,.15)))


def optimize_icon(ax,cx,cy,color):
    line(ax,[(cx-7,cy+5),(cx-7,cy-5.7)],MUTED,.8)
    line(ax,[(cx-7,cy+5),(cx+7.2,cy+5)],MUTED,.8)
    poly=[(cx-5.7,cy+4),(cx-4.2,cy-1.3),(cx+1.1,cy-4.1),(cx+5.2,cy-.4),(cx+3.0,cy+4)]
    ax.add_patch(Polygon(poly,ec=color,fc=pale(color,.17),lw=.8))
    arrow(ax,cx-3.5,cy+2.3,cx+1,cy-3.1,color=color,lw=1.0,scale=8)
    ax.add_patch(Circle((cx+1.1,cy-4.1),.95,ec="white",fc=color,lw=.6))


def checked_flux(ax,cx,cy,color):
    network(ax,cx-1.7,cy,scale=.82,color=color,dark=color,flux=True)
    ax.add_patch(Circle((cx+5.6,cy+3.1),2.5,ec=color,fc="white",lw=.8))
    line(ax,[(cx+4.2,cy+3.1),(cx+5.2,cy+4.1),(cx+7.0,cy+1.9)],color,1.3)


def flask(ax,cx,cy,color,oxygen=False):
    # Coordinates define a recognisable nutrient-medium flask.
    points=[(cx-1.6,cy-7),(cx-1.6,cy-2),(cx-5.2,cy+4.5),
            (cx-4.7,cy+6),(cx+4.7,cy+6),(cx+5.2,cy+4.5),
            (cx+1.6,cy-2),(cx+1.6,cy-7)]
    ax.add_patch(Polygon(points,closed=True,ec=color,fc="white",lw=.95,joinstyle="round"))
    broth=[(cx-3.9,cy+2.3),(cx+3.9,cy+2.3),(cx+4.55,cy+4.6),
           (cx+4.1,cy+5.1),(cx-4.1,cy+5.1),(cx-4.55,cy+4.6)]
    ax.add_patch(Polygon(broth,closed=True,ec="none",fc=pale(color,.32)))
    line(ax,[(cx-2.2,cy-7),(cx+2.2,cy-7)],color,1)
    for ox,oy in [(-1.8,3.4),(.2,4.2),(2,3.2)]:
        ax.add_patch(Circle((cx+ox,cy+oy),.37,fc=color,ec="none"))
    if oxygen:
        for dx,dy,r in [(3.3,-5,.65),(4.3,-7,.48)]:
            ax.add_patch(Circle((cx+dx,cy+dy),r,fc="white",ec=color,lw=.7))


def model_tile(ax,cx,cy,color,w=12,h=10):
    box(ax,cx-w/2,cy-h/2,w,h,color=color,fill=pale(color,.06),radius=1)
    network(ax,cx-.4,cy,scale=.58,color=color,dark=color)


def saved_files(ax,cx,cy,color):
    for shift in [1.1,0]:
        box(ax,cx-5.8+shift,cy-5.3-shift,11.2,10.6,color=color,fill="white",radius=.5)
    for j in range(3):line(ax,[(cx-3.5,cy-2.8+j*2.2),(cx+3.1,cy-2.8+j*2.2)],color,.7)


def save(fig,stem,labels,panels,facts,data):
    fig.canvas.draw(); renderer=fig.canvas.get_renderer(); canvas=fig.bbox
    visible=[t for t in fig.findobj(Text)if t.get_visible()and t.get_text().strip()]
    small=[t.get_text()for t in visible if t.get_fontsize()<MIN_PT-.01]
    outside=[]
    text_bounds=[]
    for t in visible:
        b=t.get_window_extent(renderer)
        text_bounds.append({"text":t.get_text(),"fontsize_pt":t.get_fontsize(),
                            "bounds_px":[b.x0,b.y0,b.x1,b.y1]})
        if b.x0<-.6 or b.y0<-.6 or b.x1>canvas.width+.6 or b.y1>canvas.height+.6:
            outside.append(t.get_text())
    if small or outside:raise ValueError(f"{stem}: text QA failed {small=}, {outside=}")
    formats={}
    for ext in ["pdf","svg","png"]:
        p=OUT/f"{stem}.{ext}"
        meta=({"Creator":"STRATA v8 conceptual figure producer","CreationDate":None,"ModDate":None}if ext=="pdf"
              else{"Creator":"STRATA v8 conceptual figure producer","Date":None}if ext=="svg"
              else{"Software":"STRATA v8 conceptual figure producer"})
        fig.savefig(p,dpi=450,metadata=meta,bbox_inches=None)
        formats[ext]={"path":recorded_name(str(p.relative_to(ROOT))),"sha256":sha(p)}
    FIGURES[stem]={"latex_labels":labels,"panels":panels,"formats":formats,
                   "pdf":formats["pdf"]["path"],"output_sha256":formats["pdf"]["sha256"],
                   "caption_facts":facts,"plotted_data":data,
                   "qa":{"status":"passed_programmatic_text_checks","minimum_text_pt":MIN_PT,
                         "canvas_mm":[W,fig.get_figheight()*25.4],
                         "text_below_minimum":small,"text_outside_canvas":outside,
                         "native_vector_geometry":True,"raster_images":0},
                   "text_geometry":text_bounds}
    plt.close(fig)


def workflow():
    fig,ax=figure(175)
    panel(ax,3,"A","From a metabolic model to checked reaction rates")
    x0,sw,gap=4.5,21.3,1.9
    xs=[x0+i*(sw+gap)for i in range(7)]
    # Three explicit object layers.  Startup is process-level, not a model.
    text(ax,xs[0]+sw/2,12,"Python\nprocess",ha="center",size=8.5,color=MUTED)
    for xa,xb,label,col in [
        (xs[1],xs[2]+sw,"Metabolic model θ",PHASE["load"]),
        (xs[3],xs[3]+sw,"Optimization\nproblem P",PHASE["formulate"]),
        (xs[4],xs[6]+sw,"Solver model N",PHASE["translate"]),
    ]:
        text(ax,(xa+xb)/2,12,label,ha="center",size=9,bold=True)
        line(ax,[(xa,21),(xb,21)],col,1.5)
    arrow(ax,xs[2]+sw+0.35,17,xs[3]-.4,17,lw=.75,scale=6)
    arrow(ax,xs[3]+sw+.35,17,xs[4]-.4,17,lw=.75,scale=6)
    ops=[
        ("startup","1  Startup","Start Python;\nimport libraries.",terminal),
        ("load","2  Read\nmodel","Read reactions,\nmetabolites\nand bounds.",None),
        ("prepare","3  Prepare\ndata","Transform\nthermodynamic\ndata (TFA).",thermo_data),
        ("formulate","4  Formulate\nproblem","Set variables,\nconstraints\nand objective.",mathematical_problem),
        ("translate","5  Construct\nsolver model","Create solver\nvariables and\nconstraints.",matrix),
        ("solve","6  Solve","Maximize or\nminimize\nthe objective.",optimize_icon),
        ("extract_check","7  Retrieve /\ncheck","Read fluxes;\ncheck balance\nand bounds.",checked_flux),
    ]
    for i,(key,title,definition,icon)in enumerate(ops):
        x=xs[i]; col=PHASE[key]
        box(ax,x,24,sw,37,color=pale(col,.5),fill=pale(col,.045),radius=1)
        ax.add_patch(Rectangle((x,24),sw,1.25,fc=col,ec="none"))
        if icon:icon(ax,x+sw/2,32.8,col)
        else:bacterium(ax,x+sw/2,32.8,w=17,h=9,color=col)
        text(ax,x+sw/2,40.5,title,ha="center",size=8.5,bold=True)
        text(ax,x+sw/2,49 if i!=6 else 49,definition,ha="center",size=8.5)
        if i<6:arrow(ax,x+sw+.15,33,x+sw+gap-.15,33,lw=.65,scale=5)

    panel(ax,66,"B","Which operations are inside each timing boundary?")
    gx,gw=58.5,15.3
    for i,(key,*_)in enumerate(ops):
        ax.add_patch(Rectangle((gx+i*gw,74.5),gw-1,5.5,fc=PHASE[key],ec="none"))
        text(ax,gx+i*gw+(gw-1)/2,77.25,str(i+1),ha="center",va="center",bold=True,
             color="white"if key in["solve","extract_check","formulate"]else INK)
    rows=[(82,"Fixed-problem construction",[3,4]),
          (91,"Complete cohort first use",[0,1,3,4,5,6]),
          (100,"Two later media",[5,6])]
    for y,label,active in rows:
        text(ax,5,y+3,label,va="center",size=8.5)
        for j,(key,*_)in enumerate(ops):
            ax.add_patch(Rectangle((gx+j*gw,y),gw-1,6,fc="#f3f5f6",ec="white",lw=.7))
        for j in active:
            ax.add_patch(Rectangle((gx+j*gw,y),gw-1,6,
                                   fc=PHASE[ops[j][0]]if y!=82 else PHASE["combined"],
                                   ec="white",lw=.7,hatch="///"if y==82 else None))
        if y==100:
            ax.add_patch(Rectangle((gx+3*gw,y),2*gw-1,6,fc="white",ec=PHASE["formulate"],lw=.85))
            text(ax,gx+4*gw-.5,y+3,"Update only",ha="center",va="center",size=8.5)
    text(ax,5,110,"Fixed construction starts from saved coefficients; the original FBA/TFA formulation is complete.",color=MUTED)
    text(ax,5,114,"Cohort: FBA only; solver models reused. Operations timed together stay grouped.",color=MUTED)

    panel(ax,121,"C","Preparing a TFA model: two tested construction sequences")
    cx=[39,83.6,128.2]; cw=37.3
    text(ax,5,133,"pyTFA\n(on COBRApy)",bold=True,color=COBRA,size=9)
    top=[("Read COBRA model","Attached optlang\nsolver model"),
         ("prepare()","Transform\nthermodynamic data"),
         ("convert()","Add TFA variables\nand constraints")]
    for i,(method,meaning)in enumerate(top):
        box(ax,cx[i],130,cw,15,color=COBRA,fill=pale(COBRA,.065),radius=1)
        text(ax,cx[i]+cw/2,131.4,method,ha="center",bold=True)
        text(ax,cx[i]+cw/2,135.5,meaning,ha="center")
        if i<2:arrow(ax,cx[i]+cw+1,137.5,cx[i+1]-1,137.5,color=COBRA,scale=7)
    line(ax,[(cx[0]+1,147),(cx[-1]+cw-1,147)],COBRA,.65)
    text(ax,102,148,"Solver model attached throughout preparation and conversion",ha="center",size=8.5,color=MUTED)
    text(ax,5,157,"STRATA",bold=True,color=STRATA,size=9)
    bottom=[("Read + prepare data","Metabolic model θ"),
            ("build_tfba_problem(θ)","Optimization problem P"),
            ("build_problem_\nfrom_abstract(P)","Solver model N")]
    for i,(method,meaning)in enumerate(bottom):
        box(ax,cx[i],155,cw,15,color=STRATA,fill=pale(STRATA,.06),radius=1)
        text(ax,cx[i]+cw/2,156.3,method,ha="center",bold=True)
        text(ax,cx[i]+cw/2,164 if i<2 else 165,meaning,ha="center",size=8.5)
        if i<2:arrow(ax,cx[i]+cw+1,162.5,cx[i+1]-1,162.5,color=STRATA,scale=7)
    save(fig,"fig1_workflow",["fig:architecture","fig:workflow"],
         ["A: seven illustrated operations and three model layers",
          "B: recorded benchmark timing boundaries",
          "C: tested COBRApy/pyTFA and STRATA construction sequences"],
         {"conceptual":True,"widths_encode_duration":False,"phase_palette":PHASE,
          "layers":{"theta":"Metabolic reconstruction, reaction bounds and prepared thermodynamic data, where applicable.",
                    "P":"Named mathematical variables, constraints and objective.",
                    "N":"Native optimization-solver representation."},
          "fixed_problem":"Common startup, reading, thermodynamic preparation and original biological formulation/export precede the construction timer. Creating each route's generic mathematical objects and native solver model remains timed; route-local initialization/imports remain timed. Hatched cells 4–5 indicate this reconstruction from specified coefficients, not timing the original biological formulation.",
          "cohort":"FBA only. Complete first use includes process startup, input verification/reading, framework construction, updates, optimization, full-flux checks and output. Independent native-file preparation is charged. Recorded joint construction timers are not artificially divided.",
          "later":"Two later media are processed on already retained solver models; bounds/objective updates, optimization and solution checks are timed without reconstruction.",
          "lifecycle":"Panel C illustrates the tested preparation-from-base-model path. COBRApy reading populates an attached optlang solver, then ThermoModel(db, base) wraps the model; pyTFA.prepare is separate, while pyTFA.convert specifies and adds thermodynamic variables/constraints through optlang. The evaluated native solver is Gurobi. STRATA exposes metabolic preparation, ProblemBuilder and solver adapter construction as separate calls. Already prepared pyTFA JSON can reconstruct its registered mathematical state without calling prepare/convert.",
          "scope":"The seven operations are conceptual tasks rather than seven mutually exclusive API functions. optimize may include solution retrieval. STRATA ProblemBuilder can also prepare dirty/unloaded thermodynamic data automatically; the illustrated explicit path prepares it first. The diagram does not establish that COBRApy cannot separate operations, inspect or serialize constraints, retain models, or support alternative workflows; both families support model reuse. Unfilled timing cells mean outside the depicted boundary or inapplicable, not zero duration."},
         {"operations":[{"key":o[0],"label":o[1],"definition":o[2]}for o in ops]})


def cohort_design():
    policy=read("configs/strata/cohort/query_budget/pilot_policy.json")
    summary=read("results/strata/cohort/query_budget/confirm/summary.json")
    assert len(policy["models"])==100 and len(policy["conditions"])==3
    fig,ax=figure(146)
    panel(ax,3,"A","The same biological questions for every construction strategy")
    # A small sample denotes the independent reconstructions, not a community.
    for x,y,w,h,tilt,col in [(16,22,19,9,-17,PHASE["load"]),
                             (35,21,17,8,18,PHASE["formulate"]),
                             (23,34,22,10,9,PHASE["load"]),
                             (42,34,13,7,-23,PHASE["formulate"])]:
        bacterium(ax,x,y,w,h,col,tilt)
    text(ax,27,43,"100 independent\nmicrobial models",ha="center",bold=True,size=9)
    arrow(ax,52,28,59,28,lw=1,scale=9)
    for x,col,oxygen,label in [(69,PHASE["load"],False,"Western\nanoxic"),
                               (85,PHASE["formulate"],False,"High fibre\nanoxic"),
                               (101,PHASE["prepare"],True,"Western\noxic")]:
        flask(ax,x,25,col,oxygen)
        text(ax,x,34,label,ha="center",size=8.5)
    text(ax,85,47,"3 growth media",ha="center",bold=True,size=9)
    arrow(ax,110,28,117,28,lw=1,scale=9)
    # Growth precedes secretion maximization under a retained growth floor.
    bacterium(ax,131,21,15,8,STRATA)
    arrow(ax,140,21,147,21,color=STRATA,scale=7)
    bacterium(ax,152,20,9,5,STRATA,with_network=False)
    bacterium(ax,158,25,8,4.5,STRATA,with_network=False)
    text(ax,142,30,"Growth first",ha="center",bold=True,size=9)
    text(ax,142,37,"Then maximal\nsecretion rates",ha="center",size=8.5)
    text(ax,142,47,"≥90% of maximal growth",ha="center",size=8.5,color=MUTED)
    text(ax,5,57,"1, 3, 10 or 30 requested maximizations per model and medium, including growth.",size=9)

    panel(ax,65,"B","Construct once, then retain or reload the solver models")
    cards=[(5,74,77,27,"STRATA",STRATA,"members"),
           (88,74,77,27,"COBRApy",COBRA,"members"),
           (5,107,77,27,"COBRApy",COBRA,"union"),
           (88,107,77,27,"Direct Gurobi",NATIVE,"files")]
    for x,y,w,h,title,col,kind in cards:
        box(ax,x,y,w,h,color=pale(col,.6),fill=pale(col,.035),radius=1.6)
        ax.add_patch(Rectangle((x,y+2),1.2,h-4,fc=col,ec="none"))
        text(ax,x+4,y+2.5,title,bold=True,size=9,color=col)
        if kind=="members":
            for j in range(2):model_tile(ax,x+9+j*15,y+15.8,col,w=11,h=9)
            text(ax,x+36,y+14,"…",ha="center",size=11,color=col)
            text(ax,x+42,y+11,"One solver model\nper reconstruction;\nretained in memory.",size=8.5)
        elif kind=="union":
            box(ax,x+4,y+10.5,33,12,color=col,fill="white",radius=.8)
            network(ax,x+19,y+16.5,scale=1.2,color=col,dark=pale(col,.5))
            text(ax,x+41,y+10.5,"One combined model;\nset reaction bounds\nfor selected model.",size=8.5)
        else:
            saved_files(ax,x+11,y+16.5,col)
            text(ax,x+11,y+22,"MPS",ha="center",size=8.5)
            arrow(ax,x+19,y+15.5,x+27,y+15.5,color=col,scale=7)
            model_tile(ax,x+34,y+15.5,col,w=11,h=9)
            text(ax,x+43,y+10.5,"Prepare files once;\nload and retain\nsolver models.",size=8.5)
    text(ax,5,137.5,"Preparing the native solver files is included in first-use time.",size=8.5,color=MUTED)
    text(ax,5,141.5,"Every strategy may reuse retained solver models and answers for identical inputs.",size=8.5,color=MUTED)
    save(fig,"fig3_cohort_design",["fig:cohort_design"],
         ["A: independent microbial reconstructions, three media and growth-first questions",
          "B: four construction and retention strategies"],
         {"models":100,"conditions":3,"requested_budgets":[1,3,10,30],
          "technical_blocks":3,"full_jobs":48,
          "biological_scope":"Independent AGORA2 microbial reconstructions. The cells are illustrative; no interacting community or cross-feeding is simulated. A medium is a set of allowed nutrient-uptake bounds. Western/high-fibre anoxic media and Western oxic medium are used.",
          "questions":"Each model–medium case first maximizes its biomass objective. Subsequent secretion-rate maximizations preserve at least90% of the accepted growth optimum minus1e-7. Requested counts include growth; missing secretion reactions, nonpositive growth and exact-state answer reuse are explicit in the records.",
          "strategies":"STRATA and COBRApy retain one constructed solver model per reconstruction; COBRApy also has a single exact combined-model strategy. That union shares a reaction column only for matching literal IDs and complete stoichiometry; each selected reconstruction's bounds/objective are applied and every absent reaction is fixed to zero. It is not a coupled community model. All strategies may retain warm solver state and answers for identical inputs; no artificial rebuild is forced.",
          "native_files":"An independent direct-Gurobi matrix builder prepares per-member MPS files and source/name/hash sidecars. Files contain the solver problem, not a saved basis or solution. File preparation is charged once in complete first use; query-budget preparation-inclusive values sum separately measured preparation and query workers.",
          "fairness":"Same model inputs, condition bounds, requested objectives, native solver settings and independent solution checks; this schematic illustrates experimental setup and measures no usability advantage."},
         {"conditions":policy["conditions"],"counts_per_budget":summary["parity"].get("counts_per_budget",{})})


def main():
    OUT.mkdir(parents=True,exist_ok=True);RES.mkdir(parents=True,exist_ok=True)
    style_path=ROOT/"src/stoika/visualization/publication_style.py"
    spec=importlib.util.spec_from_file_location("strata_v8_concept_style",style_path)
    style=importlib.util.module_from_spec(spec);spec.loader.exec_module(style)
    style.apply_publication_style(font_family="Liberation Sans",extra_rc={
        "font.family":["Liberation Sans","DejaVu Sans"],"font.size":MIN_PT,
        "pdf.fonttype":42,"svg.fonttype":"none","svg.hashsalt":"strata-v8-concept-figures",
        "figure.facecolor":"white","savefig.facecolor":"white","savefig.bbox":None,
        "text.color":INK,"axes.unicode_minus":True,
    })
    for p in ["scripts/strata/figures/_lib/cohort_primitives.py",
              "src/stoika/io/auto_importer.py","src/stoika/core/thermo_model.py",
              "src/stoika/optim/problem_builder.py","src/stoika/solvers/gurobi_interface.py",]:
        INPUTS[p]=sha(ROOT/p)
    previous=read("results/strata/guardrails/figure_manifest.json")
    assert previous["figures"]["fig1_workflow"]["caption_facts"]["phase_palette"]==PHASE
    audit=read("results/strata/concept_figures/operation_api_audit.json")
    assert audit["status"]=="completed_source_audit" and len(audit["operations"])==7
    workflow();cohort_design()
    manifest={"schema_version":1,"created_utc":datetime.now(timezone.utc).isoformat(),
              "producer":recorded_name(str(Path(__file__).relative_to(ROOT))),"producer_sha256":sha(__file__),
              "new_solver_calls":0,"historical_sources_modified":False,
              "input_sha256":INPUTS,"figures":FIGURES,
              "conceptual_artwork":"Original editable vector illustrations; no AI-generated or external bitmap assets."}
    target=RES/"manifest_concept_figures.json"
    target.write_text(json.dumps(manifest,indent=2)+"\n")
    print(json.dumps({"manifest":recorded_name(str(target.relative_to(ROOT))),"sha256":sha(target),
                      "figures":list(FIGURES)},indent=2))


if __name__=="__main__":main()
