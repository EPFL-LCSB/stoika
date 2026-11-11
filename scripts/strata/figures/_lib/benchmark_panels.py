#!/usr/bin/env python3
"""Offline, source-gated figure adaptation for the STRATA Application Note.

Only this campaign's artwork and manifest are written. Existing solver-free
aggregation and qualification routines are reused; no numerical runner or
production model/solver module is imported.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import statistics as st

os.environ.setdefault("MPLCONFIGDIR", "/tmp/strata_note_mpl")
os.environ.setdefault("SOURCE_DATE_EPOCH", "0")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch
from matplotlib.text import Text
import numpy as np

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

OUT = ROOT / "figures/strata/bioinformatics_note_v1"
MANIFEST = ROOT / "results/strata/bioinformatics_note_v1/figure_manifest.json"
WIDTH_MM = 180
FONT = "DejaVu Sans"
MIN_FONT = 8.0
COLORS = {"strata": "#0072B2", "cobra": "#D69E00", "pytfa": "#D69E00",
          "optlang": "#D69E00", "native": "#777777"}
MODEL_COLORS = {"PUB_EC": "#009E73", "PUB_SC": "#CC79A7", "PUB_HS": "#56B4E9"}
CASES = ["PUB_EC", "PUB_SC", "PUB_HS"]
NAMES = {"PUB_EC": "iJO1366", "PUB_SC": "Yeast8.3.4", "PUB_HS": "Recon3D"}
SOURCES, FIGURES = {}, {}
plt.rcParams.update({"font.family": FONT, "font.size": 8.5, "axes.labelsize": 8.5,
                     "axes.titlesize": 9.5, "xtick.labelsize": 8, "ytick.labelsize": 8,
                     "legend.fontsize": 8, "pdf.fonttype": 42, "savefig.facecolor": "white",
                     "axes.linewidth": .7, "lines.linewidth": 1.3})


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def track(path):
    path = Path(path)
    if not path.is_absolute():
        path = ROOT / path
    name = recorded_name(str(path.relative_to(ROOT)))
    value = digest(path)
    if name in SOURCES and SOURCES[name] != value:
        raise ValueError(f"Input changed during rendering: {name}")
    SOURCES[name] = value
    return path


def read(path):
    return json.loads(track(path).read_text())


def module(name, relative):
    path = track(relative)
    spec = importlib.util.spec_from_file_location(name, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def canvas(height_mm, **kwargs):
    return plt.figure(figsize=(WIDTH_MM / 25.4, height_mm / 25.4), **kwargs)


def title(ax, letter, text, ylabel=None):
    ax.set_title(f"{letter}  {text}", loc="left", fontweight="bold", pad=9)
    if ylabel:
        ax.set_ylabel(ylabel)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y", alpha=.17)


def diagram(ax, letter, text):
    title(ax, letter, text)
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")


def box(ax, x, y, w, h, text, color=COLORS["strata"], fontsize=9):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=.008,rounding_size=.018",
                              facecolor=color + "12", edgecolor=color, linewidth=1))
    ax.text(x + w/2, y+h/2, text, ha="center", va="center", fontsize=fontsize, linespacing=1.45)


def arrow(ax, start, end):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=10,
                               linewidth=1, color="#555555"))


def summary(values):
    values = list(map(float, values))
    if not values or not np.isfinite(values).all():
        raise ValueError("Missing/nonfinite plotted values")
    return {"median": st.median(values), "min": min(values), "max": max(values), "n": len(values)}


def limits(cell):
    return cell.get("min", cell.get("minimum")), cell.get("max", cell.get("maximum"))


def bars(ax, xs, cells, colors, width=.25, labels=False, hatch=None):
    for x, c, col in zip(xs, cells, colors, strict=True):
        val, (lo, hi) = c["median"], limits(c)
        ax.bar(x, val, width=width, color=col, hatch=hatch, edgecolor="white", linewidth=.5)
        ax.errorbar(x, val, yerr=[[val-lo], [hi-val]], fmt="none", color="#222222", capsize=2, linewidth=.8)
        if labels:
            ax.annotate(f"{val:.3g}", (x, hi), xytext=(0, 4), textcoords="offset points", ha="center", fontsize=8)


def horizontal(ax, rows, metric=None, labels=None, value_labels=True):
    cells = [r["metrics"][metric] if metric else r for r in rows]
    labels = labels or [r.get("label", route_name(r)) for r in rows]
    values = [r["median"] for r in cells]
    lo, hi = zip(*(limits(r) for r in cells), strict=True)
    yy = np.arange(len(rows))
    ax.barh(yy, values, height=.62, color=[COLORS[r["framework"]] for r in rows])
    ax.errorbar(values, yy, xerr=[np.array(values)-lo, np.array(hi)-values], fmt="none", color="#222222", capsize=2, linewidth=.8)
    if value_labels:
        for y, val, high in zip(yy, values, hi, strict=True):
            ax.annotate(f"{val:,.0f}" if val >= 1000 else f"{val:.2f}", (high, y),
                        xytext=(4, 0), textcoords="offset points", va="center", fontsize=8)
    ax.set_yticks(yy, labels)
    ax.invert_yaxis()
    ax.set_xlim(0, max(hi)*1.25)
    ax.grid(False)
    ax.grid(axis="x", alpha=.17)


def route_name(row):
    fw = {"strata": "STRATA", "cobra": "COBRApy", "native": "Native"}[row["framework"]]
    route = row["strategy"].replace("artifact_", "")
    return f"{fw} {route}"


def save(fig, stem, labels, caption, data):
    # Fixed physical page size: no tight-bbox rescaling that would shrink type
    # when the PDF is embedded at its declared 180 mm width.
    for text in fig.findobj(Text):
        if text.get_text():
            text.set_fontfamily(FONT)
            text.set_fontsize(max(MIN_FONT, text.get_fontsize()))
    fig.canvas.draw()
    ordinary = [t.get_fontsize() for t in fig.findobj(Text) if t.get_visible() and t.get_text()]
    if min(ordinary) < MIN_FONT:
        raise ValueError("Typeface minimum failed")
    OUT.mkdir(parents=True, exist_ok=True)
    outputs = {}
    for extension in ("pdf", "png"):
        p = OUT / f"{stem}.{extension}"
        metadata = {"Creator": "STRATA offline Application Note renderer"}
        if extension == "pdf":
            metadata.update(CreationDate=None, ModDate=None)
        fig.savefig(p, dpi=240, metadata=metadata)
        outputs[recorded_name(str(p.relative_to(ROOT)))] = digest(p)
        if extension == 'pdf':
            page = re.search(rb'/MediaBox\s*\[\s*0\s+0\s+([0-9.]+)\s+([0-9.]+)\s*\]', p.read_bytes())
            if page is None:
                raise ValueError('Missing single-page PDF dimensions')
            actual_page_mm = [float(v)*25.4/72 for v in page.groups()]
            if abs(actual_page_mm[0] - WIDTH_MM) > .001:
                raise ValueError('PDF page width differs from declared type scale')
    FIGURES[stem] = {"labels": labels, "pdf": f"figures/strata/bioinformatics_note_v1/{stem}.pdf",
                     "size_mm": [float(v*25.4) for v in fig.get_size_inches()],
                     "pdf_media_box_mm": actual_page_mm,
                     "minimum_visible_font_pt": min(ordinary), "caption_notes": caption,
                     "plotted_data": data, "output_sha256": outputs}
    plt.close(fig)


def layers(ax):
    for x, label in [(.015, "Biological specification\nNetwork · medium · data"),
                     (.355, "Abstract problem\nVariables · rows · objective"),
                     (.695, "Native execution\nProfile · checked answer")]:
        box(ax, x, .22, .29, .55, label)
    arrow(ax, (.31, .495), (.345, .495))
    arrow(ax, (.65, .495), (.685, .495))
    ax.text(.33, .84, "Formulate", ha="center", fontsize=8)
    ax.text(.67, .84, "Translate", ha="center", fontsize=8)


def overview(arch, c4):
    fig = canvas(113)
    grid = fig.add_gridspec(2, 2, height_ratios=[.70, 1.9], left=.08, right=.98,
                           top=.93, bottom=.15, wspace=.67, hspace=.5)
    a = fig.add_subplot(grid[0, :]); diagram(a, "A", "One declaration, explicit execution choices"); layers(a)
    b = fig.add_subplot(grid[1, 0]); title(b, "B", "Complete construction", "optlang / STRATA time ratio")
    for i, pc in enumerate(["lp", "milp"]):
        vals = [next(x for x in arch if x["case"] == case and x["class"] == pc)["construction_wall_ratio_P_over_S"] for case in CASES]
        b.bar(np.arange(3)+(i-.5)*.34, vals, .30, color=COLORS["strata"], alpha=1 if i else .45, label="TFA MILP" if i else "LP")
        for x, val in zip(np.arange(3)+(i-.5)*.34, vals, strict=True):
            b.text(x, val+.8, f"{val:.2f}", ha="center", fontsize=8)
    b.set_xticks(range(3), [NAMES[c] for c in CASES], rotation=15)
    b.set_ylim(0, 40); b.legend(frameon=False, ncol=2, loc="upper left")
    c = fig.add_subplot(grid[1, 1]); title(c, "C", "100-model first use")
    horizontal(c, c4["panels"][0]["values"], labels=["STRATA cache", "COBRApy union", "COBRApy cache", "Native prep + query"])
    c.set_xlabel("Enclosing wall time (s)")
    save(fig, "fig01_overview", ["fig:strata_note_overview", "fig:strata_overview"],
         "A: conceptual layers, not a claim of novel architecture. B: ratio of five-repeat medians of complete in-process construction on identical frozen LP/TFA mathematics; source loading/export and process startup precede the timer. Tested optlang/Gurobi route only. C: five new paired technical blocks; framework-specific construction followed by common native execution. Native preparation immediately precedes query in one enclosing timer. First use is 31.556 versus45.920 s (31.3% reduction); native first use practically ties, resident caches practically tie, prepared reload is faster and memory differs. Caption must retain these qualifications.",
         {"construction": arch, "first_use": c4["panels"][0]})


def architecture():
    chars = read("results/strata/benchmark/publication_panel/model_characteristics.json")
    fig = canvas(124); grid = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.15], left=.055, right=.97, top=.94, bottom=.08, hspace=.75, wspace=.3)
    a=fig.add_subplot(grid[0,:]); diagram(a,"A","Biology, mathematics and execution"); layers(a)
    b=fig.add_subplot(grid[1,:]); diagram(b,"B","Metabolic input panel")
    table=b.table(cellText=[[NAMES[c],f'{r["reactions"]:,}',f'{r["metabolites"]:,}',f'{r["nonzeros"]:,}'] for c,r in zip(CASES,chars,strict=True)],
                  colLabels=["Model", "Reactions", "Metabolites", "Nonzeros in S"], cellLoc="center", loc="center")
    table.auto_set_font_size(False);table.set_fontsize(8.5);table.scale(1,1.4)
    for ax,letter,heading in [(fig.add_subplot(grid[2,0]),"C","Independent endpoints"),(fig.add_subplot(grid[2,1]),"D","Dependent steps")]:
        diagram(ax,letter,heading)
        if letter=="C":
            box(ax,.03,.60,.94,.28,"Shared declaration → worker instances")
            box(ax,.03,.08,.43,.33,"Worker 1\nmin / max")
            box(ax,.54,.08,.43,.33,"Worker 2\nmin / max")
            arrow(ax,(.25,.59),(.25,.41));arrow(ax,(.76,.59),(.76,.41))
        else:
            box(ax,.05,.60,.9,.28,"Retain a native problem")
            box(ax,.03,.12,.40,.27,"Solve step t")
            box(ax,.57,.12,.40,.27,"Update; solve t+1")
            arrow(ax,(.44,.25),(.56,.25))
    save(fig,"fig01_layers",["fig:strata_architecture"],"Metabolic backbones, not expression-constrained models. Graph inventory reduced to salient dimensions. Parallel workers and sequential steps can both reuse native models; reuse is available in both frameworks. Schematic boxes are not timings.",chars)


def construction(arch):
    fig=canvas(172); axs=fig.subplots(3,2)
    fig.subplots_adjust(left=.10,right=.98,top=.89,bottom=.075,wspace=.36,hspace=.73)
    metrics=[("construction_wall_seconds","Complete construction (s)"),
             ("E0_ENDPOINT","Native endpoint solve (s)"),("extraction_seconds","Full-coordinate extraction (s)")]
    for ri,(key,label) in enumerate(metrics):
        for ci,pc in enumerate(["lp","milp"]):
            ax=axs[ri,ci];title(ax,chr(65+ri*2+ci),("LP" if pc=="lp" else "Full TFA MILP"),label)
            for j,(route,color) in enumerate([("G",COLORS["native"]),("S",COLORS["strata"]),("P",COLORS["optlang"]) ]):
                cells=[]
                for case in CASES:
                    r=next(x for x in arch if x["case"]==case and x["class"]==pc)["routes"][route]
                    cells.append(r[key]["native_seconds"] if key=="E0_ENDPOINT" else r[key])
                bars(ax,np.arange(3)+(j-1)*.24,cells,[color]*3,width=.21)
            ax.set_yscale("log");ax.set_xticks(range(3),[NAMES[c] for c in CASES],rotation=12)
    fig.legend([Patch(color=COLORS[k]) for k in ["native","strata","optlang"]],
               ["Direct Gurobi", "STRATA", "optlang / Gurobi"],loc="upper center",ncol=3,frameon=False,bbox_to_anchor=(.53,.995))
    save(fig,"fig02_construction",["fig:strata_controlled_matrix"],
         "Complete in-process reconstruction wall time replaces historical component sums. Five build/extraction repetitions; endpoint panels summarize48 scalar-endpoint cells per route/case. Whiskers are observed ranges; axes logarithmic. Native work is unchanged across the96 matched endpoint cells per case, with complete assignment checks retained separately. Extraction does not include solving. This is frozen numerical input emission, not biological pyTFA preparation.",arch)


def cohort(c4):
    fig=canvas(147);axs=fig.subplots(2,2);fig.subplots_adjust(left=.19,right=.975,top=.92,bottom=.09,wspace=.83,hspace=.55)
    for ax,panel in zip(axs.flat,c4["panels"],strict=True):
        title(ax,panel["letter"],{"A":"Enclosing first use","B":"Later resident conditions","C":"Construction component","D":"Worker memory peak"}[panel["letter"]])
        rows=panel["values"]
        if panel["letter"]=="C":rows=sorted(rows,key=lambda x:["strata/cache","cobra/union","cobra/cache"].index(x['framework']+'/'+x['strategy']))
        horizontal(ax,rows,labels=["Native prep + query" if r['framework']=='native' and panel['letter'] in ['A','D'] else r['label'] for r in rows])
        ax.set_xlabel("Worker VmHWM (MiB)" if panel['letter']=='D' else "Median time (s)")
    save(fig,"fig03_cohort",["fig:strata_cohort_confirmation"],
         "Five new paired technical blocks; bars medians, whiskers observed ranges. Common native update/solve/full-witness path follows framework-specific construction. C excludes common preparation and coordinate assembly. D is execution-local worker VmHWM through cleanup, excluding final serialization/coordinator; neutral native peak is max(preparation,query). Native members first-use32.253s, prepared query21.785s; resident caches practically tie. One host, not a scaling law.",c4)


def yeast(y5,y6):
    fig=canvas(174);g=fig.add_gridspec(3,2,height_ratios=[1.2,1,.7],left=.11,right=.98,top=.94,bottom=.085,wspace=.45,hspace=.78)
    a=fig.add_subplot(g[0,0]);title(a,"A","pKa: changed means","Reactions")
    a.hist(y5['changed_deltas_kj'],bins=25,color=COLORS['strata'],edgecolor='white',linewidth=.5)
    a.set_xlabel("Reaction mean change (kJ/mol)");a.text(.97,.92,f"{y5['changed_count']:,} / {y5['covered_count']:,}",transform=a.transAxes,ha='right',fontsize=9)
    b=fig.add_subplot(g[0,1]);title(b,"B","Selected reaction shifts")
    ids=list(y5['diagnostic_deltas_kj']);vals=[y5['diagnostic_deltas_kj'][i] for i in ids]
    b.barh(range(len(ids)),vals,color=COLORS['strata']);b.set_yticks(range(len(ids)),ids);b.invert_yaxis();b.set_xlabel("Mean change (kJ/mol)");b.axvline(0,color='#555555',lw=.6)
    c=fig.add_subplot(g[1,0]);title(c,"C","Biomass after pKa correction","Biomass (source units)")
    vals=[r['primary_biomass'] for r in y5['arms']]
    c.bar(range(2),vals,color=[COLORS['native'],COLORS['strata']],width=.5)
    c.scatter(range(2),[y5['growth_floor']]*2,marker='D',s=28,color='#AA4499',label='Fixed-direction witness')
    for i,v in enumerate(vals):c.text(i,v+.006,f'{v:.4f}',ha='center',fontsize=8)
    c.set_xticks(range(2),['Old sign','Corrected sign']);c.set_ylim(0,.135);c.legend(loc='upper center',bbox_to_anchor=(.5,1.02),frameon=False)
    d=fig.add_subplot(g[1,1]);title(d,"D","Gibbs coverage mask","Gibbs rows")
    d.bar(range(2),[y6['source_Gibbs_rows'],y6['retained_Gibbs_rows']],width=.5,color=[COLORS['native'],COLORS['strata']])
    for i,v in enumerate([y6['source_Gibbs_rows'],y6['retained_Gibbs_rows']]):d.text(i,v+100,f'{v:,}',ha='center',fontsize=8)
    d.set_ylim(0,3900);d.set_xticks(range(2),['Original','Published mask'])
    e=fig.add_subplot(g[2,:]);title(e,"E","Cue-policy biomass after masking","Biomass (source units)")
    rows=sorted(y6['rows'],key=lambda r:(not r['historical'],r['arm']))
    labels=[]
    for i,r in enumerate(rows):
        labels.append(('Original' if r['historical'] else 'Masked')+'\n'+('Shared' if 'shared' in r['arm'] else 'Marginal'))
        e.plot(i,float(r['biomass']),'o',color=COLORS['strata'],ms=6)
        e.plot(i,float(r['best_bound']),'_',color='#222222',ms=12)
    e.set_xticks(range(4),labels);e.set_ylim(-.003,.017);e.set_yticks([0,.01]);e.set_xlim(-.5,3.5)
    e.text(.985,.80,'All four: numerical zero',ha='right',transform=e.transAxes,fontsize=9)
    save(fig,"fig04_yeast",["fig:strata_pka_replay","fig:strata_membrane_policy"],
         "A–C: pKa-sign replay on3182STRATA Gibbs rows; histogram excludes unchanged means (1956). B shows registered diagnostic reaction IDs, not an essentiality ranking. C shows rounded native optimum0.0991 and independently checked fixed-direction floor0.05, not a certified direction-qualified maximum. D–E: separate pyTFA cue-policy experiment;1292rows removed,1879retained. Marginal/shared means and caps are matched within this experiment; both remain numerical zero and native bounds rule out0.05, so no new completion solves ran. Physical source conventions remain unresolved; these are no speed or accuracy claims.",{"pka":{k:v for k,v in y5.items() if k!='inputs'},"mask":{k:v for k,v in y6.items() if k!='inputs'}})


def formulations(r):
    rows=r.load('raw_ladder');order=[('cobra','COBRApy LP'),('strata_no_split','STRATA signed LP'),('strata_compact','STRATA split LP'),('strata_milp','STRATA direction MILP'),('strata_tfba','STRATA TFA MILP')]
    records=[]
    for case in CASES:
        for arm,label in order:
            selected=r.pick(rows,5,case=case,arm=arm)
            vals={tuple(x['evidence'][k] for k in ['vars','rows','binaries']) for x in selected}
            if len(vals)!=1:raise ValueError('Dimensions vary within a formulation')
            records.append([NAMES[case],label,*next(iter(vals))])
    fig=canvas(166);g=fig.add_gridspec(2,1,height_ratios=[.65,2.3],left=.025,right=.975,top=.95,bottom=.035,hspace=.24)
    a=fig.add_subplot(g[0]);diagram(a,'A','Continuous flux encodings; integer restrictions are optional')
    for x,text in [(.015,'Signed flux\n$v_j\\in[l_j,u_j]$'),(.35,'Split flux\n$v_j=f_j-r_j$'),(.685,'Explicit net + split\n$v_j,f_j,r_j$; $v_j=f_j-r_j$')]:box(a,x,.30,.29,.45,text,fontsize=9)
    a.text(.5,.06,'Direction binaries are separate declarations in the recorded MILP routes.',ha='center',fontsize=8.5)
    b=fig.add_subplot(g[1]);diagram(b,'B','Recorded formulation dimensions')
    table=b.table(cellText=[[a,b,*[f'{v:,}' for v in nums]] for a,b,*nums in records],
                  colLabels=['Model','Recorded route','Columns','Rows','Binaries'],colWidths=[.17,.37,.16,.16,.14],cellLoc='left',loc='center')
    table.auto_set_font_size(False);table.set_fontsize(8.5);table.scale(1,1.64)
    for (i,j),cell in table.get_celld().items():
        cell.set_linewidth(.3);cell.set_edgecolor('#CCCCCC')
        if i==0:cell.set_text_props(weight='bold')
        elif (i-1)//5%2==0:cell.set_facecolor('#F1F4F6')
    save(fig,'supp01_formulations',['fig:strata_representation_variants'],
         'Dimension ladder, distinct from compact controlled registries. Direction-only ladder retains unused concentration columns; binaries are not intrinsic to explicit-net LP. TFA adds concentrations, energies and Gibbs/direction rows. Seventeen empty yeast balance rows omitted by STRATA LP. Counts do not establish feasible-set equivalence or faster optimization.',records)


def screen(data):
    fig=canvas(178);axs=fig.subplots(3,2);fig.subplots_adjust(left=.19,right=.975,top=.94,bottom=.08,wspace=.8,hspace=.55)
    metrics=[('first_use_derived_seconds','First use: preparation + job'),('total_seconds','Job with prepared artifacts'),('resident_later_two_conditions_seconds','Later resident conditions')]
    displayed={}
    for ci,(cohort,n) in enumerate([('baseline25',25),('full100',100)]):
        source=data['cohorts'][cohort]
        for ri,(metric,label) in enumerate(metrics):
            ax=axs[ri,ci];title(ax,chr(65+ri*2+ci),f'{n} models: '+['summed time','prepared job','resident'][ri])
            if ri==2:rows=source['selected'][metric]
            else:rows=source['selected']['first_use_derived_seconds']
            rows=sorted(rows,key=lambda x:['strata','cobra','native'].index(x['framework']))
            horizontal(ax,rows,metric=metric);ax.set_xlabel('Median time (s)')
            displayed[f'{cohort}/{metric}']=rows
    save(fig,'supp02_cohort_screen',['fig:strata_cohort_timing'],
         'Three technical screening blocks, distinct from C4confirmation. Selected fastest framework routes at the relevant boundary plus common native members. A/Bfirst use is a derived paired sum of internal native preparation and reload-job timers, not enclosing wall. C/Duse existing native artifacts. E/Fcompare later retained conditions. No inherited ru_maxrss peaks shown.25/100change size and composition together, not a scaling law.',displayed)


def first(r):
    cells=r.FIGURES['first_checked_answer']['cells'];fig=canvas(120);axs=fig.subplots(1,2)
    fig.subplots_adjust(left=.09,right=.98,top=.88,bottom=.22,wspace=.34)
    phases=['Startup','Construction','Solve','Extract/check','Unclassified']
    phasecolors=['#AAAAAA','#009E73','#56B4E9','#CC79A7','#E5E5E5']
    plotted={}
    for i,case in enumerate(CASES):
        for j,arm in enumerate(['cobra','strata_compact']):
            row=cells[f'LP/{case}/{arm}'];bot=0;x=i+(j-.5)*.36
            for p,col in zip(phases,phasecolors,strict=True):
                h=row['mean_phases'][p];axs[0].bar(x,h,.31,bottom=bot,color=col,edgecolor='white',linewidth=.3);bot+=h
            axs[0].text(x,bot+.10,f'{bot:.2f}',ha='center',fontsize=8)
        for j,fw in enumerate(['pytfa','strata']):
            row=cells[f'TFA/{case}/{fw}'];construct=[];solve=[]
            for name in row['sources']:
                d=read(name)
                if fw=='strata':d=d['arms'][{'PUB_EC':'source_etfl_alberty_matched','PUB_SC':'source_yetfl','PUB_HS':'source_recon3'}[case]]
                construct.append(sum(float(v) for v in d['phases'].values() if isinstance(v,(float,int))));solve.append(d['solve_s'])
            xx=i+(j-.5)*.36;cs,ss=st.mean(construct),st.mean(solve)
            if abs(cs+ss-row['mean'])>1e-9:raise ValueError('TFA summary mismatch')
            axs[1].bar(xx,cs,.31,color=phasecolors[1]);axs[1].bar(xx,ss,.31,bottom=cs,color=phasecolors[2])
            axs[1].text(xx,cs+ss+4,f'{cs+ss:.1f}',ha='center',fontsize=8)
            plotted[f'{case}/{fw}']={'mean_construction':cs,'mean_solve':ss}
    title(axs[0],'A','LP: complete process','Mean elapsed time (s)');title(axs[1],'B','Full TFA: diagnostic','Mean construction + solve (s)')
    for ax,pair,limit in [(axs[0],'COBRApy | STRATA',7.3),(axs[1],'pyTFA | STRATA',275)]:
        ax.set_xticks(range(3),[NAMES[c] for c in CASES],rotation=15);ax.set_ylim(0,limit)
        ax.text(.02,.98,pair,transform=ax.transAxes,va='top',fontsize=8)
    fig.legend([Patch(facecolor=c) for c in phasecolors],phases,loc='lower center',bbox_to_anchor=(.53,.02),ncol=3,frameon=False)
    save(fig,'supp03_first_answer',['fig:strata_first_answer'],r.FIGURES['first_checked_answer']['caption'],{'cells':cells,'tfa_mean_phases':plotted})


def next_answer(r):
    cells=r.FIGURES['next_checked_answer']['cells'];fig=canvas(122);axs=fig.subplots(1,2)
    fig.subplots_adjust(left=.18,right=.96,top=.88,bottom=.20,wspace=.38)
    for ax,kind,letter in zip(axs,['bound','objective'],'AB',strict=True):
        title(ax,letter,f'One {kind} change');labels=[]
        for i,case in enumerate(CASES):
            for j,fw in enumerate(['cobra','strata_compact']):
                y=2*i+j;labels.append(NAMES[case]+'\n'+('COBRApy' if fw=='cobra' else 'STRATA'))
                if kind=='bound' and case=='PUB_HS':
                    ax.text(.02,y,'Absent intervention',va='center',fontsize=8,transform=ax.get_yaxis_transform());continue
                routecells=[cells[f'{kind}/{case}/{fw}/{route}'] for route in ['persistent','rebuild']]
                col=COLORS['cobra' if fw=='cobra' else 'strata']
                ax.plot([c['median'] for c in routecells],[y,y],color=col,lw=1)
                for k,c in enumerate(routecells):
                    ax.errorbar(c['median'],y,xerr=[[c['median']-c['min']],[c['max']-c['median']]],fmt='o' if k==0 else 's',mfc=col if k==0 else 'white',mec=col,color=col,ms=5,capsize=2)
        ax.set_yticks(range(6),labels if kind=='bound' else ['']*6);ax.set_ylim(5.7,-.7);ax.set_xscale('log');ax.set_xlim(.01,15);ax.set_xlabel('Complete operation time (s)');ax.grid(axis='x',alpha=.2)
    fig.legend([Line2D([],[],marker='o',color='#555555',ls=''),Line2D([],[],marker='s',mfc='white',color='#555555',ls='')],['In place','Reconstruct'],loc='lower center',bbox_to_anchor=(.55,.035),ncol=2,frameon=False)
    save(fig,'supp04_next_answer',['fig:strata_next_answer'],r.FIGURES['next_checked_answer']['caption'],cells)


def variability(r):
    cells=r.FIGURES['variability']['cells'];rows=r.load('raw_variability');fig=canvas(181);axs=fig.subplots(3,2)
    fig.subplots_adjust(left=.10,right=.98,top=.9,bottom=.075,wspace=.36,hspace=.72)
    specs=[('A','LP: all reactions','LP',None),('B','Direction MILP: loose','MILP_direction','loose'),('C','Direction MILP: strict','MILP_direction','strict')]
    for ax,(letter,heading,prefix,policy) in zip(axs.flat,specs):
        title(ax,letter,heading,'Median workflow time (s)')
        for j,fw in enumerate(['cobra' if policy is None else 'pytfa','strata']):
            cc=[cells[f'{prefix}/{case}/{fw}'+(f'/{policy}' if policy else '')] for case in CASES]
            bars(ax,np.arange(3)+(j-.5)*.34,cc,[COLORS[fw]]*3,width=.29)
        ax.set_xticks(range(3),[NAMES[c] for c in CASES],rotation=12);ax.set_yscale('log')
    replay={}
    for ax,(letter,level,source,heading) in zip(list(axs.flat)[3:],[('D','lp','strata','Replay: signed LP'),('E','milp','strata','Replay: STRATA full TFA'),('F','milp','pytfa','Replay: pyTFA full TFA')],strict=True):
        title(ax,letter,heading,'Median read + endpoints (s)')
        for j,fw in enumerate(['optlang','native']):
            cc=[]
            for case in CASES:
                selected=r.pick(rows,2,case=case,framework=fw,level=level,problem_source=source,variable='flux',workers=1,policy='strict')
                c=summary(d['build_seconds']+d['analysis_seconds'] for d in selected);cc.append(c);replay[f'{level}/{source}/{case}/{fw}']=c
            bars(ax,np.arange(3)+(j-.5)*.34,cc,[COLORS[fw]]*3,width=.29)
        ax.set_xticks(range(3),[NAMES[c] for c in CASES],rotation=12);ax.set_yscale('log')
    fig.legend([Patch(color=COLORS[k]) for k in ['cobra','strata','native']],['COBRApy / pyTFA / optlang','STRATA','Native replay'],loc='upper center',ncol=3,frameon=False)
    save(fig,'supp05_variability',['fig:strata_variability'],
         'A:full LP all-reaction workflow medians,n3,signed-net STRATA versus COBRApy. B/C:direction-only MILP100reactions200endpoints,n2 perpolicy,no Gibbs constraints. D–F: earlier export replay split by model rather than pooled: n2 technical records per point;400native intervals forLP/60forMILP. Whiskers therefore span technical records within one model only. Replay includes read/wrap+endpoint driving, source formulation outside timer. Allaxes log. No universal integer-workflow speed claim; strict yeast favors pyTFA.',{'original_cells':cells,'model_specific_replay':replay})


def parallel(r):
    cells=r.FIGURES['parallel_variability']['cells'];fig=canvas(148);g=fig.add_gridspec(2,2,left=.095,right=.98,top=.87,bottom=.085,wspace=.34,hspace=.62)
    a=fig.add_subplot(g[0,0]);b=fig.add_subplot(g[0,1]);c=fig.add_subplot(g[1,:]);workers=[1,2,4,8,16]
    for case in CASES:
        color=MODEL_COLORS[case]
        for fw in ['cobra','strata']:
            a.plot(workers,[cells[f'LP/{case}/{fw}/w{w}']['median'] for w in workers],color=color,ls='--' if fw=='cobra' else '-',marker='s' if fw=='cobra' else 'o',ms=4)
        times=[cells[f'TFA/{case}/w{w}']['median'] for w in workers]
        b.plot(workers,[times[0]/v for v in times],color=color,marker='o',ms=4)
    b.plot(workers,workers,':',color='#777777',lw=1);b.text(10,14,'Ideal',color='#555555',fontsize=8)
    for flag,label,col,ls in [(False,'Reduction off','#555555','-'),(True,'Reduction on',COLORS['strata'],'--')]:
        c.plot(workers,[cells[f'LP_preprocessing/{flag}/w{w}']['median'] for w in workers],label=label,color=col,ls=ls,marker='o',ms=4)
    title(a,'A','LP workflows','Median time (s)');a.set_yscale('log')
    title(b,'B','TFA within STRATA','Speedup over own one-worker time');title(c,'C','E. coli LP preprocessing','Median time (s)')
    for ax in [a,b,c]:ax.set_xscale('log',base=2);ax.set_xticks(workers,workers);ax.set_xlabel('Workers')
    c.legend(frameon=False,loc='upper right',ncol=2)
    handles=[Line2D([],[],color=MODEL_COLORS[case],marker='o') for case in CASES]+[Line2D([],[],color='#333333',ls='--'),Line2D([],[],color='#333333')]
    fig.legend(handles,[NAMES[c] for c in CASES]+['COBRApy','STRATA'],loc='upper center',ncol=3,frameon=False)
    save(fig,'supp06_parallel',['fig:strata_parallel_workflows'],r.FIGURES['parallel_variability']['caption'],cells)


def sequential(r):
    saved=r.FIGURES['sequential_solving'];cells=saved['cells'];rows=r.load('raw_dynamic');fig=canvas(145);g=fig.add_gridspec(2,2,height_ratios=[1.25,1],left=.10,right=.98,top=.94,bottom=.095,hspace=.65,wspace=.35)
    a=fig.add_subplot(g[0,:]);title(a,'A','STRATA: rebuilding versus persistence','Median recorded time (s)')
    pairs=[('LP','strata_rebuild','strata_persistent'),('Direction MILP','strata_nothermo_rebuild','strata_nothermo'),('Full TFA','strata_thermo_rebuild','strata_thermo')];labels=[]
    for i,case in enumerate(CASES[:2]):
        for k,(name,rebuild,persistent) in enumerate(pairs):
            x=i*3+k;labels.append(NAMES[case]+'\n'+name)
            bars(a,[x-.17,x+.17],[cells[f'{case}/{rebuild}'],cells[f'{case}/{persistent}']],[COLORS['native'],COLORS['strata']],width=.28)
    a.set_xticks(range(6),labels);a.set_yscale('log');a.set_ylim(.5,18000)
    a.legend([Patch(color=COLORS['native']),Patch(color=COLORS['strata'])],['Rebuild each step','Retain native problem'],ncol=2,frameon=False,loc='upper left')
    for i,case in enumerate(CASES[:2]):
        ax=fig.add_subplot(g[1,i]);title(ax,chr(66+i),NAMES[case]+': LP trajectory','Biomass (gDW/L)')
        for fw,arm,ls,marker,offset in [('cobra','cobra','--','s',0),('strata','strata_persistent','-','o',4)]:
            tr=np.asarray(r.pick(rows,3,case=case,arm=arm)[0]['trajectory']);every=max(1,len(tr)//9)
            ax.plot(tr[:,0],tr[:,1],color=COLORS[fw],ls=ls,marker=marker,mfc='white',ms=4,markevery=(offset,every),label='COBRApy' if fw=='cobra' else 'STRATA')
        ax.set_xlabel('Time (h)');ax.legend(frameon=False,loc='upper left')
    save(fig,'supp07_sequential',['fig:strata_sequential'],saved['caption'],saved)


def configuration():
    data=read('results/strata/benchmark/publication_panel/solver_config_reachability.json');fig=canvas(115);ax=fig.add_axes([.035,.12,.93,.75]);diagram(ax,'A','Configuration access; all ten settings reachable in every framework')
    fws=['COBRApy (optlang)','pyTFA (optlang)','STRATA (native)'];records=[]
    for parameter in data['parameters']:
        row=[parameter]
        for fw in fws:
            r=data['frameworks'][fw][parameter]
            if r['status']!='APPLIED':raise ValueError('Setting readback failed')
            row.append('Configuration' if r['reachable']=='PUBLIC' else 'Native handle')
        records.append(row)
    table=ax.table(cellText=records,colLabels=['Setting']+[fw.split(' (')[0]+'\n10/10 reachable' for fw in fws],colWidths=[.28,.24,.24,.24],loc='center',cellLoc='center')
    table.auto_set_font_size(False);table.set_fontsize(9);table.scale(1,1.65)
    for (i,j),cell in table.get_celld().items():
        cell.set_edgecolor('#CCCCCC');cell.set_linewidth(.4)
        if i==0:cell.set_height(cell.get_height()*1.5);cell.set_text_props(weight='bold')
        elif i%2:cell.set_facecolor('#F1F4F6')
    save(fig,'supp08_configuration',['fig:strata_solver_configuration'],
         'All30framework-setting pairs applied and matched native readback. Text distinguishes framework configuration access from direct native Gurobi-handle access; it is not a capability or usability ranking. Ten selected settings/installed versions/one backend only.',{'parameters':data['parameters'],'access_rows':records})


def extensions():
    data=read('results/strata/benchmark/publication_panel/extensibility.json');fig=canvas(152);g=fig.add_gridspec(3,1,height_ratios=[1.15,1.15,.8],left=.05,right=.97,top=.94,bottom=.06,hspace=.5)
    a=fig.add_subplot(g[0]);diagram(a,'A','Concrete mathematical declarations')
    declarations=[('Flux coupling',r'$v_a-kv_b\leq0$','One linear row'),('Assignment exclusion',r'$\sum_{i:b_i^*=0}b_i+\sum_{i:b_i^*=1}(1-b_i)\geq1$','One binary cut'),('Soft biomass cap',r'$v_{bio}-s\leq h,\quad 0\leq s\leq s_{max};\quad \max\ c^Tv-\lambda s$','Column, row and objective term')]
    for i,(label,math,objects) in enumerate(declarations):
        y=.8-i*.33;a.text(0,y,label,weight='bold',va='center');a.text(.29,y,math,va='center',fontsize=10);a.text(.29,y-(.21 if i==1 else .13),objects,color='#555555',va='center',fontsize=8)
    b=fig.add_subplot(g[1]);diagram(b,'B','Checked outcomes in both frameworks')
    records=[]
    for name,label in [('coupling','Flux coupling'),('integer_cut','Assignment exclusion'),('soft_bound','Soft biomass cap')]:
        row=[label]
        for fw in ['STRATA','pyTFA']:
            r=data['frameworks'][fw][name]
            if not r['constraint_binds']:raise ValueError('Extension did not bind')
            row.append(f"{r['assignment_changed']} binary changed" if name=='integer_cut' else f"{r['objective_before']:.4f} → {r['objective_after']:.4f}")
        records.append(row)
    table=b.table(cellText=records,colLabels=['Extension','STRATA','pyTFA'],loc='center',cellLoc='center');table.auto_set_font_size(False);table.set_fontsize(9);table.scale(1,1.7)
    for cell in table.get_celld().values():cell.set_edgecolor('#CCCCCC');cell.set_linewidth(.4)
    c=fig.add_subplot(g[2]);diagram(c,'C','Tested retention operations')
    for fw in ['STRATA','pyTFA']:
        for r in data['frameworks'][fw].values():
            if not r['persistence']['framework_can_enumerate_it']:raise ValueError('Unlisted extension')
            if not r['persistence']['present_after_reemit' if fw=='STRATA' else 'survives_convert']:raise ValueError('Retention failed')
    box(c,.015,.2,.45,.6,'STRATA: re-emit same declaration\n3 / 3 added rows retained',COLORS['strata'])
    box(c,.535,.2,.45,.6,'pyTFA: rerun convert()\n3 / 3 added rows retained',COLORS['pytfa'])
    save(fig,'supp09_extensions',['fig:strata_extensibility'],
         'PUB_EC direction-only MILP. Coupling/soft-bound targets correspond; integer cuts use different60-binary coordinate selections from each incumbent and are functional examples, not matched cuts. Abstract declarations are schematic algebra, not API-call counts. Presence/enumerability after stated operations is not a guarantee for arbitrary biological rebuilds or complete coefficient/objective retention. No productivity metric is claimed.',data)


def main():
    inventory=read('thesis/02-strata/evidence/inventory.json')
    old_artworks={p:digest(ROOT/p) for f in inventory['embedded_figures'] for p in f['graphics']}
    if len(old_artworks)!=14:raise ValueError('Unexpected original artwork population')
    # Reuse already checked, publication-owned scalar aggregates. The original
    # aggregation's source hashes retain its underlying model-registry lineage;
    # rendering itself does not need third-party frozen network matrices.
    arch=read('thesis/02-strata/evidence/benchmark_summary.json')['architecture']
    for case in arch:
        if any(case['disagreements'].values()) or case['residual_checks_passed'] != case['audited_cells']:
            raise ValueError('Controlled comparison qualification failed')
    confirmation=module('strata_note_c4','scripts/strata/figures/_lib/confirmation_plots.py');c4=confirmation.load_checked();SOURCES.update(c4['inputs'])
    screening=module('strata_note_c3','scripts/strata/figures/_lib/cohort_timing_plots.py');c3,inputs=screening.load_evidence()
    for p in inputs:track(p)
    y=module('strata_note_yeast','scripts/strata/figures/_lib/yeast_plots.py');y5,y6=y.load_y5(),y.load_y6()
    for p in y5['inputs']+y6['inputs']:track(p)
    r=module('strata_note_workflow','scripts/strata/figures/_lib/results_plots.py')
    # Reuse the original solver-free raw-record selection and statistics without
    # invoking any old save function or touching old output directories.
    r.finish=lambda fig,*args,**kwargs:plt.close(fig)
    for fn in [r.first_answer,r.next_answer,r.variability,r.parallel,r.sequential]:fn()
    plt.rcParams.update({'font.family':FONT,'font.size':8.5,'axes.titlesize':9.5,'axes.labelsize':8.5,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8})
    overview(arch,c4);architecture();construction(arch);cohort(c4);yeast(y5,y6)
    formulations(r);screen(c3);first(r);next_answer(r);variability(r);parallel(r);sequential(r);configuration();extensions()
    SOURCES.update(r.HASHES);track(__file__)
    for p,h in old_artworks.items():
        if digest(ROOT/p)!=h:raise ValueError('Original artwork changed')
    for p,h in SOURCES.items():
        if digest(ROOT/p)!=h:raise ValueError(f'Source changed: {p}')
    mapping={label:entry['pdf'] for entry in FIGURES.values() for label in entry['labels']}
    expected={label for f in inventory['embedded_figures'] for label in f['labels']}
    if not expected.issubset(mapping):raise ValueError('Missing replacement label')
    result={'schema_version':1,'new_solver_calls':0,'original_artworks_preserved_sha256':old_artworks,
            'producer':recorded_name(str(Path(__file__).relative_to(ROOT))),'source_sha256':dict(sorted(SOURCES.items())),
            'style':{'font_family':FONT,'minimum_ordinary_font_pt_at_180mm':MIN_FONT,'framework_palette':COLORS,
                     'model_palette':MODEL_COLORS,'dpi':240,'fixed_page_width_mm':180,'panel_letters':'uppercase'},
            'label_to_pdf':mapping,'figures':FIGURES,
            'scope':'14 original artworks covered by13 replacements (two yeast aliases share one A–E composite), plus one Application Note overview; numerical inputs and original producers unchanged.'}
    MANIFEST.parent.mkdir(parents=True,exist_ok=True);MANIFEST.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'state':'rendered','figures':len(FIGURES),'source_files':len(SOURCES),'manifest':recorded_name(str(MANIFEST.relative_to(ROOT)))},indent=2))


if __name__=='__main__':
    main()
