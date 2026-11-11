#!/usr/bin/env python3
"""Clarify the reviewed workflow artwork without changing scientific evidence."""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path

ROOT=Path(__file__).resolve().parents[4]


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

OUT=ROOT/'figures/strata/figure_manifests/workflow'
RES=ROOT/'results/strata/figure_manifests/workflow'
OLD_PATH=ROOT/'scripts/strata/figures/_lib/workflow_layout.py'
MASTER=ROOT/'results/strata/figure_manifests/complete/figure_manifest_complete.json'
os.environ.setdefault('MPLCONFIGDIR','/tmp/strata-clarity-v12-workflow-mpl')
os.environ.setdefault('SOURCE_DATE_EPOCH','0')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from matplotlib.text import Text

spec=importlib.util.spec_from_file_location('reviewed_v10_workflow_read_only',OLD_PATH)
OLD=importlib.util.module_from_spec(spec);spec.loader.exec_module(OLD)
V,INK,MUTED,PHASE=OLD.V,OLD.INK,OLD.MUTED,OLD.PHASE
MIN_PT=9.0


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def badge(ax,x,y,number,key,label):
    """Use the same readable digit style for every operation colour."""
    ax.add_patch(Circle((x,y+1.6),2.35,facecolor='white',edgecolor=PHASE[key],lw=1.35,zorder=5))
    V.text(ax,x,y+1.6,str(number),ha='center',va='center',size=10.5,bold=True,color=INK,zorder=6)
    V.text(ax,x+3.6,y,label,size=MIN_PT,color=INK)


def draw_panel_c(ax):
    V.panel(ax,112,'C','Formulate the problem, then construct the solver model')
    for x,label in [(50,'Metabolic model θ'),(104,'Optimization problem'),(153,'Solver model N')]:
        V.text(ax,x,120,label,ha='center',bold=True,size=MIN_PT)
    V.text(ax,4.5,132,'COBRApy /\npyTFA',size=9.5,bold=True,color=INK)
    V.box(ax,35,129,131,10.5,color='#a8b1b8',fill='#fafbfc',radius=1)
    V.bacterium(ax,50,134,w=17,h=7,color=INK)
    OLD.OLD.small_document(ax,103,134,INK)
    OLD.OLD.small_matrix(ax,153,134,INK)
    V.arrow(ax,60,134,94,134,color=MUTED,lw=.8,scale=6)
    V.arrow(ax,112,134,143,134,color=MUTED,lw=.8,scale=6)
    badge(ax,82,124.7,4,'formulate','Formulate')
    badge(ax,128,124.7,5,'translate','Construct')
    V.line(ax,[(79,128.2),(121,128.2)],PHASE['formulate'],1.6)
    V.line(ax,[(122,128.2),(166,128.2)],PHASE['translate'],1.6)
    badge(ax,37,141,2,'load','Read')
    badge(ax,57,141,3,'prepare','Prepare')
    V.text(ax,103,142.5,'Read / convert()',size=MIN_PT,ha='center',color=MUTED)
    badge(ax,131,141,6,'solve','Solve')
    badge(ax,151,141,7,'extract_check','Check')

    V.text(ax,4.5,159,'STRATA',size=9.5,bold=True,color=INK)
    V.bacterium(ax,50,160,w=17,h=7,color=INK)
    V.box(ax,82,154.5,45,12,color='#78858f',fill='#f6f8f9',radius=.9,lw=.9)
    V.text(ax,104.5,155.5,'Stored problem P',ha='center',size=9.5,bold=True)
    V.text(ax,104.5,160.8,'Inspect · edit · save',ha='center',size=MIN_PT)
    OLD.OLD.small_matrix(ax,153,160,INK)
    V.arrow(ax,60,160,81,160,color=PHASE['formulate'],lw=1.1,scale=7)
    V.arrow(ax,128,160,143,160,color=PHASE['translate'],lw=1.1,scale=7)
    badge(ax,67,149.3,4,'formulate','Formulate')
    badge(ax,131,149.3,5,'translate','Construct')
    badge(ax,37,168.7,2,'load','Read')
    badge(ax,57,168.7,3,'prepare','Prepare')
    badge(ax,131,168.7,6,'solve','Solve')
    badge(ax,151,168.7,7,'extract_check','Check')


def main():
    OUT.mkdir(parents=True,exist_ok=True);RES.mkdir(parents=True,exist_ok=True)
    OLD.OLD.configure_style();plt.rcParams['svg.hashsalt']='strata-clarity-v12-workflow'
    fig,ax,ops=OLD.OLD.preserved_ab()
    replacements={
        'Start Python;\nimport libraries.':'Python\nlibraries',
        'Read reactions,\nmetabolites\nand bounds.':'Reactions\nand bounds',
        'Transform\nthermodynamic\ndata (TFA).':'TFA\ninputs',
        'Set variables,\nconstraints\nand objective.':'Variables,\nconstraints,\nobjective',
        'Create solver\nvariables and\nconstraints.':'Variables and\nconstraints',
        'Maximize or\nminimize\nthe objective.':'Objective\noptimization',
        'Read fluxes;\ncheck balance\nand bounds.':'Flux retrieval\nand checks',
    }
    removed=[];revised=[]
    for t in list(ax.texts):
        if t.get_position()[1]in(110,114):removed.append(t.get_text());t.remove();continue
        if t.get_text()in replacements:
            before=t.get_text();t.set_text(replacements[before]);revised.append({'before':before,'after':t.get_text()})
        if t.get_text()=='Complete cohort first use':t.set_text('Complete cohort analysis')
        if t.get_fontsize()<MIN_PT:t.set_fontsize(MIN_PT)
    assert len(revised)==7 and len(removed)==2
    for patch in ax.patches:
        if isinstance(patch,Rectangle)and patch.get_y()==82 and patch.get_hatch()=='///':
            patch.set_facecolor('#D9F1E9');patch.set_edgecolor(PHASE['translate']);patch.set_linewidth(.7);patch.set_alpha(1)
    draw_panel_c(ax)
    fig.canvas.draw();renderer=fig.canvas.get_renderer();small=[];outside=[];geometry=[]
    for t in fig.findobj(Text):
        if not t.get_visible()or not t.get_text().strip():continue
        bb=t.get_window_extent(renderer)
        geometry.append({'text':t.get_text(),'size_pt':t.get_fontsize(),'bounds_px':[bb.x0,bb.y0,bb.x1,bb.y1]})
        if t.get_fontsize()<MIN_PT-.01:small.append(t.get_text())
        if bb.x0<-.7 or bb.y0<-.7 or bb.x1>fig.bbox.width+.7 or bb.y1>fig.bbox.height+.7:outside.append(t.get_text())
    if small or outside:raise ValueError({'small':small,'outside':outside})
    formats={}
    for ext in ['pdf','svg','png']:
        p=OUT/('fig1_workflow.'+ext)
        meta={'Creator':'STRATA figure clarity v12','CreationDate':None,'ModDate':None}if ext=='pdf'else{'Creator':'STRATA figure clarity v12','Date':None}if ext=='svg'else{'Software':'STRATA figure clarity v12'}
        fig.savefig(p,dpi=450,bbox_inches=None,metadata=meta)
        formats[ext]={'path':recorded_name(str(p.relative_to(ROOT))),'sha256':sha(p)}
    plt.close(fig)
    caption=r'''\caption{From a metabolic reconstruction to a checked flux solution.
\textbf{A}, seven operations and three representations: metabolic model $\theta$,
stored optimization problem $P$ and solver model $N$. Table~\ref{tab:workflow_terms}
defines each operation and lists representative functions. Thermodynamic data
preparation (3) applies to TFA. \textbf{B}, the operations included in each timing
boundary. Fixed construction starts from saved coefficients after the original
FBA/TFA formulation; operations 4--5 are timed together. Complete cohort analysis
includes model reading and subsequent solver reuse; the two later media are
already part of that complete analysis. Empty cells are excluded or inapplicable.
\textbf{C}, the same numbered operations in the tested workflows. COBRApy model
reading and pyTFA conversion create attached solver variables and constraints;
STRATA stores $P$ after formulation (4), before separately constructing $N$ (5).
Both families support mathematical inspection, editing, saving and reuse.
Thermodynamic preparation is separately callable in both workflows; already
prepared pyTFA files can avoid preparation/conversion. Startup (1) is common to
both paths and is omitted from C. The diagram does not imply seven independently
timed functions or automatic propagation of arbitrary edits between $\theta$, $P$
and $N$.}'''
    cap=RES/'fig1_caption_proposal.tex';cap.write_text(caption+'\n')
    inputs=[OLD_PATH,OLD.OLD_PATH,ROOT/'scripts/strata/figures/_lib/concept_primitives.py',MASTER,
            ROOT/'src/stoika/visualization/publication_style.py']
    record={'latex_labels':['fig:architecture','fig:workflow'],'formats':formats,'pdf':formats['pdf']['path'],'output_sha256':formats['pdf']['sha256'],
            'panels':['A: seven operations and three representations','B: timing boundaries','C: numbered formulation and solver-construction operations'],
            'caption_facts':{'operations':[{'key':o[0],'label':o[1],'definition':o[2]}for o in ops],
                             'phase_palette':PHASE,'number_badges':'C uses uniform white discs, operation-coloured outlines and navy10.5pt digits.',
                             'startup':'Operation1 is common and omitted from C; explain in caption.',
                             'scope':'Usual tested COBRApy reading / pyTFA conversion paths; no unique inspection capability, automatic synchronization or comparative usability advantage is asserted.',
                             'timing':'Biological FBA/TFA formulation is outside fixed construction. Recorded4–5timer covers recreation of mathematical objects and solver construction together.'},
            'editorial_changes':{'A_compact_descriptions':revised,'B_caption_only_notes':removed,'C_larger_uniform_high_contrast_badges':True},
            'qa':{'passed':True,'canvas_mm':[170,175],'minimum_text_pt':MIN_PT,'text_below_minimum':small,'text_outside_canvas':outside,'raster_images':0,'editable_vector_geometry':True},
            'caption_proposal':recorded_name(str(cap.relative_to(ROOT))),'caption_proposal_sha256':sha(cap)}
    manifest={'schema_version':1,'status':'rendered_awaiting_independent_review','created_utc':datetime.now(timezone.utc).isoformat(),
              'producer':recorded_name(str(Path(__file__).relative_to(ROOT))),'producer_sha256':sha(__file__),'new_solver_calls':0,'historical_sources_modified':False,
              'input_sha256':{recorded_name(str(p.relative_to(ROOT))):sha(p)for p in inputs},'figures':{'fig1_workflow':record}}
    (RES/'manifest_workflow.json').write_text(json.dumps(manifest,indent=2)+'\n')
    (RES/'workflow_text_geometry.json').write_text(json.dumps(geometry,indent=2)+'\n')
    print(json.dumps({'figure':'fig1_workflow','formats':formats,'minimum_text_pt':MIN_PT},indent=2))


if __name__=='__main__':main()
