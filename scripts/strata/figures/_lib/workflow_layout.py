#!/usr/bin/env python3
"""Operation-linked workflow artwork; consumes audited sources, performs no solves."""
from __future__ import annotations

import argparse
import ast
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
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

OUT = ROOT / 'figures/strata/cohort'
RES = ROOT / 'results/strata/cohort'
OLD_PATH = ROOT / 'scripts/strata/figures/_lib/workflow_primitives.py'
os.environ.setdefault('MPLCONFIGDIR', '/tmp/strata-v10-workflow-mpl')
os.environ.setdefault('SOURCE_DATE_EPOCH', '0')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from matplotlib.text import Text
from PIL import Image, ImageChops

spec = importlib.util.spec_from_file_location('strata_v9_workflow_primitives', OLD_PATH)
OLD = importlib.util.module_from_spec(spec); spec.loader.exec_module(OLD)
V, INK, MUTED, PHASE = OLD.V, OLD.INK, OLD.MUTED, OLD.PHASE


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def op(ax, x, y, number, key, label, *, ha='left'):
    """Number/color always denotes one of the seven operations in panel A."""
    ax.add_patch(Circle((x, y+1.5), 1.65, facecolor=PHASE[key], edgecolor='none'))
    V.text(ax, x, y+1.5, str(number), ha='center', va='center', size=8.5,
           bold=True, color='white' if key in ('formulate','solve','extract_check') else INK)
    V.text(ax, x+2.8, y, label, size=8.5, color=INK)


def draw_panel_c(ax):
    V.panel(ax, 112, 'C', 'The same operations, with attached or separate construction')
    for x,label in [(50,'Metabolic model θ'),(104,'Optimization problem'),(153,'Solver model N')]:
        V.text(ax,x,120,label,ha='center',bold=True,size=8.5)

    # The shared outline shows an attached optlang/native path, not object identity.
    V.text(ax,4.5,132,'COBRApy /\npyTFA',size=9,bold=True,color=INK)
    V.box(ax,35,128,131,10.5,color='#a8b1b8',fill='#fafbfc',radius=1)
    V.bacterium(ax,50,133,w=17,h=7,color=INK)
    OLD.small_document(ax,103,133,INK)
    OLD.small_matrix(ax,153,133,INK)
    V.arrow(ax,60,133,94,133,color=MUTED,lw=.8,scale=6)
    V.arrow(ax,112,133,143,133,color=MUTED,lw=.8,scale=6)
    op(ax,83,123.8,4,'formulate','Formulate')
    op(ax,128,123.8,5,'translate','Construct')
    # Adjacent short colored strokes make the coupled 4/5 region conspicuous.
    V.line(ax,[(79,127.1),(121,127.1)],PHASE['formulate'],1.6)
    V.line(ax,[(122,127.1),(166,127.1)],PHASE['translate'],1.6)
    op(ax,37,140.5,2,'load','Read')
    op(ax,56,140.5,3,'prepare','Prepare*')
    V.text(ax,103,141.2,'Read / convert()',size=8.5,ha='center',color=MUTED)
    op(ax,132,140.5,6,'solve','Solve')
    op(ax,150.5,140.5,7,'extract_check','Check')

    V.text(ax,4.5,159,'STRATA',size=9,bold=True,color=INK)
    V.bacterium(ax,50,159.5,w=17,h=7,color=INK)
    V.box(ax,82,154,45,12,color='#78858f',fill='#f6f8f9',radius=.9,lw=.9)
    V.text(ax,104.5,154.8,'Stored problem P',ha='center',size=9,bold=True)
    V.text(ax,104.5,160,'Inspect · edit · save',ha='center',size=8.5)
    OLD.small_matrix(ax,153,159.5,INK)
    V.arrow(ax,60,159.5,81,159.5,color=PHASE['formulate'],lw=1.1,scale=7)
    V.arrow(ax,128,159.5,143,159.5,color=PHASE['translate'],lw=1.1,scale=7)
    op(ax,67,149.3,4,'formulate','Formulate')
    op(ax,131,149.3,5,'translate','Construct')
    op(ax,37,168.3,2,'load','Read')
    op(ax,56,168.3,3,'prepare','Prepare*')
    op(ax,132,168.3,6,'solve','Solve')
    op(ax,150.5,168.3,7,'extract_check','Check')


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--draft',action='store_true');args=parser.parse_args()
    OUT.mkdir(parents=True,exist_ok=True);RES.mkdir(parents=True,exist_ok=True)
    OLD.configure_style()
    plt.rcParams['svg.hashsalt']='strata-v10-workflow'
    fig,ax,ops=OLD.preserved_ab()
    # Only the two requested explanatory lines are removed from B.
    removed=[]
    for t in list(ax.texts):
        if t.get_position()[1] in (110,114):removed.append(t.get_text());t.remove()
    assert len(removed)==2
    # Exactly the same joint4/5 pattern as Figure2; no phase-duration split.
    joint_count=0
    for patch in ax.patches:
        if isinstance(patch,Rectangle) and patch.get_y()==82 and patch.get_hatch()=='///':
            patch.set_facecolor('#D9F1E9');patch.set_edgecolor(PHASE['translate'])
            patch.set_linewidth(.7);patch.set_alpha(1.0);joint_count+=1
    assert joint_count==2
    draw_panel_c(ax)
    fig.canvas.draw();renderer=fig.canvas.get_renderer();small=[];outside=[]
    for t in fig.findobj(Text):
        if not t.get_visible() or not t.get_text().strip():continue
        if t.get_fontsize()<8.49:small.append(t.get_text())
        bb=t.get_window_extent(renderer)
        if bb.x0<-.6 or bb.y0<-.6 or bb.x1>fig.bbox.width+.6 or bb.y1>fig.bbox.height+.6:outside.append(t.get_text())
    assert not small and not outside,{'small':small,'outside':outside}
    stem='fig1_workflow_draft' if args.draft else 'fig1_workflow'
    formats={}
    for ext in ['pdf','svg','png']:
        p=OUT/(stem+'.'+ext)
        meta=({'Creator':'STRATA v10 operation-linked workflow','CreationDate':None,'ModDate':None} if ext=='pdf' else
              {'Creator':'STRATA v10 operation-linked workflow','Date':None} if ext=='svg' else
              {'Software':'STRATA v10 operation-linked workflow'})
        fig.savefig(p,dpi=450,bbox_inches=None,metadata=meta)
        formats[ext]={'path':recorded_name(str(p.relative_to(ROOT))),'sha256':sha(p)}
    plt.close(fig)
    oldpng=ROOT/'figures/strata/edit_routes/fig1_workflow.png'
    a=Image.open(oldpng).convert('RGB');b=Image.open(ROOT/formats['png']['path']).convert('RGB')
    crop=(0,0,a.width,int(64/175*a.height))
    assert a.size==b.size
    before,after=a.crop(crop),b.crop(crop)
    delta=ImageChops.difference(before,after)
    changed_pixels=sum(pixel!=(0,0,0)for pixel in delta.getdata())
    # A's drawing statements are reused verbatim. Saved raster pixels can differ;
    # RGB/raw-byte checks avoid RGBA.getbbox() hiding changes behind zero alpha.
    source_tree=ast.parse(OLD_PATH.read_text())
    function=next(n for n in source_tree.body if isinstance(n,ast.FunctionDef)and n.name=='preserved_ab')
    prefix=[]
    for statement in function.body:
        if(isinstance(statement,ast.Expr)and isinstance(statement.value,ast.Call)
           and isinstance(statement.value.func,ast.Name)and statement.value.func.id=='panel'
           and len(statement.value.args)>2 and isinstance(statement.value.args[2],ast.Constant)
           and statement.value.args[2].value=='B'):break
        prefix.append(statement)
    else:raise AssertionError('A/B statement boundary not found')
    source_ast=ast.dump(ast.Module(body=prefix,type_ignores=[]),include_attributes=False)
    preserved={'content_and_drawing_geometry_reused':True,
               'source_function':'scripts/strata/figures/_lib/workflow_primitives.py:preserved_ab',
               'source_AST_prefix_sha256':hashlib.sha256(source_ast.encode()).hexdigest(),
               'A_artist_edits_in_v10':[],
               'pixel_identical':before.tobytes()==after.tobytes(),
               'RGB_changed_pixels':changed_pixels,'RGB_difference_bbox_px':delta.getbbox(),
               'crop_bbox_px':crop,'old_RGB_sha256':hashlib.sha256(before.tobytes()).hexdigest(),
               'new_RGB_sha256':hashlib.sha256(after.tobytes()).hexdigest(),
               'source_png_sha256':sha(oldpng),
               'comparison_method':'RGB difference plus exact RGB-byte comparison; no RGBA.getbbox equality assertion.',
               'scope':'Same panelA contents and drawing geometry from the exact reused function; saved raster pixels are not claimed identical.'}
    inputs=[OLD_PATH,ROOT/'scripts/strata/figures/_lib/concept_primitives.py',
            ROOT/'results/strata/edit_routes/manifest_workflow.json',
            ROOT/'results/strata/concept_figures/operation_api_audit.json',oldpng,
            RES/'fig1_caption_proposal.tex',
            ROOT/'src/stoika/visualization/publication_style.py']
    caption_facts={
        'operations':[{'key':o[0],'label':o[1],'definition':o[2]}for o in ops],
        'phase_palette':PHASE,
        'joint_4_5_encoding':{'facecolor':'#D9F1E9','edgecolor':PHASE['translate'],'hatch':'///','linewidth':.7,'alpha':1.0,'interpretation':'One measured construction timer covers4/5 jointly. Same pattern as Figure2; no fractional operation-duration decomposition is encoded.'},
        'panel_B_removed_explanations_for_legend':removed,
        'panel_C':'The repeated colored operation numbers match A. Operations4/5 are populated through the attached reader/convert path in the tested COBRApy/pyTFA workflow. STRATA exposes stored P after4 before5. Operations2/3 concern reading and applicable TFA preparation;6/7 concern native optimization and results. Startup1 is common and omitted in C.',
        'asterisk':'Preparation3 applies to TFA. pyTFA prepare remains separately callable; already prepared pyTFA JSON need not call prepare/convert. The diagram is conceptual, not seven independently timed functions or a universal restriction on other workflows.',
        'scope':'Both families support mathematical inspection, edits, serialization and reuse. No unique inspection capability or measured usability advantage is asserted. No automatic theta/P/N synchronization is implied.',
        'fixed_timer':'Fixed construction starts from saved mathematical coefficients after original biological formulation. Cohort is FBA-only and reuses solver models. Hatched blocks denote operations measured together.'}
    record={'latex_labels':['fig:architecture','fig:workflow'],'formats':formats,'pdf':formats['pdf']['path'],
            'output_sha256':formats['pdf']['sha256'],'panels':['A: seven operations and object layers','B: timing boundaries','C: operation-linked attached versus separate construction'],
            'caption_facts':caption_facts,'preserved_A':preserved,
            'qa':{'minimum_text_pt':8.5,'canvas_mm':[170,175],'text_below_minimum':small,'text_outside_canvas':outside,'editable_vector_geometry':True,'raster_images':0}}
    manifest={'schema_version':1,'status':'draft_for_review'if args.draft else'rendered_awaiting_review','created_utc':datetime.now(timezone.utc).isoformat(),
              'producer':recorded_name(str(Path(__file__).relative_to(ROOT))),'producer_sha256':sha(__file__),'new_solver_calls':0,'historical_sources_modified':False,
              'input_sha256':{recorded_name(str(p.relative_to(ROOT))):sha(p)for p in inputs},'figures':{'fig1_workflow':record}}
    p=RES/('manifest_workflow_draft.json'if args.draft else'manifest_workflow.json');p.write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({'manifest':recorded_name(str(p.relative_to(ROOT))),'sha256':sha(p),'formats':formats,'minimum_pt':8.5},indent=2))


if __name__=='__main__':main()
