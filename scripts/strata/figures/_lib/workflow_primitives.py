#!/usr/bin/env python3
"""Revise only Figure 1C, preserving the v8 A/B geometry and contents.

The initial --draft mode draws an isolated panel C for design review.
No metabolic model is constructed or solved by this producer.
"""
from __future__ import annotations

import argparse
import ast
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

OUT=ROOT/'figures/strata/edit_routes'
RES=ROOT/'results/strata/edit_routes'
os.environ['MPLCONFIGDIR']=str(ROOT/'.cache/strata_mplconfig')
os.environ.setdefault('SOURCE_DATE_EPOCH','0')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.text import Text
from PIL import Image, ImageChops

SOURCE=ROOT/'scripts/strata/figures/_lib/concept_primitives.py'
spec=importlib.util.spec_from_file_location('strata_v8_concept_primitives',SOURCE)
V=importlib.util.module_from_spec(spec);spec.loader.exec_module(V)
INK,MUTED,PHASE,STRATA,COBRA=V.INK,V.MUTED,V.PHASE,V.STRATA,V.COBRA
# Keep the original A/B drawing statements literally unchanged below.
for _name in ['figure','panel','text','box','line','arrow','pale','terminal',
              'bacterium','thermo_data','mathematical_problem','matrix',
              'optimize_icon','checked_flux']:
    globals()[_name]=getattr(V,_name)


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def small_document(ax,cx,cy,color):
    V.box(ax,cx-3.9,cy-4.1,7.8,8.2,color=color,fill='white',radius=.6,lw=.8)
    for i in range(3):V.line(ax,[(cx-2.6,cy-2.3+i*2.1),(cx+2.6,cy-2.3+i*2.1)],color,.65)


def small_matrix(ax,cx,cy,color):
    occupied={(0,0),(0,2),(1,1),(2,0),(2,2)}
    for r in range(3):
        for c in range(3):
            ax.add_patch(Rectangle((cx-4.0+c*2.8,cy-3.5+r*2.5),1.9,1.6,
                                   ec='none',fc=color if(r,c)in occupied else V.pale(color,.18)))
    V.line(ax,[(cx-5.1,cy-4.0),(cx-5.8,cy-4.0),(cx-5.8,cy+4.0),(cx-5.1,cy+4.0)],color,.8)
    V.line(ax,[(cx+4.8,cy-4.0),(cx+5.5,cy-4.0),(cx+5.5,cy+4.0),(cx+4.8,cy+4.0)],color,.8)


def panel_c(ax,offset=0):
    """Draw at local y=1..54 mm; full Figure1 uses offset120 mm."""
    def t(x,y,label,**kw):return V.text(ax,x,y+offset,label,**kw)
    def b(x,y,w,h,**kw):return V.box(ax,x,y+offset,w,h,**kw)
    def a(x0,y0,x1,y1,**kw):return V.arrow(ax,x0,y0+offset,x1,y1+offset,**kw)
    V.panel(ax,1+offset,'C','Formulation and solver construction: attached or separate')
    for x,label in [(50,'Metabolic model θ'),(101.5,'Optimization problem'),(153,'Solver model N')]:
        t(x,9,label,ha='center',size=8.5,bold=True)

    # The shared envelope denotes attachment in the audited default workflow;
    # it does not assert object identity or a fundamental alternative's absence.
    t(4.5,17.2,'COBRApy /\npyTFA',size=9,bold=True,color=COBRA)
    b(35,15,131,12,color=COBRA,fill=V.pale(COBRA,.045),radius=1.2)
    V.bacterium(ax,50,21+offset,w=17,h=8,color=PHASE['load'])
    small_document(ax,87,21+offset,PHASE['formulate'])
    t(108,17.8,'optlang\nproblem',ha='center',size=8.5)
    small_matrix(ax,153,21+offset,PHASE['translate'])
    a(60,21,79,21,color=COBRA,lw=1.2,scale=8)
    a(122,21,143,21,color=COBRA,lw=1.2,scale=8)
    t(100.5,28.4,'Reading / convert(): formulation and solver construction occur together.',
      ha='center',size=8.5,color=MUTED)

    # P is a first-class declaration before a solver adapter is constructed.
    t(4.5,41,'STRATA',size=9,bold=True,color=STRATA)
    b(35,38,30,11,color=PHASE['load'],fill=V.pale(PHASE['load'],.05),radius=1.2)
    V.bacterium(ax,50,44+offset,w=17,h=8,color=PHASE['load'])
    b(78,38,47,11,color=PHASE['formulate'],fill=V.pale(PHASE['formulate'],.08),radius=1.2,lw=1.1)
    t(101.5,39.1,'Stored problem P',ha='center',size=9,bold=True,color=PHASE['formulate'])
    t(101.5,44.2,'Inspect · edit · save',ha='center',size=8.5)
    b(140,38,26,11,color=PHASE['translate'],fill=V.pale(PHASE['translate'],.05),radius=1.2)
    small_matrix(ax,153,44+offset,PHASE['translate'])
    a(65.5,44,77,44,color=PHASE['formulate'],lw=.9,scale=8)
    a(125.5,44,139,44,color=PHASE['translate'],lw=.9,scale=8)
    t(71.5,33.5,'Formulate',ha='center',size=8.5,color=PHASE['formulate'])
    t(132.5,33.5,'Construct',ha='center',size=8.5,color=PHASE['translate'])
    t(101.5,50.5,'Before solver construction',ha='center',size=8.5,color=MUTED)
    t(153,50.5,'Settings + solve',ha='center',size=8.5,color=MUTED)


def configure_style():
    p=ROOT/'src/stoika/visualization/publication_style.py'
    sp=importlib.util.spec_from_file_location('strata_v9_workflow_style',p)
    style=importlib.util.module_from_spec(sp);sp.loader.exec_module(style)
    style.apply_publication_style(font_family='Liberation Sans',extra_rc={
        'font.family':['Liberation Sans','DejaVu Sans'],'font.size':8.5,
        'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'strata-v9-workflow',
        'figure.facecolor':'white','savefig.facecolor':'white','savefig.bbox':None,
        'text.color':INK,'axes.unicode_minus':True,
    })


def preserved_ab():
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
    return fig,ax,ops


def verify_ab_source():
    original=next(n for n in ast.parse(SOURCE.read_text()).body
                  if isinstance(n,ast.FunctionDef)and n.name=='workflow')
    revised=next(n for n in ast.parse(Path(__file__).read_text()).body
                 if isinstance(n,ast.FunctionDef)and n.name=='preserved_ab')
    prefix=[]
    for stmt in original.body:
        if(isinstance(stmt,ast.Expr)and isinstance(stmt.value,ast.Call)
           and isinstance(stmt.value.func,ast.Name)and stmt.value.func.id=='panel'
           and len(stmt.value.args)>2 and isinstance(stmt.value.args[2],ast.Constant)
           and stmt.value.args[2].value=='C'):
            break
        prefix.append(stmt)
    else:raise AssertionError('Source panelC boundary not found')
    assert isinstance(revised.body[-1],ast.Return)
    a=ast.dump(ast.Module(body=prefix,type_ignores=[]),include_attributes=False)
    b=ast.dump(ast.Module(body=revised.body[:-1],type_ignores=[]),include_attributes=False)
    assert a==b,'PanelA/B drawing statements changed'
    return hashlib.sha256(a.encode()).hexdigest()


def final():
    prefix_hash=verify_ab_source()
    source_manifest=ROOT/'results/strata/concept_figures/manifest_concept_figures.json'
    old=json.loads(source_manifest.read_text())['figures']['fig1_workflow']
    for item in old['formats'].values():assert sha(ROOT/item['path'])==item['sha256']
    audit=ROOT/'results/strata/concept_figures/operation_api_audit.json'
    assert json.loads(audit.read_text())['status']=='completed_source_audit'
    fig,ax,ops=preserved_ab();panel_c(ax,offset=120)
    fig.canvas.draw();renderer=fig.canvas.get_renderer();canvas=fig.bbox
    small=[];outside=[]
    for t in fig.findobj(Text):
        if not t.get_visible()or not t.get_text().strip():continue
        if t.get_fontsize()<8.49:small.append(t.get_text())
        bb=t.get_window_extent(renderer)
        if bb.x0<-.6 or bb.y0<-.6 or bb.x1>canvas.width+.6 or bb.y1>canvas.height+.6:
            outside.append(t.get_text())
    assert not small and not outside,{'small':small,'outside':outside}
    formats={}
    for ext in ['pdf','svg','png']:
        p=OUT/f'fig1_workflow.{ext}'
        metadata=({'Creator':'STRATA v9 workflow figure producer','CreationDate':None,'ModDate':None}if ext=='pdf'
                  else{'Creator':'STRATA v9 workflow figure producer','Date':None}if ext=='svg'
                  else{'Software':'STRATA v9 workflow figure producer'})
        fig.savefig(p,dpi=450,bbox_inches=None,metadata=metadata)
        formats[ext]={'path':recorded_name(str(p.relative_to(ROOT))),'sha256':sha(p)}
    plt.close(fig)
    original=Image.open(ROOT/old['formats']['png']['path']).convert('RGBA')
    current=Image.open(ROOT/formats['png']['path']).convert('RGBA')
    assert original.size==current.size
    crop=(0,0,original.width,int(120/175*original.height))
    a=original.crop(crop);b=current.crop(crop)
    assert ImageChops.difference(a,b).getbbox()is None,'Preserved A/B pixels changed'
    preserved={'source_AST_identical':True,'source_AST_sha256':prefix_hash,
               'pixel_identical':True,'png_crop_bbox_px':crop,
               'png_crop_RGBA_sha256':hashlib.sha256(a.tobytes()).hexdigest(),
               'old_png_sha256':old['formats']['png']['sha256'],
               'definition':'The full-width top 120 mm contains all panel A/B artwork, text and spacing; no content or geometry changes.'}
    facts=dict(old['caption_facts'])
    facts['lifecycle']='Panel C illustrates the audited reader/pyTFA convert path: biological objects and an attached optlang/native solver are populated through those calls. STRATA instead exposes a named stored mathematical problem P that can be inspected, edited and saved before a native solver model N is constructed. The top envelope indicates attachment in that tested path, not object identity or the impossibility of alternative COBRApy/pyTFA workflows.'
    facts['scope']='The seven operations are conceptual tasks rather than necessarily separate API calls. pyTFA prepare remains separately callable; already prepared pyTFA JSON may reconstruct registered mathematics without prepare/convert. Both families allow inspection, edits, serialization and reuse. STRATA P is a separate retained declaration, but edits to P do not automatically propagate to theta or an existing native N. Native solver configuration and readback concern N. No comparative usability or unique-capability claim is made.'
    entry={'latex_labels':old['latex_labels'],'formats':formats,'pdf':formats['pdf']['path'],
           'output_sha256':formats['pdf']['sha256'],
           'panels':['A: seven illustrated operations and three model layers (unchanged)',
                     'B: recorded benchmark timing boundaries (unchanged)',
                     'C: attached versus explicitly separate formulation and solver construction'],
           'caption_facts':facts,'preserved_A_B':preserved,
           'plotted_data':{'operations':[{'key':x[0],'label':x[1],'definition':x[2]}for x in ops]},
           'qa':{'status':'passed_programmatic_checks','minimum_text_pt':8.5,'canvas_mm':[170,175],
                 'text_below_minimum':small,'text_outside_canvas':outside,
                 'native_vector_geometry':True,'raster_images':0}}
    manifest={'schema_version':1,'created_utc':datetime.now(timezone.utc).isoformat(),
              'producer':recorded_name(str(Path(__file__).relative_to(ROOT))),'producer_sha256':sha(__file__),
              'new_solver_calls':0,'historical_sources_modified':False,
              'input_sha256':{recorded_name(str(SOURCE.relative_to(ROOT))):sha(SOURCE),recorded_name(str(source_manifest.relative_to(ROOT))):sha(source_manifest),
                              recorded_name(str(audit.relative_to(ROOT))):sha(audit),old['formats']['png']['path']:old['formats']['png']['sha256']},
              'figures':{'fig1_workflow':entry}}
    p=RES/'manifest_workflow.json';p.write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({'manifest':recorded_name(str(p.relative_to(ROOT))),'sha256':sha(p),
                      'preserved_A_B':preserved,'formats':formats},indent=2))


def draft():
    fig,ax=V.figure(55)
    panel_c(ax)
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    outside=[]
    for t in fig.findobj(Text):
        if not t.get_visible()or not t.get_text().strip():continue
        assert t.get_fontsize()>=8.49
        bb=t.get_window_extent(renderer)
        if bb.x0<-.5 or bb.y0<-.5 or bb.x1>fig.bbox.width+.5 or bb.y1>fig.bbox.height+.5:
            outside.append(t.get_text())
    assert not outside,outside
    p=OUT/'fig1_panelC_draft.png';fig.savefig(p,dpi=450,bbox_inches=None,
        metadata={'Software':'STRATA v9 workflow conceptual draft'})
    plt.close(fig)
    proposal={'schema_version':1,'status':'draft_for_root_feedback',
              'created_utc':datetime.now(timezone.utc).isoformat(),
              'producer':recorded_name(str(Path(__file__).relative_to(ROOT))),'producer_sha256':sha(__file__),
              'source_v8_script_sha256':sha(SOURCE),'new_solver_calls':0,
              'preview':{'path':recorded_name(str(p.relative_to(ROOT))),'sha256':sha(p),'canvas_mm':[170,55]},
              'A_B_preservation':'For the final175mm canvas, A/B will be carried over without any content or geometry changes; the replacement C starts at120mm.',
              'scientific_scope':['The top envelope illustrates the tested reader/pyTFAconvert path with an attached optlang/native solver; it does not assert three objects are identical or other construction paths impossible.',
                                  'pyTFA thermodynamic prepare remains separately callable and is shown in A/Table1; the C comparison concerns formulation/native construction.',
                                  'STRATA problem P stores named variables/constraints/objective without a native solver; it can be inspected, edited and saved before N is constructed.',
                                  'COBRApy/pyTFA also support inspection, edits, serialization and reuse. These are not exclusive capabilities or measured usability claims.',
                                  'P edits do not automatically update previously constructed N or biological theta; the separate modular-editing figure should make that responsibility explicit.']}
    q=RES/'panelC_design_proposal.json';q.write_text(json.dumps(proposal,indent=2)+'\n')
    print(json.dumps({'preview':recorded_name(str(p.relative_to(ROOT))),'sha256':sha(p),'proposal':recorded_name(str(q.relative_to(ROOT)))},indent=2))


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--draft',action='store_true');args=parser.parse_args()
    OUT.mkdir(parents=True,exist_ok=True);RES.mkdir(parents=True,exist_ok=True);configure_style()
    if args.draft:draft()
    else:final()


if __name__=='__main__':main()
