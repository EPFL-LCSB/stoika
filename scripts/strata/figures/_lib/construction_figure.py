#!/usr/bin/env python3
"""Display the same six construction comparisons with shorter figure labels.

Default (no arguments): re-renders the v12 figure from results/strata/benchmark/solve_and_extraction
and checks every value against the v11 master manifest, exactly as before.

Re-render from another construction campaign without touching the v2 outputs:

    python scripts/strata/figures/_lib/construction_figure.py \
        --arch-dir results/strata/benchmark/construction --out-dir figures/strata/figure_manifests/construction \
        --results-dir results/strata/figure_manifests/construction --stem fig2_construction_v4

A non-default --arch-dir skips the v2 master checks (its values are new) and
plots however many timed constructions each route has (all routes must agree).
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import statistics as st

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
MASTER=ROOT/'results/strata/figure_manifests/complete/figure_manifest_complete.json'
OLD=ROOT/'scripts/strata/figures/_lib/cohort_history_figures.py'
os.environ.setdefault('MPLCONFIGDIR','/tmp/strata-clarity-v12-construction-mpl')
os.environ.setdefault('SOURCE_DATE_EPOCH','0')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.text import Text
import numpy as np

MIN_PT=9.0
INK,MUTED,GRID='#183047','#4d5b66','#e5eaed'
JOINT={'facecolor':'#D9F1E9','edgecolor':'#E69F00','hatch':'///','linewidth':.7}


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rel(path):
    path=Path(path);return recorded_name(str(path.relative_to(ROOT)))if path.is_relative_to(ROOT)else str(path)


def bench_path(arch,case,pc):
    """v2 names the files bench_<case>_<pc>.json; v3/v4 add a _construction suffix."""
    p=arch/f'bench_{case}_{pc}.json'
    return p if p.exists() else arch/f'bench_{case}_{pc}_construction.json'


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--arch-dir',default='results/strata/benchmark/solve_and_extraction')
    ap.add_argument('--out-dir',default=recorded_name(str(OUT.relative_to(ROOT))))
    ap.add_argument('--results-dir',default=recorded_name(str(RES.relative_to(ROOT))))
    ap.add_argument('--stem',default='fig2_construction')
    args=ap.parse_args()
    arch=(ROOT/args.arch_dir).resolve();out=(ROOT/args.out_dir).resolve();res=(ROOT/args.results_dir).resolve()
    v2=arch==(ROOT/'results/strata/benchmark/solve_and_extraction').resolve()
    out.mkdir(parents=True,exist_ok=True);res.mkdir(parents=True,exist_ok=True)
    style_path=ROOT/'src/stoika/visualization/publication_style.py'
    sp=importlib.util.spec_from_file_location('clarity_v12_construction_style',style_path)
    style=importlib.util.module_from_spec(sp);sp.loader.exec_module(style)
    style.apply_publication_style(font_family='Liberation Sans',extra_rc={
        'font.family':['Liberation Sans','DejaVu Sans'],'font.size':MIN_PT,
        'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'strata-clarity-v12-construction',
        'figure.facecolor':'white','savefig.facecolor':'white','savefig.bbox':None,'text.color':INK})
    master=json.loads(MASTER.read_text());previous=master['figures']['fig2_construction']
    expected=previous['plotted_data'];inputs=[MASTER,OLD,style_path]
    fig=plt.figure(figsize=(170/25.4,137/25.4))
    fig.legend(handles=[Patch(**JOINT,label='4–5 Recreate objects + construct solver model')],
               loc='upper center',bbox_to_anchor=(.53,.995),frameon=False,
               fontsize=9.5,handlelength=2.3,handleheight=1.0,borderaxespad=.1)
    plotted={};all_stats={}
    for ri,(pc,letter,title,software)in enumerate([
        ('lp','A','FBA','COBRApy'),('milp','B','TFA','pyTFA')]):
        top=.900-ri*.445
        fig.text(.025,top,letter,va='top',ha='left',fontweight='bold',fontsize=11,color=INK)
        fig.text(.063,top,title,va='top',ha='left',fontweight='bold',fontsize=10,color=INK)
        for ci,(case,name)in enumerate([('PUB_EC','iJO1366'),('PUB_SC','Yeast8.3.4'),('PUB_HS','Recon3D')]):
            path=bench_path(arch,case,pc);inputs.append(path)
            if v2:assert sha(path)==master['input_sha256'][recorded_name(str(path.relative_to(ROOT)))],path
            d=json.loads(path.read_text())
            cells={r:[x['wall_s']for x in d['records']if x['kind']=='construction'and x['route']==r]for r in ['P','S']}
            n=len(cells['P']);assert n>0 and all(len(v)==n for v in cells.values())
            if v2:assert n==5
            key=case+'/'+pc
            if v2:assert cells==expected[key]['values_s'],key
            # Each pair has its own scale. Category spacing does not encode data.
            ax=fig.add_axes([.103+ci*.306,top-.294,.232,.222])
            maximum=max(v for values in cells.values()for v in values)
            positions=[0,1.18]
            for xpos,route in zip(positions,['P','S']):
                values=cells[route];median=st.median(values)
                ax.bar(xpos,median,width=.56,zorder=2,**JOINT)
                ax.errorbar(xpos,median,yerr=[[median-min(values)],[max(values)-median]],
                            fmt='none',color=INK,lw=.75,capsize=2,zorder=3)
                ax.scatter(xpos+np.linspace(-.095,.095,n),values,s=10,color=INK,zorder=4)
                ax.text(xpos,max(values)+maximum*.055,f'{median:.3g}',ha='center',va='bottom',
                        fontsize=MIN_PT,color=INK)
            ax.set_title(name,fontsize=9.5,pad=7,fontweight='bold')
            ax.set_ylim(0,maximum*1.32);ax.set_xlim(-.65,1.83)
            ax.set_xticks(positions,[software,'STRATA'])
            ax.tick_params(axis='x',length=0,labelsize=MIN_PT,pad=6)
            ax.tick_params(axis='y',direction='out',length=3,width=.65,colors=MUTED,labelsize=MIN_PT)
            if ci==0:ax.set_ylabel('Joint interval (s)',fontsize=9.5,labelpad=5)
            ax.spines[['top','right']].set_visible(False)
            for spine in ax.spines.values():spine.set_color('#8b98a2');spine.set_linewidth(.6)
            ax.set_axisbelow(True);ax.grid(axis='y',color=GRID,lw=.6)
            saving=st.median(cells['P'])-st.median(cells['S'])
            plotted[key]={'values_s':cells,'absolute_seconds_saved':saving,
                          'optlang_over_STRATA':st.median(cells['P'])/st.median(cells['S'])}
            if v2:assert plotted[key]==expected[key],key
            all_stats[key]={'COBRApy_or_pyTFA':{'median_s':st.median(cells['P']),'min_s':min(cells['P']),'max_s':max(cells['P']),'n':n},
                            'STRATA':{'median_s':st.median(cells['S']),'min_s':min(cells['S']),'max_s':max(cells['S']),'n':n}}
    fig.canvas.draw();renderer=fig.canvas.get_renderer();small=[];outside=[];geometry=[]
    for t in fig.findobj(Text):
        if not t.get_visible()or not t.get_text().strip():continue
        b=t.get_window_extent(renderer)
        geometry.append({'text':t.get_text(),'size_pt':t.get_fontsize(),'bounds_px':[b.x0,b.y0,b.x1,b.y1]})
        if t.get_fontsize()<MIN_PT-.01:small.append(t.get_text())
        if b.x0<-.7 or b.y0<-.7 or b.x1>fig.bbox.width+.7 or b.y1>fig.bbox.height+.7:outside.append(t.get_text())
    if small or outside:raise ValueError({'small':small,'outside':outside})
    formats={}
    for ext in ['pdf','svg','png']:
        p=out/(args.stem+'.'+ext)
        meta={'Creator':'STRATA figure clarity v12','CreationDate':None,'ModDate':None}if ext=='pdf'else{'Creator':'STRATA figure clarity v12','Date':None}if ext=='svg'else{'Software':'STRATA figure clarity v12'}
        fig.savefig(p,dpi=600,bbox_inches=None,metadata=meta)
        formats[ext]={'path':rel(p),'sha256':sha(p)}
    plt.close(fig)
    caption=r'''\caption{Constructing the same optimization problems through the tested
framework routes. \textbf{A}, FBA linear problems. \textbf{B}, TFA mixed-integer
problems. COBRApy and pyTFA identify reconstruction through optlang using the
same coefficient-assignment approach as those frameworks; these are not timed
calls to their complete model-reading or thermodynamic-preparation functions.
STRATA uses its stored optimization problem and production solver interface.
Every route receives the same saved variables, coefficients, bounds and objective,
and Gurobi is used throughout. The green/orange pattern marks one joint timer
for recreating mathematical objects and constructing the solver model
(operations~4--5), not separately measured fractions. Bars and numeric labels
show medians; points show all '''+('five' if v2 else 'eleven' if n==11 else str(n))+r''' constructions and whiskers their minimum--maximum
range. Each model has its own linear axis in seconds. The original metabolic
formulation, model reading, thermodynamic preparation, startup, solving and
solution checking are outside the timer. '''+(r'''The wide LP ranges include approximately
0.6~s of one-time initialization in STRATA's first construction. ''' if v2 else '')+r'''Equivalence here
concerns reconstruction of the same exported formulation, not independently
prepared thermodynamic models. Absolute savings and ratios are given in
Table~\ref{tab:construction}; direct Gurobi controls remain in Supplementary
Figure~\ref{SUPP-fig:supp_direct_controls}.}'''
    cap=res/(('fig2' if v2 else args.stem)+'_caption_proposal.tex');cap.write_text(caption+'\n')
    record={'latex_labels':['fig:construction'],'formats':formats,'pdf':formats['pdf']['path'],'output_sha256':formats['pdf']['sha256'],
            'panels':['A: three FBA problems','B: three TFA problems'],'plotted_data':plotted,
            'caption_facts':{'statistics':('Same five observations, median, minimum–maximum range and numeric medians as v10; independent linear scales per model.' if v2 else f'All {n} timed constructions per route from {args.arch_dir}, median, minimum–maximum range and numeric medians; independent linear scales per model.'),
                             'labels':'Only COBRApy/STRATA in A and pyTFA/STRATA in B. Caption states these are generic prepared-coefficient reconstruction routes, not complete framework pipelines.',
                             'timing':'Saved mathematical coefficients after original FBA/TFA formulation; object recreation plus solver-model construction. All routes use Gurobi.',
                             'operation_encoding':JOINT,'scientific_scope':'Identical exported formulation, not independently prepared TFA equivalence.',
                             'removed_from_artwork':['Gurobi backend sentence','Saved: numeric annotations','route* labels','optlang parentheticals'],
                             'historical_measurements_unchanged':True,'numeric_values_exact_match_v10':v2,'arch_dir':args.arch_dir},
            'qa':{'passed':True,'canvas_mm':[170,137],'minimum_text_pt':MIN_PT,'text_below_minimum':small,'text_outside_canvas':outside,'raster_images':0,'editable_vector_geometry':True},
            'caption_proposal':rel(cap),'caption_proposal_sha256':sha(cap)}
    manifest={'schema_version':1,'status':'rendered_awaiting_independent_review','created_utc':datetime.now(timezone.utc).isoformat(),
              'producer':recorded_name(str(Path(__file__).relative_to(ROOT))),'arch_dir':args.arch_dir,'producer_sha256':sha(__file__),'new_solver_calls':0,'historical_sources_modified':False,
              'input_sha256':{rel(p):sha(p)for p in inputs},'figures':{'fig2_construction':record},
              'numeric_payload_sha256':hashlib.sha256(json.dumps(plotted,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
              'statistics':all_stats}
    suffix='' if args.stem=='fig2_construction' else '_'+args.stem
    (res/f'manifest_construction{suffix}.json').write_text(json.dumps(manifest,indent=2)+'\n')
    (res/f'construction_text_geometry{suffix}.json').write_text(json.dumps(geometry,indent=2)+'\n')
    print(json.dumps({'figure':args.stem,'formats':formats,'numeric_values_exact_match_v10':v2},indent=2))


if __name__=='__main__':main()
