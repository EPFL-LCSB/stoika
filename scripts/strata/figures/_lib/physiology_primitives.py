#!/usr/bin/env python3
"""Plot a completed, source-backed flux-constraint transfer example.

Read saved source/protocol/result files only.  This producer never constructs a
metabolic/solver model and never runs optimization.  Model predictions remain
distinct from the published input estimate and its reported standard deviation.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import math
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

RES=ROOT/'results/strata/edit_routes'
OUT=ROOT/'figures/strata/edit_routes'
SOURCE=RES/'physiology_sources.json'
REPORT=RES/'physiology/physiology_report.json'
WIDTH,HEIGHT,MIN_PT=170.,178.,8.5
os.environ['MPLCONFIGDIR']=str(ROOT/'.cache/strata_mplconfig')
os.environ.setdefault('SOURCE_DATE_EPOCH','0')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse,FancyArrowPatch,Patch,Rectangle
from matplotlib.text import Text
from matplotlib.ticker import MaxNLocator

INK,MUTED,GRID='#183047','#4d5b66','#e5eaed'
GREY,GREEN,SKY='#7e8a92','#009E73','#56B4E9'
ARMS=['baseline','published_PPP_interval']
COLORS={'baseline':GREY,'published_PPP_interval':GREEN}
NAMES={'baseline':'No added PPP interval','published_PPP_interval':'Published PPP interval'}
OUTPUTS=['acetate_secretion','oxygen_import','net_transhydrogenase_NADPH']
UNITS='mmol gDW⁻¹ h⁻¹'


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def configure_style():
    p=ROOT/'src/stoika/visualization/publication_style.py'
    spec=importlib.util.spec_from_file_location('strata_v9_physiology_style',p)
    style=importlib.util.module_from_spec(spec);spec.loader.exec_module(style)
    style.apply_publication_style(font_family='Liberation Sans',extra_rc={
        'font.family':['Liberation Sans','DejaVu Sans'],'font.size':MIN_PT,
        'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'strata-v9-physiology',
        'figure.facecolor':'white','savefig.facecolor':'white','savefig.bbox':None,
        'text.color':INK,'axes.unicode_minus':True,
    })


def figure(height=HEIGHT):
    fig=plt.figure(figsize=(WIDTH/25.4,height/25.4))
    ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,WIDTH),ylim=(height,0));ax.axis('off')
    return fig,ax


def text(ax,x,y,label,size=MIN_PT,bold=False,color=INK,ha='left',va='top',**kw):
    return ax.text(x,y,label,fontsize=size,fontweight='bold'if bold else'normal',
                   color=color,ha=ha,va=va,linespacing=1.18,**kw)


def panel(ax,y,letter,title):
    text(ax,3.5,y,letter,size=11,bold=True)
    text(ax,10.5,y+.25,title,size=9.5,bold=True)


def arrow(ax,a,b,color=MUTED,lw=.9):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=8,
                                linewidth=lw,color=color,shrinkA=0,shrinkB=0))


def metabolite(ax,x,y,label,w=23,h=8,color=SKY):
    ax.add_patch(Ellipse((x,y),w,h,edgecolor=color,facecolor='white',linewidth=.9))
    text(ax,x,y,label,ha='center',va='center',size=9,bold=True)


def source_map(ax,source):
    s=source['selected_source'];ratio=s['normalized_oxidative_ppp_entry_mean']
    sd=s['reported_normalized_standard_deviation'];lower,upper=s['chosen_interval']
    glucose=source['original_experimental_context']['summary_values']['glucose_uptake_mean']
    panel(ax,3,'A','A published intracellular-flux estimate becomes a model constraint')
    text(ax,5,11,f'Published ¹³C-based PPP-entry estimate: {100*ratio:.1f} ± {100*sd:.1f}% of glucose uptake (mean ± 1 SD).',
         size=8.5,bold=True,color=GREEN)
    text(ax,5,16,f'Imposed entry / uptake interval: {lower:.3f}–{upper:.3f}; glucose uptake fixed at {glucose:g} {UNITS}.')

    metabolite(ax,17,38,'Glucose',w=25)
    metabolite(ax,57,38,'G6P')
    metabolite(ax,103,38,'6PGL',w=25,color=GREEN)
    metabolite(ax,140,38,'6PG',w=22,color=GREEN)
    arrow(ax,(30,38),(45,38),color=SKY,lw=1)
    text(ax,37.5,29.8,'GLCpts',ha='center',size=8.5,color=INK)
    arrow(ax,(69,38),(90,38),color=GREEN,lw=1.4)
    text(ax,79.5,27.5,'G6PDH2r',ha='center',size=8.5,bold=True,color=GREEN)
    text(ax,79.5,32,'+ NADPH',ha='center',size=8.5,color=GREEN)
    arrow(ax,(116,38),(128,38),color=GREEN,lw=1)
    text(ax,122,29.8,'PGL',ha='center',size=8.5)
    arrow(ax,(152,38),(157,38),color=GREEN,lw=1)
    text(ax,165.5,38,'PPP',ha='right',va='center',size=8.5,bold=True,color=GREEN)

    metabolite(ax,57,55,'F6P',color=GREY)
    ax.add_patch(FancyArrowPatch((57,42.5),(57,50.5),arrowstyle='<->',mutation_scale=8,
                                linewidth=1,color=GREY,shrinkA=0,shrinkB=0))
    text(ax,62,45,'PGI',size=8.5,color=INK)
    arrow(ax,(69,55),(92,55),color=GREY,lw=1)
    text(ax,96,55,'Glycolysis',va='center',size=9,color=INK)
    text(ax,5,62,'Source: Schuetz et al. (2007), Supplementary Table II.',color=MUTED)
    text(ax,5,66,'Glucose-normalized entry flux; not a carbon-atom partition.',color=MUTED)


def legend(ax):
    text(ax,5,72,'Constraint sets in B–C:',bold=True)
    for x,arm in [(48,'baseline'),(106,'published_PPP_interval')]:
        ax.add_patch(Rectangle((x,72.3),4,2.7,fc=COLORS[arm],ec='none'))
        text(ax,x+6,72,NAMES[arm],size=8.5)


def clean_axis(ax):
    ax.spines[['top','right','left']].set_visible(False)
    ax.spines['bottom'].set_color('#8b98a2');ax.spines['bottom'].set_linewidth(.65)
    ax.tick_params(axis='x',labelsize=8.5,color=MUTED,labelcolor=INK,length=2.5,width=.6,pad=2)
    ax.tick_params(axis='y',length=0,pad=6,labelsize=8.5,labelcolor=INK)
    ax.set_axisbelow(True);ax.grid(axis='x',color=GRID,linewidth=.65)


def growth(fig,ax,report):
    panel(ax,80,'B','Effect on predicted maximal growth')
    a=fig.add_axes([57/WIDTH,(HEIGHT-111)/HEIGHT,107/WIDTH,23/HEIGHT])
    values=[report['results_summary'][arm]['maximum_growth']for arm in ARMS]
    for y,(arm,value)in enumerate(zip(ARMS,values)):
        a.barh(y,value,height=.52,color=COLORS[arm],alpha=.93)
        a.text(value+max(values)*.018,y,f'{value:.5f}',fontsize=8.5,va='center',ha='left',color=INK)
    a.set_ylim(1.65,-.65);a.set_xlim(0,max(values)*1.19)
    a.set_yticks([0,1],['No added\nPPP interval','Published\nPPP interval'])
    a.xaxis.set_major_locator(MaxNLocator(nbins=4,min_n_ticks=3))
    a.set_xlabel('Maximum biomass flux (h⁻¹)',fontsize=9,labelpad=3)
    clean_axis(a)


def ranges(fig,ax,report):
    panel(ax,124,'C','Feasible output ranges under the same growth requirement')
    floor=report['common_growth_floor']
    text(ax,5,132,f'Both cases: min–max fluxes at biomass ≥ {floor:.5f} h⁻¹ (90% of the smaller maximum).',color=MUTED)
    titles=['Acetate secretion','Oxygen uptake','Net transhydrogenase\nNADPH flux']
    for i,(output,title)in enumerate(zip(OUTPUTS,titles)):
        left=15+i*55;w=40
        text(ax,left+w/2,139,title,ha='center',size=8.5,bold=True)
        a=fig.add_axes([left/WIDTH,(HEIGHT-164.5)/HEIGHT,w/WIDTH,16/HEIGHT])
        bounds=[report['results_summary'][arm]['output_ranges'][output]for arm in ARMS]
        all_values=[v for pair in bounds for v in pair]
        lo,hi=min(all_values),max(all_values);span=hi-lo
        pad=(span*.10 if span>1e-10 else max(abs(lo)*.1,.1))
        a.set_xlim(0. if lo>=-1e-7 else lo-pad,max(0.,hi+pad))
        for y,(arm,(lower,upper))in enumerate(zip(ARMS,bounds)):
            a.hlines(y,lower,upper,color=COLORS[arm],linewidth=3.1)
            a.vlines([lower,upper],y-.12,y+.12,color=COLORS[arm],linewidth=1)
        a.set_ylim(1.65,-.65);a.set_yticks([])
        a.xaxis.set_major_locator(MaxNLocator(nbins=3,min_n_ticks=3))
        a.set_xlabel(UNITS,fontsize=8.5,labelpad=2.5)
        clean_axis(a)


def code_changed(*recorded):
    """Report, without refusing, code files that changed since the results were recorded."""
    changed = sorted({p for r in recorded for p, d in r.items()
                      if not (ROOT / p).exists() or sha(ROOT / p) != d})
    if changed:
        print("note: code changed since these results were recorded:", ", ".join(changed))


def _frozen_policy():
    """frozen_policy.py of this folder (a third-party input may be withheld by the data archive)."""
    spec=importlib.util.spec_from_file_location('strata_frozen_policy',Path(__file__).resolve().parent/'frozen_policy.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module


def validate_report(source,report):
    assert report['status']=='passed_checked_source_backed_constraint_transfer'
    assert report['source_provenance_sha256']==sha(SOURCE)
    assert sha(ROOT/report['protocol_path'])==report['protocol_sha256']
    # Recorded data must match; code may have changed since the measurement (reported only).
    for path,digest in report['output_sha256'].items():assert sha(ROOT/path)==digest,path
    protocol=report['protocol']
    for path,digest in protocol['input_sha256'].items():
        if not (ROOT/path).is_file() and _frozen_policy().withheld_input(ROOT/path,digest):continue
        assert sha(ROOT/path)==digest,path
    code_changed(report['implementation_sha256'],protocol['implementation_sha256'])
    assert set(report['results_summary'])==set(ARMS)
    assert report['counts']=={'Gurobi_constructions':4,'Gurobi_optimizations':14,
                              'independent_SciPy_HiGHS_optimizations':2,
                              'supported_objective_sync_calls':12}
    assert report['total_optimizations']==16
    assert report['largest_solution_residual']<=report['absolute_check_tolerance']
    assert protocol['FVA']['same_floor_both_arms']is True
    assert protocol['ratio']['chosen_lower']==.282 and protocol['ratio']['chosen_upper']==.308
    assert source['selected_source']['chosen_interval']==[.282,.308]
    assert protocol['medium']['EX_glc__D_e']=={'lb':-7.6,'ub':-7.6}
    raw=json.loads((ROOT/'models/e_coli/e_coli_core/model.json').read_text())
    rx={r['id']:r for r in raw['reactions']}
    for reaction,expected in {
        'GLCpts':{'glc__D_e':-1.,'g6p_c':1.},
        'G6PDH2r':{'g6p_c':-1.,'6pgl_c':1.,'nadph_c':1.},
        'PGL':{'6pgl_c':-1.,'6pgc_c':1.},
        'PGI':{'g6p_c':-1.,'f6p_c':1.},
        'THD2':{'nadph_c':1.},'NADTRHD':{'nadph_c':-1.},
    }.items():
        assert all(rx[reaction]['metabolites'][name]==coefficient for name,coefficient in expected.items())
    summary=report['results_summary']
    assert math.isclose(report['common_growth_floor'],.9*min(summary[a]['maximum_growth']for a in ARMS),abs_tol=1e-12)
    for arm in ARMS:
        assert report['growth_maxima'][arm]['status']=='optimal'
        assert summary[arm]['maximum_growth']==report['growth_maxima'][arm]['objective']
        assert set(summary[arm]['output_ranges'])==set(OUTPUTS)
        for output in OUTPUTS:
            values=summary[arm]['output_ranges'][output]
            assert len(values)==2 and all(math.isfinite(v)for v in values)and values[0]<=values[1]+1e-7
            assert values==[report['FVA'][arm][output][direction]['objective']for direction in ['min','max']]
            assert all(report['FVA'][arm][output][direction]['growth_floor']==report['common_growth_floor']for direction in ['min','max'])
            assert all(report['FVA'][arm][output][direction]['status']=='optimal'for direction in ['min','max'])
    assert summary['published_PPP_interval']['maximum_growth']<=summary['baseline']['maximum_growth']+1e-7
    for output in OUTPUTS:
        base=summary['baseline']['output_ranges'][output]
        interval=summary['published_PPP_interval']['output_ranges'][output]
        assert interval[0]>=base[0]-1e-7 and interval[1]<=base[1]+1e-7


def check_text(fig):
    fig.canvas.draw();renderer=fig.canvas.get_renderer();canvas=fig.bbox
    small=[];outside=[]
    for t in fig.findobj(Text):
        if not t.get_visible()or not t.get_text().strip():continue
        if t.get_fontsize()<MIN_PT-.01:small.append(t.get_text())
        b=t.get_window_extent(renderer)
        if b.x0<-.6 or b.y0<-.6 or b.x1>canvas.width+.6 or b.y1>canvas.height+.6:
            outside.append(t.get_text())
    assert not small and not outside,{'text_below_minimum':small,'text_outside_canvas':outside}
    return {'minimum_text_pt':MIN_PT,'text_below_minimum':small,'text_outside_canvas':outside,
            'canvas_mm':[WIDTH,fig.get_figheight()*25.4],'native_vector_geometry':True,'raster_images':0}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--source-map-preview',action='store_true');args=parser.parse_args()
    OUT.mkdir(parents=True,exist_ok=True);RES.mkdir(parents=True,exist_ok=True)
    configure_style();source=json.loads(SOURCE.read_text())
    if args.source_map_preview:
        fig,ax=figure(70);source_map(ax,source);check_text(fig)
        p=OUT/'fig7_source_map_draft.png';fig.savefig(p,dpi=450,bbox_inches=None);plt.close(fig)
        print(json.dumps({'source_map_only':recorded_name(str(p.relative_to(ROOT))),'sha256':sha(p),'solver_calls':0}));return
    report=json.loads(REPORT.read_text());validate_report(source,report)
    fig,ax=figure();source_map(ax,source);legend(ax);growth(fig,ax,report);ranges(fig,ax,report)
    qa=check_text(fig);formats={}
    for ext in ['pdf','svg','png']:
        p=OUT/f'fig7_physiology.{ext}'
        meta=({'Creator':'STRATA source-backed physiology figure','CreationDate':None,'ModDate':None}if ext=='pdf'
              else{'Creator':'STRATA source-backed physiology figure','Date':None}if ext=='svg'
              else{'Software':'STRATA source-backed physiology figure'})
        fig.savefig(p,dpi=450,bbox_inches=None,metadata=meta)
        formats[ext]={'path':recorded_name(str(p.relative_to(ROOT))),'sha256':sha(p)}
    plt.close(fig)
    input_hashes={recorded_name(str(SOURCE.relative_to(ROOT))):sha(SOURCE),recorded_name(str(REPORT.relative_to(ROOT))):sha(REPORT),
                  report['protocol_path']:report['protocol_sha256']}
    input_hashes.update(report['protocol']['input_sha256']);input_hashes.update(report['implementation_sha256'])
    facts={'scope':'Transfer one published glucose-normalized PPP-entry interval into E. coli core FBA; outputs are conditional model predictions, not new physiology or experimental recreation.',
           'source_estimate':'Schuetz et al. (2007), Supplementary Table II, aerobic wild-type batch column C: G6P oxidation 29.5±1.3 per 100 glucose. The published value is inferred from 13C-based analysis; the error is a reported SD.',
           'input_interval':[.282,.308],'interval_policy':'Chosen published mean±one reported SD; not a 95% CI, probability interval, joint confidence region or robust-optimization guarantee.',
           'fixed_glucose_uptake':7.6,'fixed_glucose_units':UNITS,
           'mapping':'GLCpts is positive glucose import. G6PDH2r makes 6-phosphogluconolactone; PGL converts it to 6-phosphogluconate, preserving entry flux at steady state. The reversible PGI route links G6P and F6P. Selected reactions are shown, with other cosubstrates omitted. Entry/glucose normalization is not a literal carbon-atom partition.',
           'mapping_arrows':'The green path denotes positive oxidative PPP entry, as selected by the published interval. Source G6PDH2r permits reverse flux outside that restriction; the map is not a complete network/reversibility diagram.',
           'constraint_rows':report['protocol']['ratio']['rows'],
           'fixed_uptake_equivalence':'At fixed positive glucose uptake, this ratio interval is numerically equivalent to two bounds on oxidative PPP entry. It is shown as the source-normalized relation to preserve its interpretation, not to claim a uniquely expressible modeling condition.',
           'growth':'Maximize the same biomass objective in both arms. Plot deterministic maxima only; no experimental-growth overlay or invented error bars.',
           'FVA':'Plot min–max marginal feasible ranges for three outputs under the exact same common growth floor equal to 90% of the smaller growth maximum. Different extrema need not be jointly attainable and are not probability intervals. Facets use independent linear scales with identical units.',
           'output_expressions':report['protocol']['FVA']['objectives'],
           'transfer_limits':report['protocol']['limitations'],
           'experimental_growth_context_only':'Original 0.65±0.01/h is not fitted, imposed or plotted as validation. The normalized 2007 ratio and separate 2005 physiological summaries are not established as the same paired replicate.',
           'comparison':'Both constraint sets use the same biological input and Gurobi settings. This is a formulation/use demonstration; COBRApy/optlang and direct solver APIs can also impose the same inequalities.'}
    record={'latex_labels':['fig:physiology'],'formats':formats,'pdf':formats['pdf']['path'],
            'output_sha256':formats['pdf']['sha256'],
            'panels':['A: published PPP-entry estimate, chosen interval and core-model reaction mapping',
                      'B: two predicted maximal growth values',
                      'C: three marginal FVA output ranges at a common growth floor'],
            'caption_facts':facts,'plotted_data':{'results_summary':report['results_summary'],
                  'common_growth_floor':report['common_growth_floor'],'displayed_outputs':OUTPUTS},
            'qa':qa,'measured_usability_or_error_rate_score':False,'observed_growth_validation_overlay':False}
    manifest={'schema_version':1,'created_utc':datetime.now(timezone.utc).isoformat(),
              'producer':recorded_name(str(Path(__file__).relative_to(ROOT))),'producer_sha256':sha(__file__),
              'new_solver_calls':0,'historical_sources_modified':False,'input_sha256':input_hashes,
              'figures':{'fig7_physiology':record}}
    p=RES/'manifest_physiology.json';p.write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({'status':'draft_pending_root_review','manifest':recorded_name(str(p.relative_to(ROOT))),
                      'sha256':sha(p),'formats':formats,'new_solver_calls':0},indent=2))


if __name__=='__main__':main()
