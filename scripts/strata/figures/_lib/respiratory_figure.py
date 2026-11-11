#!/usr/bin/env python3
"""Render all prespecified respiratory-capacity doses, without solving models."""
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

RES = ROOT / 'results/strata/cohort'
OUT = ROOT / 'figures/strata/cohort'
REPORT = RES / 'respiratory/respiratory_report.json'
SOURCE = RES / 'respiratory_sources.json'
W,H,MIN_PT = 170.,165.,8.5
INK,MUTED,GRID = '#183047','#61717d','#e5eaed'
COLORS = {'original_oxygen_bound':'#88959e','respiratory_capacity_15':INK}
LABELS = {'original_oxygen_bound':'Original oxygen bound',
          'respiratory_capacity_15':'Published respiratory capacity'}
os.environ['MPLCONFIGDIR'] = str(ROOT / '.cache/strata_mplconfig')
os.environ.setdefault('SOURCE_DATE_EPOCH','0')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse,FancyArrowPatch,Circle
from matplotlib.text import Text


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def text(ax,x,y,label,size=MIN_PT,bold=False,ha='left',va='top',color=INK,**kw):
    return ax.text(x,y,label,fontsize=size,fontweight='bold' if bold else 'normal',
                   color=color,ha=ha,va=va,linespacing=1.15,**kw)


def arrow(ax,a,b,color=INK,lw=1.):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=8,
                 linewidth=lw,color=color,shrinkA=0,shrinkB=0))


def node(ax,x,y,label,width=22):
    ax.add_patch(Ellipse((x,y),width,9,edgecolor=INK,facecolor='white',linewidth=.9))
    text(ax,x,y,label,ha='center',va='center',bold=True)


def code_changed(*recorded):
    """Report, without refusing, code files that changed since the results were recorded."""
    changed = sorted({p for r in recorded for p, d in r.items()
                      if not (ROOT / p).exists() or sha(ROOT / p) != d})
    if changed:
        print("note: code changed since these results were recorded:", ", ".join(changed))


def main():
    data = json.loads(REPORT.read_text()); source = json.loads(SOURCE.read_text())
    assert data['status'] == 'passed_checked_complete_sensitivity'
    assert sha(ROOT / data['protocol']) == data['protocol_sha256']
    protocol = json.loads((ROOT/data['protocol']).read_text())
    # Recorded data must match; code may have changed since the measurement (reported only).
    for name,h in data['input_sha256'].items(): assert sha(ROOT/name) == h,name
    code_changed(data['implementation_sha256'])
    for name,h in data['output_sha256'].items(): assert sha(ROOT/name) == h,name
    assert source['verified_measurements']['maximal_oxygen_utilization']['value'] == 15.
    assert source['verified_measurements']['maximal_aerobic_glucose_utilization']['value'] == 10.5
    assert protocol['glucose_supply_caps'] == [0.,1.,2.,4.,6.,8.,10.,10.5]
    assert len(data['results']) == 16 and data['feasible_growth_points'] == 14
    assert all(r['status']=='infeasible' for r in data['results'] if r['glucose_supply_cap']==0)
    spec = importlib.util.spec_from_file_location('respiratory_style',ROOT/'src/stoika/visualization/publication_style.py')
    style = importlib.util.module_from_spec(spec);spec.loader.exec_module(style)
    style.apply_publication_style(font_family='Liberation Sans',extra_rc={
        'font.family':['Liberation Sans','DejaVu Sans'],'font.size':MIN_PT,
        'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'strata-v10-respiratory',
        'text.color':INK,'figure.facecolor':'white','savefig.facecolor':'white','savefig.bbox':None})
    fig = plt.figure(figsize=(W/25.4,H/25.4))
    ax = fig.add_axes([0,0,1,1]);ax.set(xlim=(0,W),ylim=(H,0));ax.axis('off')
    text(ax,3.5,3,'A',size=11,bold=True)
    text(ax,10.5,3.3,'A measured respiratory capacity limits carbon use',size=9.5,bold=True)
    text(ax,5,12,'Published W3110 uptake capacities → E. coli core model',size=9,bold=True)
    text(ax,5,18,'Glucose: up to 10.5; oxygen: up to 15 mmol gDW⁻¹ h⁻¹',size=8.5,color=MUTED)
    node(ax,22,39,'Glucose',width=27)
    node(ax,74,39,'Pyruvate',width=29)
    arrow(ax,(36,39),(59,39));text(ax,48,31,'Glycolysis',ha='center')
    node(ax,140,30,'Acetate',width=26)
    arrow(ax,(89,38),(126,31));text(ax,108,25,'Secretion',ha='center')
    node(ax,140,53,'Respiration',width=35)
    arrow(ax,(89,41),(122,52));text(ax,105,49,'TCA',ha='center')
    arrow(ax,(140,66),(140,58));text(ax,140,68,'O₂ uptake ≤15',ha='center',bold=True)
    arrow(ax,(158,53),(165,53));text(ax,165,44,'ATP',ha='right')
    text(ax,5,59,'Same network and maintenance;',color=MUTED)
    text(ax,5,64,'only the stated exchange bounds change.',color=MUTED)
    # Treatment identities deliberately use neutral styling, leaving the seven
    # operation colours reserved for workflow operations in the other figures.
    for x,arm,ls,marker in [(7,'original_oxygen_bound','--','o'),(86,'respiratory_capacity_15','-','s')]:
        ax.plot([x,x+10],[80,80],color=COLORS[arm],linestyle=ls,linewidth=1.2)
        ax.plot(x+5,80,marker=marker,color=COLORS[arm],markersize=3)
        text(ax,x+13,80,LABELS[arm],va='center')
    text(ax,3.5,88,'B',size=11,bold=True)
    text(ax,10.5,88.3,'Maximal growth',size=9.5,bold=True)
    text(ax,88.5,88,'C',size=11,bold=True)
    text(ax,95.5,88.3,'Acetate near maximal growth',size=9.5,bold=True)
    plots = [fig.add_axes([18/W,(H-146)/H,61/W,48/H]),
             fig.add_axes([105/W,(H-146)/H,61/W,48/H])]
    series = {}
    for arm in COLORS:
        rows = sorted([r for r in data['results'] if r['arm']==arm and r['status']=='optimal'],key=lambda r:r['glucose_supply_cap'])
        xs = [r['glucose_supply_cap'] for r in rows]
        growth = [r['maximum_growth'] for r in rows]
        ranges = [r['ranges']['own_near_optimum']['outputs']['acetate_secretion'] for r in rows]
        lo,hi = [r[0] for r in ranges],[r[1] for r in ranges]
        style_args = dict(color=COLORS[arm],linestyle='--' if arm=='original_oxygen_bound' else '-',
                          marker='o' if arm=='original_oxygen_bound' else 's',markersize=3.2,linewidth=1.25)
        plots[0].plot(xs,growth,**style_args)
        plots[1].fill_between(xs,lo,hi,color=COLORS[arm],alpha=.14,linewidth=0)
        plots[1].plot(xs,[(a+b)/2 for a,b in ranges],**style_args)
        plots[1].vlines(xs,lo,hi,color=COLORS[arm],linewidth=1.)
        series[arm] = {'glucose_supply_caps':xs,'growth_maxima':growth,'acetate_minmax_near_own_growth_optimum':ranges}
    for p in plots:
        p.set(xlim=(0,11),xticks=[0,2,4,6,8,10])
        p.spines[['top','right']].set_visible(False)
        p.spines[['left','bottom']].set_color('#84929d')
        p.tick_params(axis='both',labelsize=8.5,width=.6,length=2.5,pad=2)
        p.set_axisbelow(True);p.grid(axis='y',color=GRID,linewidth=.6)
        p.set_xlabel('Glucose uptake limit\n(mmol gDW⁻¹ h⁻¹)',fontsize=8.5,labelpad=3)
    plots[0].set(ylim=(0,1.0),yticks=[0,.25,.5,.75,1.])
    plots[0].set_ylabel('Biomass flux (h⁻¹)',fontsize=8.5,labelpad=3)
    plots[1].set(ylim=(0,8.6),yticks=[0,2,4,6,8])
    plots[1].set_ylabel('Acetate flux (mmol gDW⁻¹ h⁻¹)',fontsize=8.5,labelpad=3)
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    geometry=[];outside=[];small=[]
    for t in fig.findobj(Text):
        if not t.get_visible() or not t.get_text().strip(): continue
        b=t.get_window_extent(renderer)
        geometry.append({'text':t.get_text(),'fontsize_pt':t.get_fontsize(),'bounds_px':[b.x0,b.y0,b.x1,b.y1]})
        if t.get_fontsize()<MIN_PT-.01:small.append(t.get_text())
        if b.x0<-.7 or b.y0<-.7 or b.x1>fig.bbox.width+.7 or b.y1>fig.bbox.height+.7:outside.append(t.get_text())
    assert not small and not outside,(small,outside)
    OUT.mkdir(parents=True,exist_ok=True);formats={}
    for ext in ['pdf','svg','png']:
        path=OUT/('fig7_physiology.'+ext)
        meta={'Creator':'STRATA v10 respiratory sensitivity','CreationDate':None,'ModDate':None} if ext=='pdf' else {'Creator':'STRATA v10 respiratory sensitivity','Date':None} if ext=='svg' else {'Software':'STRATA v10 respiratory sensitivity'}
        fig.savefig(path,dpi=450,bbox_inches=None,metadata=meta)
        formats[ext]={'path':recorded_name(str(path.relative_to(ROOT))),'sha256':sha(path)}
    record={'latex_labels':['fig:physiology_example','fig:lifecycle_example'],
            'panels':['A: transferred respiratory capacity and carbon-use schematic','B: maximal growth across every feasible supply limit','C: marginal acetate ranges near each condition own growth optimum'],
            'formats':formats,'pdf':formats['pdf']['path'],
            'caption_facts':{'published_capacities':{'oxygen':15.,'glucose_upper_endpoint':10.5},
                             'source_is_W3110_38degC_not_core_model_validation':True,
                             'all_prespecified_doses':[0,1,2,4,6,8,10,10.5],
                             'zero_glucose_both_infeasible_no_zero_growth_substitution':True,
                             'curve_connectors_are_guides_not_newly_solved_points':True,
                             'C_uses_each_arm_own_growth_floor_mu_star_minus_1e_7':True,
                             'C_line_is_range_midpoint_not_unique_flux_prediction':True,
                             'C_shading_is_marginal_FVA_not_experimental_uncertainty':True,
                             'common_growth_floor_output_ranges_saved_separately':True,
                             'capacity_is_not_external_hypoxia':True,
                             'neutral_condition_palette_operation_colours_not_repurposed':True},
            'plotted_data':series,'qa':{'minimum_text_pt':MIN_PT,'canvas_mm':[W,H],
                                     'text_below_minimum':small,'text_outside_canvas':outside,'native_vector_geometry':True,'raster_images':0},'text_geometry':geometry}
    manifest={'created_utc':datetime.now(timezone.utc).isoformat(),'producer':recorded_name(str(Path(__file__).relative_to(ROOT))),
              'producer_sha256':sha(__file__),'new_solver_calls_by_renderer':0,
              'input_sha256':{recorded_name(str(p.relative_to(ROOT))):sha(p) for p in [REPORT,SOURCE,ROOT/data['protocol']]},
              'figures':{'fig7_physiology':record}}
    (RES/'manifest_respiratory.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({'figure':formats['pdf']['path'],'plotted_points_per_arm':7,'infeasible_points_retained_in_source':2,'new_optimizations':0},indent=2))


if __name__ == '__main__':main()
