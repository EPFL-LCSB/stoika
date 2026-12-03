#!/usr/bin/env python3
"""Readable cohort figures3–5 with source-operation colours and unchanged data.

Adapted from an earlier cohort figure script. No solver is called;
all48 frozen rows, selected trials and numerical summaries are reused.
"""
from __future__ import annotations
import argparse
from datetime import datetime,timezone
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

OUT=ROOT/'figures/strata/figure_manifests/workflow';RES=ROOT/'results/strata/figure_manifests/workflow'
os.environ.setdefault('MPLCONFIGDIR','/tmp/strata-v12-cohort-figures');os.environ.setdefault('SOURCE_DATE_EPOCH','0')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.legend_handler import HandlerBase
from matplotlib.colors import to_hex
from matplotlib.text import Text
from matplotlib.ticker import FixedLocator,FixedFormatter,NullLocator
import numpy as np

WIDTH=170/25.4;MIN_PT=8.5
INK,MUTED,GRID='#183047','#4d5b66','#e5eaed'
PHASE={'startup':'#b0b0b0','load':'#56B4E9','prepare':'#CC79A7','formulate':'#009E73','translate':'#E69F00','solve':'#0072B2','extract_check':'#D55E00'}
JOINT={'facecolor':'#D9F1E9','edgecolor':PHASE['translate'],'hatch':'///','linewidth':.7}
ARMS=['strata__cache','strata__union','cobra__cache','cobra__union']
NAMES={'strata__cache':'STRATA\none per reconstruction','strata__union':'STRATA\none combined model','cobra__cache':'COBRApy\none per reconstruction','cobra__union':'COBRApy\none combined model'}
COHORT_ORDER=['cobra__union','strata__union','cobra__cache','strata__cache']
NEUTRAL={'strata__cache':'#25323B','strata__union':'#25323B','cobra__cache':'#7A858D','cobra__union':'#7A858D'}
MARKERS={'strata__cache':'o','strata__union':'^','cobra__cache':'s','cobra__union':'D'}
LINES={'strata__cache':'-','strata__union':'--','cobra__cache':'-','cobra__union':'--'}
INPUTS={};FIGURES={}

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(rel):
 p=ROOT/rel;INPUTS[rel]=sha(p);return json.loads(p.read_text())
def module(name,path):
 spec=importlib.util.spec_from_file_location(name,path);obj=importlib.util.module_from_spec(spec);spec.loader.exec_module(obj);return obj

def setup():
 OUT.mkdir(parents=True,exist_ok=True);RES.mkdir(parents=True,exist_ok=True)
 INPUTS['src/stoika/visualization/publication_style.py']=sha(ROOT/'src/stoika/visualization/publication_style.py')
 S=module('v10_cohort_style',ROOT/'src/stoika/visualization/publication_style.py')
 S.apply_publication_style(font_family='Liberation Sans',extra_rc={'font.family':['Liberation Sans','DejaVu Sans'],'font.size':MIN_PT,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'strata-v12-operation-cohort','figure.facecolor':'white','savefig.facecolor':'white','savefig.bbox':None,'text.color':INK})

def clean(ax,horizontal=False):
 ax.spines[['top','right']].set_visible(False);ax.tick_params(direction='out',length=3,width=.65,colors=MUTED,labelsize=MIN_PT);ax.set_axisbelow(True);ax.grid(axis='x'if horizontal else'y',color=GRID,lw=.6)
 for spine in ax.spines.values():spine.set_color('#8b98a2');spine.set_linewidth(.6)
def panel(fig,x,y,letter,title):
 fig.text(x,y,letter,ha='left',va='top',weight='bold',fontsize=11,color=INK);fig.text(x+.035,y,title,ha='left',va='top',weight='bold',fontsize=9.8,color=INK)
def save(fig,stem,labels,panels,facts,data):
 fig.canvas.draw();renderer=fig.canvas.get_renderer();canvas=fig.bbox;small=[];outside=[]
 for t in fig.findobj(Text):
  if not t.get_visible()or not t.get_text().strip():continue
  if t.get_fontsize()<MIN_PT-.01:small.append(t.get_text())
  b=t.get_window_extent(renderer)
  if b.x0<-.7 or b.y0<-.7 or b.x1>canvas.width+.7 or b.y1>canvas.height+.7:outside.append(t.get_text())
 qa={'passed':not small and not outside,'minimum_text_pt':MIN_PT,'text_below_minimum':small,'text_outside_canvas':outside,'canvas_mm':[170,fig.get_figheight()*25.4]}
 if not qa['passed']:raise ValueError(stem+':'+json.dumps(qa))
 formats={}
 for ext in ['pdf','svg','png']:
  p=OUT/(stem+'.'+ext);meta=({'Creator':'STRATA operation-first figures','CreationDate':None,'ModDate':None}if ext=='pdf'else{'Creator':'STRATA operation-first figures','Date':None}if ext=='svg'else{'Software':'STRATA operation-first figures'})
  fig.savefig(p,dpi=600,metadata=meta,bbox_inches=None);formats[ext]={'path':recorded_name(str(p.relative_to(ROOT))),'sha256':sha(p)}
 plt.close(fig);FIGURES[stem]={'latex_labels':labels,'pdf':formats['pdf']['path'],'formats':formats,'panels':panels,'caption_facts':facts,'plotted_data':data,'qa':qa}


def design():
 p=read('results/strata/cohort/cohort/config/pilot_policy.json');assert len(p['models'])==100 and len(p['arms'])==4
 INPUTS['scripts/strata/figures/_lib/concept_primitives.py']=sha(ROOT/'scripts/strata/figures/_lib/concept_primitives.py')
 S=module('v10_original_concept_helpers',ROOT/'scripts/strata/figures/_lib/concept_primitives.py')
 fig,ax=S.figure(137);S.panel(ax,3,'A','The same models, media and objectives')
 for x,y,w,h,tilt in [(16,22,19,9,-17),(35,21,17,8,18),(23,34,22,10,9),(42,34,13,7,-23)]:S.bacterium(ax,x,y,w,h,MUTED,tilt)
 S.text(ax,27,43,'100 independent\nreconstructions',ha='center',bold=True,size=9);S.arrow(ax,52,28,59,28,lw=1,scale=9)
 for x,oxygen,label in [(69,False,'Western\nanoxic'),(85,False,'High fibre\nanoxic'),(101,True,'Western\noxic')]:S.flask(ax,x,25,MUTED,oxygen);S.text(ax,x,34,label,ha='center')
 S.text(ax,85,47,'3 media',ha='center',bold=True,size=9);S.arrow(ax,110,28,117,28,lw=1,scale=9)
 S.bacterium(ax,131,21,15,8,PHASE['solve']);S.arrow(ax,140,21,147,21,color=PHASE['solve'],scale=7);S.bacterium(ax,152,20,9,5,PHASE['solve'],with_network=False);S.bacterium(ax,158,25,8,4.5,PHASE['solve'],with_network=False)
 S.text(ax,142,30,'6  Maximize growth',ha='center',bold=True,size=9);S.text(ax,142,37,'Then maximize\nsecretion rates',ha='center');S.text(ax,142,47,'Growth ≥90% of optimum',ha='center',color=MUTED)
 S.text(ax,5,57,'1, 3, 10 or 30 objectives per model and medium',size=9)
 S.panel(ax,65,'B','Four ways to construct and reuse solver models')
 cards=[(5,74,'STRATA: one per reconstruction','members'),(88,74,'COBRApy: one per reconstruction','members'),(5,107,'STRATA: combined','union'),(88,107,'COBRApy: combined','union')]
 for x,y,title,kind in cards:
  S.box(ax,x,y,77,27,color='#A8B2BA',fill='#FAFBFC',radius=1.6)
  S.text(ax,x+4,y+2.5,title,bold=True,size=9,color=INK)
  if kind=='members':
   for j in range(2):S.model_tile(ax,x+9+j*15,y+15.8,MUTED,w=11,h=9)
   S.text(ax,x+36,y+14,'…',ha='center',size=11,color=MUTED);S.text(ax,x+42,y+11,'100 solver models,\nkept in memory.')
  else:
   S.box(ax,x+4,y+10.5,33,12,color=MUTED,fill='white',radius=.8);S.network(ax,x+19,y+16.5,scale=1.2,color=MUTED,dark='#A8B2BA');S.text(ax,x+41,y+10.5,'One combined model;\nbounds select one\nreconstruction.')
 save(fig,'fig3_cohort_design',['fig:cohort_design'],['A: independent models, media and growth-first objectives','B: retained and combined strategies in both frameworks'],{'models':100,'conditions':3,'requested_budgets':[1,3,10,30],'technical_blocks':3,'full_jobs':48,'scientific_scope':'Independent AGORA2 reconstructions, not interacting community models; medium means nutrient-uptake bounds. Growth precedes selected secretion-rate maximizations with at least 90% of accepted growth minus1e-7. Unavailable endpoints, non-growing cases and exact-state memoization remain explicit.','paired_strategies':'Both STRATA and COBRApy are tested with retained per-member solver models and one exact combined model whose member is selected by bounds. Combined columns share only matching literal IDs and full stoichiometry; absent reactions are fixed to zero.','software_color_encoding':False,'operation_color_scope':'All software labels, source/media drawings and model-strategy diagrams are neutral. Blue denotes operation6 growth/secretion optimization only. No left-edge vertical color strips.','native_controls':'No native-file arm in this prospectively frozen paired campaign. Historical native-file measurements remain separate evidence.','protocol':'results/strata/cohort/cohort/config/pilot_policy.json'}, {'conditions':p['conditions'],'arms':p['arms'],'budgets':p['budgets']})

def cohort_summary():
 d=read('results/strata/cohort/cohort/confirm/summary.json');assert d['state']=='passed'and d['historical_rows_pooled']is False and len(d['rows'])==48 and d['parity']['all_four_arms_compared_including_strata_union'];return d

def series(ax,budgets,cells,arm):
 med=np.array([st.median(v)for v in cells]);lo=np.array([min(v)for v in cells]);hi=np.array([max(v)for v in cells]);ax.plot(budgets,med,color=NEUTRAL[arm],marker=MARKERS[arm],ls=LINES[arm],ms=4,lw=1.05)
 ax.errorbar(budgets,med,yerr=[med-lo,hi-med],fmt='none',ecolor=NEUTRAL[arm],lw=.7,capsize=2)
def xaxis(ax):
 ax.set_xscale('log');ax.set_xlim(.8,37);ax.xaxis.set_major_locator(FixedLocator([1,3,10,30]));ax.xaxis.set_major_formatter(FixedFormatter(['1','3','10','30']));ax.xaxis.set_minor_locator(NullLocator());clean(ax)

def query_budget(d):
 rows=d['rows'];by={(r['budget'],r['block'],r['arm']):r for r in rows};budgets=[1,3,10,30];blocks=[0,1,2]
 fig=plt.figure(figsize=(WIDTH,166/25.4));fig.legend(handles=[Line2D([],[],color=NEUTRAL[a],marker=MARKERS[a],ls=LINES[a],label=NAMES[a].replace('\n',': '),ms=4)for a in ARMS],loc='upper center',bbox_to_anchor=(.52,1),ncol=2,frameon=False,fontsize=MIN_PT,columnspacing=1.5)
 panel(fig,.025,.895,'A','Complete first use');a=fig.add_axes([.12,.525,.84,.30])
 for arm in ARMS:series(a,budgets,[[by[q,b,arm]['first_use_s']for b in blocks]for q in budgets],arm)
 a.set_ylim(0,max(r['first_use_s']for r in rows)*1.12);a.set_ylabel('Elapsed time (s)',fontsize=9);a.set_xlabel('Objectives per model and medium',fontsize=9);xaxis(a)
 panel(fig,.025,.405,'B','COBRApy / STRATA');panel(fig,.54,.405,'C','Joint preparation share')
 b=fig.add_axes([.12,.125,.335,.205]);c=fig.add_axes([.64,.125,.32,.205]);best={};savings=[];ratios=[]
 for q in budgets:
  cb=min(['cobra__cache','cobra__union'],key=lambda arm:st.median(by[q,k,arm]['first_use_s']for k in blocks));ss=min(['strata__cache','strata__union'],key=lambda arm:st.median(by[q,k,arm]['first_use_s']for k in blocks));best[q]={'cobra':cb,'strata':ss}
  ratios.append([by[q,k,cb]['first_use_s']/by[q,k,ss]['first_use_s']for k in blocks]);savings.append(st.median(by[q,k,cb]['first_use_s']for k in blocks)-st.median(by[q,k,ss]['first_use_s']for k in blocks))
 series(b,budgets,ratios,'strata__cache');b.axhline(1,color=MUTED,ls=':',lw=.7);b.set_ylabel('Elapsed-time ratio',fontsize=9);b.set_xlabel('Objectives per model and medium',fontsize=9);xaxis(b)
 for arm in ARMS:series(c,budgets,[[100*by[q,k,arm]['construction_fraction_of_firstuse']for k in blocks]for q in budgets],arm)
 c.set_ylim(0,100);c.set_ylabel('Preparation / first use (%)',fontsize=9);c.set_xlabel('Objectives per model and medium',fontsize=9);xaxis(c)
 save(fig,'fig4_query_budget',['fig:query_budget'],['A: four matched-arm complete first-use curves','B: within-block best-framework time ratios','C: joint construction share'],{'campaign':d['campaign'],'paired_blocks':3,'full_jobs':48,'statistics':'A/C medians and observed min–max of three actual jobs. B selects one fixed arm per framework/budget by its three-block median, then plots paired within-block ratios; no per-block winner picking. Every raw arm remains visible in A/C.','timing':'All arms use the same single enclosing worker subprocess timer including imports, source checks, source preparation, framework construction, optimization, full-flux audits, witness output and cleanup. No native-file arm or historical row pooled.','operation_encoding':'Totals/ratios use neutral markers and line styles. Color is not repurposed to identify software. Construction fraction is the joint recorded load/formulate/construct field, not pure stage 5.','counts':'Requested budgets include growth; unavailable objectives, nonpositive-growth skips and memoized responses are explicit; actual optimization counts appear in the retained parity receipt.'},{'rows':rows,'selected_best_arms':best,'within_block_ratios':ratios,'median_seconds_saved':savings})

class JointOperationKey:
 """One recorded timer identified by overlaid operation-coloured hatches."""

class JointOperationHandler(HandlerBase):
 def create_artists(self,legend,orig_handle,xdescent,ydescent,width,height,fontsize,trans):
  common=dict(xy=(xdescent,ydescent),width=width,height=height,transform=trans)
  artists=[Rectangle(**common,facecolor='#FAFBFC',edgecolor='#7D8992',linewidth=.5)]
  for color,hatch in joint_styles():
   artists.append(Rectangle(**common,facecolor='none',edgecolor=color,linewidth=0,hatch=hatch))
  return artists

def joint_styles():
 return [(PHASE['load'],'///'),(PHASE['formulate'],'\\\\\\'),(PHASE['translate'],'...')]

def joint_bar(ax,y,value,left,height=.58):
 ax.barh(y,value,left=left,height=height,color='#FAFBFC',edgecolor='#7D8992',lw=.45)
 for color,hatch in joint_styles():
  ax.barh(y,value,left=left,height=height,facecolor='none',edgecolor=color,lw=0,hatch=hatch)


def cohort(d):
 rows=[r for r in d['rows']if r['budget']==3];by={arm:[r for r in rows if r['arm']==arm]for arm in ARMS};assert all(len(v)==3 for v in by.values())
 categories=[('source_and_condition_setup_s','Setup (joint)','#EEF1F3','...'),('framework_load_formulate_construct_s','2 + 4 + 5 (joint)',None,None),('input_checks_and_updates_s','Checks / updates (joint)','#B6C0C7','xx'),('optimization_wall_s','6  Solve',PHASE['solve'],None),('flux_retrieval_and_source_checks_s','7  Read / check',PHASE['extract_check'],None),('full_witness_writing_s','7  Save fluxes',PHASE['extract_check'],'...'),('other_overhead_residual_s','Other','#F7F8F9','\\\\')]
 fig=plt.figure(figsize=(WIDTH,178/25.4));panel(fig,.025,.985,'A','First use, three media');panel(fig,.025,.708,'B','Two later media');panel(fig,.025,.438,'C','Peak process memory')
 a=fig.add_axes([.255,.765,.70,.17]);b=fig.add_axes([.255,.49,.70,.17]);c=fig.add_axes([.255,.22,.70,.17]);plotdata={}
 for ax,kind,totalkey,components in [(a,'first_use','first_use_s','first_use_components_s'),(b,'later','later_two_conditions_s','later_two_components_s')]:
  maximum=max(r[totalkey]for r in rows)
  for i,arm in enumerate(COHORT_ORDER):
   selected=sorted(by[arm],key=lambda r:r[totalkey])[1];left=0.
   for key,label,color,hatch in categories:
    value=selected[components][key]
    if value>0:
     if key=='framework_load_formulate_construct_s':joint_bar(ax,i,value,left)
     else:ax.barh(i,value,left=left,height=.58,color=color,edgecolor='#FFFFFF'if hatch is None else'#7D8992',lw=.45,hatch=hatch)
    left+=value
   values=[r[totalkey]for r in by[arm]];med=st.median(values);assert abs(left-med)<1e-7
   ax.errorbar(med,i,xerr=[[med-min(values)],[max(values)-med]],fmt='none',ecolor=INK,lw=.8,capsize=2);ax.scatter(values,i+np.linspace(-.1,.1,3),color=INK,s=10,zorder=4);ax.text(max(values)+maximum*.025,i,f'{med:.2f}',va='center',fontsize=MIN_PT)
   plotdata.setdefault(kind,{})[arm]={'total_values_s':values,'median_total_s':med,'component_trial_block':selected['block'],'components_s':selected[components]}
  ax.set_xlim(0,maximum*1.18);ax.set_ylim(3.65,-.65);ax.set_yticks(range(4),[NAMES[x]for x in COHORT_ORDER]);ax.set_xlabel('Time (s)',fontsize=9);clean(ax,True);ax.tick_params(axis='y',length=0);ax.set_xticks([t for t in ax.get_xticks()if 0<=t<=ax.get_xlim()[1]])
 for i,arm in enumerate(COHORT_ORDER):
  values=[r['peak_rss_mib']for r in by[arm]];med=st.median(values);c.barh(i,med,height=.58,color='#D8DEE2',edgecolor='#7D8992',lw=.5);c.errorbar(med,i,xerr=[[med-min(values)],[max(values)-med]],fmt='none',ecolor=INK,lw=.8,capsize=2);c.scatter(values,i+np.linspace(-.1,.1,3),s=10,color=INK,zorder=4);c.text(max(values)+50,i,f'{med:,.0f}',va='center',fontsize=MIN_PT);plotdata.setdefault('memory',{})[arm]={'values_mib':values,'median_mib':med}
 c.set_xlim(0,max(r['peak_rss_mib']for r in rows)*1.15);c.set_ylim(3.65,-.65);c.set_yticks(range(4),[NAMES[x]for x in COHORT_ORDER]);c.set_xlabel('Peak memory (MiB)',fontsize=9);clean(c,True);c.tick_params(axis='y',length=0);c.set_xticks([t for t in c.get_xticks()if 0<=t<=c.get_xlim()[1]])
 handles=[];labels=[]
 for key,label,color,hatch in categories:
  handles.append(JointOperationKey()if color is None else Patch(fc=color,ec='white'if hatch is None else'#7D8992',hatch=hatch));labels.append(label)
 fig.legend(handles,labels,handler_map={JointOperationKey:JointOperationHandler()},loc='lower center',bbox_to_anchor=(.52,.025),ncol=2,frameon=False,fontsize=MIN_PT,handlelength=2.0,labelspacing=.35,columnspacing=1.4)
 save(fig,'fig5_cohort',['fig:cohort'],['A: complete first-use joint-operation decomposition','B: later-two-medium joint-operation decomposition','C: fresh-worker nonadditive peak memory'],{'campaign':d['campaign'],'budget':3,'technical_blocks':3,'jobs':12,'historical_rows_pooled':False,'top_to_bottom_order':COHORT_ORDER,'retained_definition':'One solver model per reconstruction, kept in memory for subsequent objectives and media.','statistics':'Stacks use the actual median-ranked complete trial for each strategy and boundary, not sums of separate component medians. The later-media trial can differ. All three observations and min–max are shown; B is already included in A. Memory is a process peak and is not additive.','component_limits':d['component_scope'],'operation_palette':'The single recorded read/formulate/construct timer has three full-width overlaid hatches: operation2 light blue, operation4 green and operation5 orange. Their geometry does not allocate any fraction of time to an operation. Pure operation6 is blue and operation7 is vermillion. Other joint groups and memory stay neutral.','joint_timer_scope':'Input/setup includes unseparated reading and checks; update/check includes answer handling. Other is the difference between the complete measured timer and identified intervals, including unseparated startup, cleanup and bookkeeping. The combined-model initial input-check duration is not separately recorded and remains in Other.','composite_key':'Overlaid hatch colours identify included operations within one joint measurement; they do not encode three measured durations.'},plotdata)



def same_strategy_comparisons(d):
 rows=d['rows'];out={}
 for q in [1,3,10,30]:
  record={}
  for strategy,label in [('union','combined'),('cache','one_per_reconstruction')]:
   strata={r['block']:r['first_use_s']for r in rows if r['budget']==q and r['arm']=='strata__'+strategy}
   cobra={r['block']:r['first_use_s']for r in rows if r['budget']==q and r['arm']=='cobra__'+strategy}
   sm=st.median(strata.values());cm=st.median(cobra.values())
   record[label]={'strata_median_s':sm,'cobrapy_median_s':cm,'cobrapy_over_strata_ratio_of_medians':cm/sm,'strata_percent_reduction_in_medians':100*(1-sm/cm),'paired_cobrapy_over_strata_ratios':[cobra[b]/strata[b]for b in [0,1,2]],'three_block_values_s':{'STRATA':strata,'COBRApy':cobra}}
  out[q]=record
 return out

def captions(comparisons):
 return {
  'fig3_cohort_design':{
   'title':'Cohort questions and four construction/reuse strategies.',
   'caption':'A, The same 100 AGORA2 reconstructions are analyzed independently in three media. Each condition first maximizes growth, followed by selected secretion-rate maximizations at a growth requirement of at least 90% of its accepted maximum, with the stated numerical tolerance. Requested counts 1, 3, 10 and 30 include growth; missing exchanges, nonpositive-growth skips and identical-question reuse follow the same rules in every strategy. B, Both frameworks either keep one solver model per reconstruction in memory or use one combined solver model whose bounds select one reconstruction at a time. The combined model is a computational reuse strategy, not an interacting microbial community. The new paired experiment contains 48 complete analysis runs (four strategies × four requested counts × three technical repetitions).',
   'on_artwork_change':'Shorter headings; retained replaced by one-per-reconstruction labels; full assumptions remain in this caption.'},
  'fig4_query_budget':{
   'title':'Complete cohort times across requested optimization counts.',
   'caption':'A, Complete first-use elapsed time for all four strategies. Every route uses the same enclosing process-launch-to-exit timer, including input checks, construction, optimization, full-flux checking and result saving. B, The faster strategy within each framework is selected once per requested count from its three-repetition median, then the three paired COBRApy/STRATA ratios are plotted. No individual repetition chooses its own winner. C, The recorded construction interval divided by complete first use; this interval jointly includes framework-specific reading, formulation and solver construction. Points are medians and whiskers observed minimum–maximum values of three technical repetitions on one host. These data belong only to the new four-strategy experiment. Combined-model times are closer than the individual-model comparison: STRATA medians are 31.62, 41.31, 76.34 and 171.21 s versus 35.67, 46.06, 83.38 and 183.01 s for COBRApy at 1, 3, 10 and 30 objectives, respectively (6.4–11.4%lower median elapsed time). This is a descriptive same-strategy comparison, not a statistical equivalence claim.',
   'same_strategy_comparisons':comparisons,
   'on_artwork_change':'All four curves and the existing paired-ratio selection are preserved; shorter headings and labels.'},
  'fig5_cohort':{
   'title':'Where cohort time is spent, and the memory cost of reuse.',
   'caption':'Three requested maximizations per reconstruction and medium (growth, acetate and butyrate). Strategies are ordered COBRApy combined, STRATA combined, COBRApy one per reconstruction and STRATA one per reconstruction. A, Complete first use across three media. B, The two later media, already included in A. Each stack uses the actual repetition with the median complete time for that strategy and interval; it does not add separately calculated component medians. Dots and whiskers show all three repetitions and their range. Overlaid light-blue, green and orange hatches identify one measured interval covering operations 2 (read), 4 (formulate) and 5 (construct); the three colours do not assign any fraction of that interval to the individual operations. Pure operation 6 (solve) is blue and operation 7 (read/check or save fluxes) is vermillion. Other joint groups stay neutral because their operations were not separately timed: setup combines input preparation and checks; checks/updates includes answer handling; Other is the remaining complete-process time. C, Peak process memory in MiB, which is not an elementary-operation duration and is not additive. One-per-reconstruction models remain in memory for later objectives and media.',
   'on_artwork_change':'Requested strategy order; short operation key; a single composite-hatch construction segment with no invented time split; neutral memory.'}
 }

def main():
 setup();INPUTS['scripts/strata/figures/_lib/cohort_history_figures.py']=sha(ROOT/'scripts/strata/figures/_lib/cohort_history_figures.py')
 previous=read('results/strata/cohort/manifest_cohort_figures.json')
 design();data=cohort_summary();query_budget(data);cohort(data)
 numerical={}
 for stem in ['fig3_cohort_design','fig4_query_budget','fig5_cohort']:
  equal=json.loads(json.dumps(FIGURES[stem]['plotted_data']))==previous['figures'][stem]['plotted_data']
  if not equal:raise AssertionError('Numerical content changed: '+stem)
  FIGURES[stem]['numerical_data_unchanged']=True
  numerical[stem]={'exact_plotted_data_equal_v10':True,'previous_pdf':previous['figures'][stem]['pdf'],'previous_pdf_sha256':previous['figures'][stem]['formats']['pdf']['sha256']}
 comparisons=same_strategy_comparisons(data)
 FIGURES['fig4_query_budget']['caption_facts']['same_strategy_comparisons']=comparisons
 manifest={'schema_version':1,'created_utc':datetime.now(timezone.utc).isoformat(),'producer':recorded_name(str(Path(__file__).relative_to(ROOT))),'producer_sha256':sha(Path(__file__)),'new_solver_calls':0,'historical_sources_modified':False,'input_sha256':INPUTS,'operation_palette':PHASE,'joint_2_4_5_encoding':{'method':'Full-width overlaid blue/green/orange hatches on one recorded segment; no duration partition.','operations':[2,4,5],'hatch_styles':joint_styles()},'software_identity_uses_operation_colors':False,'figures':FIGURES}
 path=RES/'manifest_cohort_figures.json';path.write_text(json.dumps(manifest,indent=2)+'\n')
 (RES/'numeric_review_cohort.json').write_text(json.dumps({'status':'passed','new_solver_calls':0,'raw_rows':48,'raw_rows_reused_without_change':True,'summary_sha256':sha(ROOT/'results/strata/cohort/cohort/confirm/summary.json'),'plots':numerical,'same_strategy_comparisons':comparisons,'figure5_top_to_bottom':COHORT_ORDER},indent=2)+'\n')
 proposals=captions(comparisons)
 (RES/'caption_proposals_cohort.json').write_text(json.dumps(proposals,indent=2)+'\n')
 (RES/'caption_proposals_cohort.txt').write_text('\n\n'.join(k+'\n'+v['title']+'\n'+v['caption']for k,v in proposals.items())+'\n')
 print(json.dumps({'manifest':recorded_name(str(path.relative_to(ROOT))),'figures':list(FIGURES),'exact_numerical_reuse_passed':True}))

if __name__=='__main__':main()
