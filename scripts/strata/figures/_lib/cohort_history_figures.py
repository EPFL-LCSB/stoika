#!/usr/bin/env python3
"""Operation-colored construction/workload figures; no native solver calls.

Figures2/3 can render before the new cohort completes. Figures4/5 require its
complete checked48-job summary; no historical rows are substituted.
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

OUT=ROOT/'figures/strata/cohort';RES=ROOT/'results/strata/cohort'
os.environ.setdefault('MPLCONFIGDIR','/tmp/strata-v10-cohort-figures');os.environ.setdefault('SOURCE_DATE_EPOCH','0')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import to_hex
from matplotlib.text import Text
from matplotlib.ticker import FixedLocator,FixedFormatter,NullLocator
import numpy as np

WIDTH=170/25.4;MIN_PT=8.5
INK,MUTED,GRID='#183047','#4d5b66','#e5eaed'
PHASE={'startup':'#b0b0b0','load':'#56B4E9','prepare':'#CC79A7','formulate':'#009E73','translate':'#E69F00','solve':'#0072B2','extract_check':'#D55E00'}
JOINT={'facecolor':'#D9F1E9','edgecolor':PHASE['translate'],'hatch':'///','linewidth':.7}
ARMS=['strata__cache','strata__union','cobra__cache','cobra__union']
NAMES={'strata__cache':'STRATA\nretained per model','strata__union':'STRATA\none combined model','cobra__cache':'COBRApy\nretained per model','cobra__union':'COBRApy\none combined model'}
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
 S.apply_publication_style(font_family='Liberation Sans',extra_rc={'font.family':['Liberation Sans','DejaVu Sans'],'font.size':MIN_PT,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'strata-v10-operation-cohort','figure.facecolor':'white','savefig.facecolor':'white','savefig.bbox':None,'text.color':INK})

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

def construction():
 fig=plt.figure(figsize=(WIDTH,155/25.4));fig.text(.5,.985,'Gurobi backend used for every route',ha='center',va='top',fontsize=9,color=INK)
 fig.legend(handles=[Patch(**JOINT,label='4–5  Formulate + construct, timed together')],loc='upper center',bbox_to_anchor=(.52,.96),frameon=False,fontsize=9,handlelength=2.2)
 plotted={}
 for ri,(pc,letter,title,software)in enumerate([('lp','A','FBA linear problems','COBRApy'),('milp','B','TFA mixed-integer problems','pyTFA')]):
  top=.89-ri*.40;panel(fig,.025,top,letter,title)
  for ci,(case,name)in enumerate([('PUB_EC','iJO1366'),('PUB_SC','Yeast8.3.4'),('PUB_HS','Recon3D')]):
   d=read(f'results/strata/benchmark/solve_and_extraction/bench_{case}_{pc}.json');cells={r:[x['wall_s']for x in d['records']if x['kind']=='construction'and x['route']==r]for r in ['P','S']};assert all(len(v)==5 for v in cells.values())
   ax=fig.add_axes([.095+ci*.31,top-.29,.235,.21]);maximum=max(v for values in cells.values()for v in values)
   for j,route in enumerate(['P','S']):
    values=cells[route];median=st.median(values);ax.bar(j,median,width=.58,zorder=2,**JOINT)
    ax.errorbar(j,median,yerr=[[median-min(values)],[max(values)-median]],fmt='none',color=INK,lw=.7,capsize=2,zorder=3)
    ax.scatter(j+np.linspace(-.10,.10,5),values,s=9,color=INK,zorder=4)
    ax.text(j,max(values)+maximum*.055,f'{median:.3g}',ha='center',va='bottom',fontsize=MIN_PT,color=INK)
   ax.set_title(name,fontsize=9.2,pad=7,weight='bold');ax.set_ylim(0,maximum*1.30);ax.set_xlim(-.6,1.6)
   ax.set_xticks([0,1],[software+' route*\n(optlang)','STRATA']);ax.tick_params(axis='x',length=0)
   if ci==0:ax.set_ylabel('Construction time (s)',fontsize=9)
   clean(ax);saving=st.median(cells['P'])-st.median(cells['S'])
   fig.text(.095+ci*.31+.1175,top-.355,f'Saved: {saving:.3g} s',ha='center',fontsize=MIN_PT,color=MUTED)
   plotted[case+'/'+pc]={'values_s':cells,'absolute_seconds_saved':saving,'optlang_over_STRATA':st.median(cells['P'])/st.median(cells['S'])}
 save(fig,'fig2_construction',['fig:construction'],['A: three FBA problems','B: three TFA problems'],{'scope':'Both routes receive the same parsed lossless coefficient registry; source loading, thermodynamic preparation and original biological formulation/export precede timing. Actual in-process route wall includes number decoding, route-local imports/initialization, generic mathematical object creation and native construction/update.','labels':'COBRApy route (optlang)* and pyTFA route (optlang)* identify the efficient empty-constraint/set_linear_coefficients construction idiom, not measured COBRApy/pyTFA import/prepare/convert calls. STRATA uses its generic abstract problem plus production Gurobi translator. All use Gurobi.','operation_encoding':'All bars share identical pale-green/orange-hatched joint4–5encoding. It indicates an unseparated joint construction timer, not measured fractions attributable to original biological formulation versus solver construction.','statistics':'Median over five route builds; actual points/min–max; numeric labels are medians placed above maximum whisker.','software_color_encoding':False,'historical_measurements_unchanged':True,'complete_direct_controls':'Unmodified full four-route comparison remains Supplementary FigureS11.'},plotted)

def design():
 p=read('results/strata/cohort/cohort/config/pilot_policy.json');assert len(p['models'])==100 and len(p['arms'])==4
 INPUTS['scripts/strata/figures/_lib/concept_primitives.py']=sha(ROOT/'scripts/strata/figures/_lib/concept_primitives.py')
 S=module('v10_original_concept_helpers',ROOT/'scripts/strata/figures/_lib/concept_primitives.py')
 fig,ax=S.figure(137);S.panel(ax,3,'A','The same biological questions for every construction strategy')
 for x,y,w,h,tilt in [(16,22,19,9,-17),(35,21,17,8,18),(23,34,22,10,9),(42,34,13,7,-23)]:S.bacterium(ax,x,y,w,h,MUTED,tilt)
 S.text(ax,27,43,'100 independent\nmicrobial models',ha='center',bold=True,size=9);S.arrow(ax,52,28,59,28,lw=1,scale=9)
 for x,oxygen,label in [(69,False,'Western\nanoxic'),(85,False,'High fibre\nanoxic'),(101,True,'Western\noxic')]:S.flask(ax,x,25,MUTED,oxygen);S.text(ax,x,34,label,ha='center')
 S.text(ax,85,47,'3 growth media',ha='center',bold=True,size=9);S.arrow(ax,110,28,117,28,lw=1,scale=9)
 S.bacterium(ax,131,21,15,8,PHASE['solve']);S.arrow(ax,140,21,147,21,color=PHASE['solve'],scale=7);S.bacterium(ax,152,20,9,5,PHASE['solve'],with_network=False);S.bacterium(ax,158,25,8,4.5,PHASE['solve'],with_network=False)
 S.text(ax,142,30,'6  Growth first',ha='center',bold=True,size=9);S.text(ax,142,37,'Then maximal\nsecretion rates',ha='center');S.text(ax,142,47,'≥90% of maximal growth',ha='center',color=MUTED)
 S.text(ax,5,57,'1, 3, 10 or 30 requested maximizations per model and medium, including growth.',size=9)
 S.panel(ax,65,'B','Construct once, then retain each of four framework strategies')
 cards=[(5,74,'STRATA: retained','members'),(88,74,'COBRApy: retained','members'),(5,107,'STRATA: combined','union'),(88,107,'COBRApy: combined','union')]
 for x,y,title,kind in cards:
  S.box(ax,x,y,77,27,color='#A8B2BA',fill='#FAFBFC',radius=1.6)
  S.text(ax,x+4,y+2.5,title,bold=True,size=9,color=INK)
  if kind=='members':
   for j in range(2):S.model_tile(ax,x+9+j*15,y+15.8,MUTED,w=11,h=9)
   S.text(ax,x+36,y+14,'…',ha='center',size=11,color=MUTED);S.text(ax,x+42,y+11,'One solver model\nper reconstruction;\nretained in memory.')
  else:
   S.box(ax,x+4,y+10.5,33,12,color=MUTED,fill='white',radius=.8);S.network(ax,x+19,y+16.5,scale=1.2,color=MUTED,dark='#A8B2BA');S.text(ax,x+41,y+10.5,'One combined model;\nset reaction bounds\nfor selected model.')
 save(fig,'fig3_cohort_design',['fig:cohort_design'],['A: independent models, media and growth-first objectives','B: retained and combined strategies in both frameworks'],{'models':100,'conditions':3,'requested_budgets':[1,3,10,30],'technical_blocks':3,'full_jobs':48,'scientific_scope':'Independent AGORA2 reconstructions, not interacting community models; medium means nutrient-uptake bounds. Growth precedes selected secretion-rate maximizations with at least90%of accepted growth minus1e-7. Unavailable endpoints, non-growing cases and exact-state memoization remain explicit.','paired_strategies':'Both STRATA and COBRApy are tested with retained per-member solver models and one exact combined model whose member is selected by bounds. Combined columns share only matching literal IDs and full stoichiometry; absent reactions are fixed to zero.','software_color_encoding':False,'operation_color_scope':'All software labels, source/media drawings and model-strategy diagrams are neutral. Blue denotes operation6 growth/secretion optimization only. No left-edge vertical color strips.','native_controls':'No native-file arm in this prospectively frozen paired campaign. Historical native-file measurements remain separate evidence.','protocol':'results/strata/cohort/cohort/config/pilot_policy.json'}, {'conditions':p['conditions'],'arms':p['arms'],'budgets':p['budgets']})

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
 panel(fig,.025,.895,'A','Complete first-use time');a=fig.add_axes([.12,.525,.84,.30])
 for arm in ARMS:series(a,budgets,[[by[q,b,arm]['first_use_s']for b in blocks]for q in budgets],arm)
 a.set_ylim(0,max(r['first_use_s']for r in rows)*1.12);a.set_ylabel('Elapsed time (s)',fontsize=9);a.set_xlabel('Requested maximizations per model and medium',fontsize=9);xaxis(a)
 panel(fig,.025,.405,'B','Best COBRApy / best STRATA');panel(fig,.54,.405,'C','Recorded construction share')
 b=fig.add_axes([.12,.125,.335,.205]);c=fig.add_axes([.64,.125,.32,.205]);best={};savings=[];ratios=[]
 for q in budgets:
  cb=min(['cobra__cache','cobra__union'],key=lambda arm:st.median(by[q,k,arm]['first_use_s']for k in blocks));ss=min(['strata__cache','strata__union'],key=lambda arm:st.median(by[q,k,arm]['first_use_s']for k in blocks));best[q]={'cobra':cb,'strata':ss}
  ratios.append([by[q,k,cb]['first_use_s']/by[q,k,ss]['first_use_s']for k in blocks]);savings.append(st.median(by[q,k,cb]['first_use_s']for k in blocks)-st.median(by[q,k,ss]['first_use_s']for k in blocks))
 series(b,budgets,ratios,'strata__cache');b.axhline(1,color=MUTED,ls=':',lw=.7);b.set_ylabel('Elapsed-time ratio',fontsize=9);b.set_xlabel('Requested maximizations',fontsize=9);xaxis(b)
 for arm in ARMS:series(c,budgets,[[100*by[q,k,arm]['construction_fraction_of_firstuse']for k in blocks]for q in budgets],arm)
 c.set_ylim(0,100);c.set_ylabel('Construction / first use (%)',fontsize=9);c.set_xlabel('Requested maximizations',fontsize=9);xaxis(c)
 save(fig,'fig4_query_budget',['fig:query_budget'],['A: four matched-arm complete first-use curves','B: within-block best-framework time ratios','C: joint construction share'],{'campaign':d['campaign'],'paired_blocks':3,'full_jobs':48,'statistics':'A/Cmedians and observedmin–max of three actual jobs. Bselects one fixed arm per framework/budget by its three-block median, then plots paired within-block ratios; no per-block winner picking. Every raw arm remains visible inA/C.','timing':'All arms use the same single enclosing worker subprocess timer including imports, source checks, source preparation, framework construction, optimization, full-flux audits, witness output and cleanup. No native-file arm or historical row pooled.','operation_encoding':'Totals/ratios use neutral markers and line styles. Color is not repurposed to identify software. Construction fraction is the joint recorded load/formulate/construct field, not pure stage5.','counts':'Requested budgets include growth; unavailable objectives, nonpositive-growth skips and memoized responses are explicit; actual optimization counts appear in the retained parity receipt.'},{'rows':rows,'selected_best_arms':best,'within_block_ratios':ratios,'median_seconds_saved':savings})

def cohort(d):
 rows=[r for r in d['rows']if r['budget']==3];by={arm:[r for r in rows if r['arm']==arm]for arm in ARMS};assert all(len(v)==3 for v in by.values())
 categories=[('source_and_condition_setup_s','Input / medium setup (joint)','#EEF1F3','...'),('framework_load_formulate_construct_s','Read + formulate + construct (joint)','#CED5DA','///'),('input_checks_and_updates_s','Checks + updates (joint)','#B6C0C7','xx'),('optimization_wall_s','6  Optimization',PHASE['solve'],None),('flux_retrieval_and_source_checks_s','7  Flux retrieval + source checks',PHASE['extract_check'],None),('full_witness_writing_s','7  Save complete flux vectors',PHASE['extract_check'],'...'),('other_overhead_residual_s','Other overhead (residual)','#F7F8F9','\\\\')]
 fig=plt.figure(figsize=(WIDTH,178/25.4));panel(fig,.025,.985,'A','First use: all three media, including construction');panel(fig,.025,.708,'B','Two later media, reusing constructed models');panel(fig,.025,.438,'C','Peak memory of each fresh worker process')
 a=fig.add_axes([.235,.765,.72,.17]);b=fig.add_axes([.235,.49,.72,.17]);c=fig.add_axes([.235,.22,.72,.17]);plotdata={}
 for ax,kind,totalkey,components in [(a,'first_use','first_use_s','first_use_components_s'),(b,'later','later_two_conditions_s','later_two_components_s')]:
  maximum=max(r[totalkey]for r in rows)
  for i,arm in enumerate(ARMS):
   selected=sorted(by[arm],key=lambda r:r[totalkey])[1];left=0.
   for key,label,color,hatch in categories:
    value=selected[components][key]
    if value>0:ax.barh(i,value,left=left,height=.58,color=color,edgecolor='#FFFFFF'if hatch is None else'#7D8992',lw=.45,hatch=hatch)
    left+=value
   values=[r[totalkey]for r in by[arm]];med=st.median(values);assert abs(left-med)<1e-7
   ax.errorbar(med,i,xerr=[[med-min(values)],[max(values)-med]],fmt='none',ecolor=INK,lw=.8,capsize=2);ax.scatter(values,i+np.linspace(-.1,.1,3),color=INK,s=10,zorder=4);ax.text(max(values)+maximum*.025,i,f'{med:.2f}',va='center',fontsize=MIN_PT)
   plotdata.setdefault(kind,{})[arm]={'total_values_s':values,'median_total_s':med,'component_trial_block':selected['block'],'components_s':selected[components]}
  ax.set_xlim(0,maximum*1.18);ax.set_ylim(3.65,-.65);ax.set_yticks(range(4),[NAMES[x]for x in ARMS]);ax.set_xlabel('Elapsed time (s)',fontsize=9);clean(ax,True);ax.tick_params(axis='y',length=0);ax.set_xticks([t for t in ax.get_xticks()if 0<=t<=ax.get_xlim()[1]])
 for i,arm in enumerate(ARMS):
  values=[r['peak_rss_mib']for r in by[arm]];med=st.median(values);c.barh(i,med,height=.58,color='#D8DEE2',edgecolor='#7D8992',lw=.5);c.errorbar(med,i,xerr=[[med-min(values)],[max(values)-med]],fmt='none',ecolor=INK,lw=.8,capsize=2);c.scatter(values,i+np.linspace(-.1,.1,3),s=10,color=INK,zorder=4);c.text(max(values)+50,i,f'{med:,.0f}',va='center',fontsize=MIN_PT);plotdata.setdefault('memory',{})[arm]={'values_mib':values,'median_mib':med}
 c.set_xlim(0,max(r['peak_rss_mib']for r in rows)*1.15);c.set_ylim(3.65,-.65);c.set_yticks(range(4),[NAMES[x]for x in ARMS]);c.set_xlabel('Peak process memory (MiB)',fontsize=9);clean(c,True);c.tick_params(axis='y',length=0);c.set_xticks([t for t in c.get_xticks()if 0<=t<=c.get_xlim()[1]])
 fig.legend(handles=[Patch(fc=color,ec='white'if hatch is None else'#7D8992',hatch=hatch,label=label)for _,label,color,hatch in categories],loc='lower center',bbox_to_anchor=(.52,.025),ncol=2,frameon=False,fontsize=MIN_PT,handlelength=2.0,labelspacing=.35,columnspacing=1.1)
 save(fig,'fig5_cohort',['fig:cohort'],['A: complete first-use joint-operation decomposition','B: later-two-medium joint-operation decomposition','C: fresh-worker nonadditive peak memory'],{'campaign':d['campaign'],'budget':3,'technical_blocks':3,'jobs':12,'historical_rows_pooled':False,'statistics':'Stacks use the component values of the actual median-ranked total trial for each strategy and boundary, not sums of separate component medians. Later-boundary median-ranked block may differ. All3totals/dots and min–max shown. B is a subset ofA. Memory shows actual fresh-workerVmHWM, not an additive phase sum.','component_limits':d['component_scope'],'operation_palette':'Only pure stage6optimization and stage7retrieval/checking/output receive their operation colors. Other recorded inseparable groups use neutral hatching. Software identity remains neutral.','timing':'Source/condition setup, frameworkloading/formulation/nativeconstruction and answerupdate/check groups remain combined; unmeasured union initial gate duration remains in residual. No seven-phase decomposition is invented.'},plotdata)

def historical_controls():
 old_path=ROOT/'scripts/strata/figures/_lib/cohort_primitives.py'
 INPUTS[recorded_name(str(old_path.relative_to(ROOT)))]=sha(old_path)
 old=module('v10_immutable_historical_renderers',old_path)
 old.INPUTS=INPUTS
 # Only software branding changes: stage colors and all measured values stay fixed.
 old.COBRA='#66737D';old.STRATA='#25323B';old.NATIVE='#8A959D'
 old.COLORS={'strata__cache':'#25323B','cobra__union':'#66737D','cobra__cache':'#66737D','native__artifact_members':'#8A959D'}
 original_colors=dict(old.COLORS)
 def captured(fig,stem,labels,panels,facts,data=None):
  mapping={'fig5_cohort':('figS15_historical_cohort','fig:supp_historical_cohort'),'fig4_query_budget':('figS16_historical_query_budget','fig:supp_historical_query_budget')}
  target,label=mapping[stem]
  facts=dict(facts,revision='Historical numerical data unchanged; software branding changed to neutral identifiers. This is not the new paired four-framework campaign.',software_color_encoding=False)
  if stem=='fig5_cohort':
   fig.set_size_inches(WIDTH,178/25.4)
   for text in list(fig.texts):
    if text.get_text().startswith(('Stacks:','Hatching marks','Saved-file memory')):text.remove()
   joint={'#eef1f3':'...','#ced5da':'///','#b6c0c7':'xx','#f7f8f9':'\\\\'}
   for patch in [p for ax in fig.axes[:2]for p in ax.patches]+[p for legend in fig.legends for p in legend.get_patches()]:
    color=to_hex(patch.get_facecolor()).lower()
    if color in joint:patch.set_edgecolor('#7D8992');patch.set_hatch(joint[color]);patch.set_linewidth(.45)
   for legend in fig.legends:legend.set_bbox_to_anchor((.5,.03),transform=fig.transFigure)
   labels_short={'inputs_setup':'Input / medium setup (joint)','construction':'Read / construct / file load (joint)','updates_checks':'Checks + updates (joint)','solve':'6  Optimization','extract_check':'7  Flux retrieval + source checks','other':'Other overhead (residual)'}
   categories=[]
   for key,_,color,hatch in data['component_categories']:categories.append((key,labels_short[key],color,joint.get(color.lower(),hatch)))
   data['component_categories']=categories
   for legend in fig.legends:
    for text,category in zip(legend.get_texts(),categories):text.set_text(category[1])
   facts['palette']='Only stage6optimization and stage7retrieval/checking are colored; joint timers and residuals use neutral hatching. Memory and software identifiers are neutral.'
   facts['caption_only_details']='Median-trial policy, joint-timer scope and native-file peak-memory maximum were moved from artwork footers to the caption, without changing numerical data.'
  elif stem=='fig4_query_budget':
   fig.set_size_inches(WIDTH,155/25.4)
   for text in list(fig.texts):
    if text.get_text().startswith(('Points:','Saved-file first use')):text.remove()
   facts['caption_only_details']='Technical-trial/min--max and separately timed native-file preparation details were moved to the caption, without changing numerical data.'
  save(fig,target,[label],panels,facts,data or {})
 old.save=captured
 # Peak-memory bars have no elementary-operation identity; keep them neutral.
 old.COLORS={arm:'#CED5DA'for arm in old.ORDER}
 old.PHASE=dict(old.PHASE,load='#EEF1F3',formulate='#B6C0C7',combined='#CED5DA',startup='#F7F8F9')
 old.cohort(read('results/strata/guardrails/timing_audit.json'))
 old.COLORS=original_colors
 previous=read('results/strata/edit_routes/figure_manifest_complete.json')
 old.query_budget({'rows':previous['figures']['fig4_query_budget']['plotted_data']['rows']})
 for field in ['timing','memory']:assert json.loads(json.dumps(FIGURES['figS15_historical_cohort']['plotted_data'][field]))==previous['figures']['fig5_cohort']['plotted_data'][field]
 assert json.loads(json.dumps(FIGURES['figS16_historical_query_budget']['plotted_data']))==previous['figures']['fig4_query_budget']['plotted_data']
 for name in ['figS15_historical_cohort','figS16_historical_query_budget']:
  FIGURES[name]['caption_facts']['plotted_numeric_data_exactly_equal_v9']=True


def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--only',choices=['construction-design','cohort','historical','all'],default='all');args=parser.parse_args();setup()
 manifest_path=RES/'manifest_cohort_figures.json'
 if manifest_path.exists():
  previous=json.loads(manifest_path.read_text());FIGURES.update(previous['figures']);INPUTS.update(previous.get('input_sha256',{}))
 if args.only in ['construction-design','all']:construction();design()
 if args.only in ['cohort','all']:data=cohort_summary();query_budget(data);cohort(data)
 if args.only in ['historical','all']:historical_controls()
 manifest={'schema_version':1,'created_utc':datetime.now(timezone.utc).isoformat(),'producer':recorded_name(str(Path(__file__).relative_to(ROOT))),'producer_sha256':sha(Path(__file__)),'new_solver_calls':0,'historical_sources_modified':False,'input_sha256':INPUTS,'operation_palette':PHASE,'joint4_5encoding':JOINT,'software_identity_uses_operation_colors':False,'figures':FIGURES}
 manifest_path.write_text(json.dumps(manifest,indent=2)+'\n');print(json.dumps({'manifest':recorded_name(str(manifest_path.relative_to(ROOT))),'sha256':sha(manifest_path),'figures':list(FIGURES)},indent=2))
if __name__=='__main__':main()
