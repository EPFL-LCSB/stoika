#!/usr/bin/env python3
"""Repartition frozen STRATA panels and plot the measured query-budget study.

Twelve historical artworks are copied exactly; the architecture diagram
receives a label-only revision. The new Figure 3 consumes a checked numerical
payload derived from completed trials, not projections or generated samples.
"""
from __future__ import annotations
import copy
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil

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

OLD = ROOT / 'results/strata/figure_manifests/editorial/figure_manifest.json'
PAYLOAD = ROOT / 'results/strata/figure_manifests/workload/paper_payload.json'
OUT = ROOT / 'figures/strata/figure_manifests/workload'
MANIFEST = ROOT / 'results/strata/figure_manifests/workload/figure_manifest.json'
_spec = importlib.util.spec_from_file_location('frozen_strata_style', ROOT / 'scripts/strata/figures/_lib/print_style.py')
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
import numpy as np

import frozen_policy  # a pinned policy may be a verified redaction

MAIN = ['fig1_architecture','fig2_construction','fig3_query_budget','fig4_cohort']
SUPP = ['figS1_formulations','figS2_screen','figS3_first_answer','figS4_next_answer',
        'figS5_variability','figS6_parallel','figS7_sequential','figS8_yeast_interventions',
        'figS9_extensions','figS10_yeast_audit']
ARMS = ['strata_cache','cobra_cache','cobra_union','native_files']
COLOUR = {'strata_cache': S.STRATA,'cobra_cache': S.PYTHON,'cobra_union': S.PYTHON,'native_files': S.NATIVE}
LINE = {'strata_cache': '-', 'cobra_cache': ':', 'cobra_union': '-', 'native_files': '--'}
MARKER = {'strata_cache': 'o','cobra_cache': 's','cobra_union': '^','native_files': 'D'}
NAME = {'strata_cache':'STRATA cache','cobra_cache':'COBRApy cache','cobra_union':'COBRApy union','native_files':'Prepared Gurobi files'}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def x_axis(ax):
    ax.set_xscale('log')
    ax.set_xlim(.8, 37)
    ax.xaxis.set_major_locator(FixedLocator([1,3,10,30]))
    ax.xaxis.set_major_formatter(FixedFormatter(['1','3','10','30']))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel('Requested queries per model-condition')


def points(ax, budgets, cells, colour, marker, line, ratio=False):
    med = [float(np.median(c)) for c in cells]
    lo = [min(c) for c in cells]; hi = [max(c) for c in cells]
    ax.plot(budgets, med, color=colour, marker=marker, ls=line, ms=4, lw=1.1, zorder=3)
    ax.errorbar(budgets, med, yerr=[np.array(med)-lo,np.array(hi)-med], fmt='none',
                ecolor=colour, elinewidth=.65, capsize=2, capthick=.65,zorder=2)


def render_new(payload):
    rows=payload['rows']; budgets=sorted({r['budget'] for r in rows}); blocks=sorted({r['block'] for r in rows})
    if budgets != [1,3,10,30] or len(blocks) != 3:
        raise ValueError('Expected complete four-budget, three-block completed experiment')
    by={(r['budget'],r['block'],r['strategy']):r for r in rows}
    if len(by) != 48 or len(rows) != 48:
        raise ValueError('Completed trial matrix is incomplete or duplicated')
    for row in rows:
        if row['first_use_s'] <= 0 or row['construction_s'] < 0 or row['construction_s'] > row['first_use_s']:
            raise ValueError('Invalid first-use/construction boundary')
    L=S.Layout(142)
    handles=[Line2D([],[],color=COLOUR[a],marker=MARKER[a],ls=LINE[a],ms=4,lw=1.1) for a in ARMS]
    L.legend(handles,[NAME[a] for a in ARMS],ncol=2, top_mm=1.5)
    a=L.axes(18,20,148,48)
    L.panel(a,'A','Time to complete the workload',1.5)
    for arm in ARMS:
        cells=[[by[q,b,arm]['first_use_s'] for b in blocks] for q in budgets]
        points(a,budgets,cells,COLOUR[arm],MARKER[arm],LINE[arm])
    a.set_ylabel('First-use time (s)')
    a.set_ylim(0,max(r['first_use_s'] for r in rows)*1.08)
    x_axis(a); S.clean(a)
    b=L.axes(18,94,62,32)
    L.panel(b,'B','Best COBRApy / STRATA',1.5,column=0)
    best_cobra={q:min(['cobra_cache','cobra_union'],key=lambda arm:np.median([by[q,k,arm]['first_use_s'] for k in blocks])) for q in budgets}
    ratios=[[by[q,k,best_cobra[q]]['first_use_s']/by[q,k,'strata_cache']['first_use_s'] for k in blocks] for q in budgets]
    ratio_of_medians={q:float(np.median([by[q,k,best_cobra[q]]['first_use_s'] for k in blocks])/np.median([by[q,k,'strata_cache']['first_use_s'] for k in blocks])) for q in budgets}
    points(b,budgets,ratios,S.PYTHON,'o','-')
    b.axhline(1,color=S.MUTED,ls='--',lw=.7,zorder=1)
    b.set_ylabel('Time ratio')
    allratio=[v for c in ratios for v in c]
    b.set_ylim(min(.9,min(allratio)*.93),max(1.15,max(allratio)*1.08))
    x_axis(b); b.set_xlabel('Requested queries'); S.clean(b)
    c=L.axes(111,94,55,32)
    L.panel(c,'C','Construction share of first use',87,column=1)
    fractions={}
    for arm in ARMS[:3]:
        cells=[[100*by[q,k,arm]['construction_s']/by[q,k,arm]['first_use_s'] for k in blocks] for q in budgets]
        fractions[arm]=cells
        points(c,budgets,cells,COLOUR[arm],MARKER[arm],LINE[arm])
    c.set_ylim(0,max(v for cells in fractions.values() for cell in cells for v in cell)*1.12)
    c.set_ylabel('Construction / first use (%)')
    x_axis(c); c.set_xlabel('Requested queries'); S.clean(c)
    qa=S.audit(L)
    if not qa['passed']:
        raise ValueError('New Figure 3 artwork QA failed: '+json.dumps(qa,indent=2))
    formats={}
    for ext in ('pdf','png','svg'):
        path=OUT/f'fig3_query_budget.{ext}'
        metadata={'Creator':'STRATA query-budget figure producer','CreationDate':None,'ModDate':None} if ext=='pdf' else ({'Creator':'STRATA query-budget figure producer','Date':None} if ext=='svg' else {'Software':'STRATA query-budget figure producer'})
        L.fig.savefig(path,dpi=600 if ext=='png' else None,bbox_inches=None,metadata=metadata)
        formats[ext]={'path':recorded_name(str(path.relative_to(ROOT))),'sha256':sha(path)}
    plt.close(L.fig)
    return {'latex_labels':['fig:query_budget'],'panels':['A: query-budget first use','B: fastest COBRApy relative to STRATA','C: construction share'],
            'caption_facts':{'technical_blocks':len(blocks),'requested_queries_per_model_condition':budgets,
                'A':'Worker wall time includes startup, input verification, build, queries, full-flux checks and output; native curve sums separately measured preparation and query jobs and is not one contiguous enclosing timer.',
                'B':'For each budget select one COBRApy arm by its median first-use time, then plot the three raw within-block ratios for that fixed comparator; no interpolation or crossover beyond measured budgets.',
                'C':'Measured framework-specific construction divided by measured full first-use time; three cache/union strategies only.',
                'statistics':'points/lines: medians; intervals: observed min–max; lines connect measured budgets, not predictions'},
            'plotted_data':{'rows':rows,'selected_cobra_arm':best_cobra,'ratio_of_medians':ratio_of_medians,'paired_best_cobra_ratios':ratios,'construction_percent':fractions},
            'qa':qa,'formats':formats,'pdf':formats['pdf']['path'],'output_sha256':formats['pdf']['sha256']}


def redraw_architecture(previous):
    """Change explanatory labels while retaining the frozen diagram geometry."""
    import ast
    import textwrap
    original=ROOT/'scripts/strata/figures/_lib/benchmark_figures.py'
    tree=ast.parse(original.read_text())
    function=next(node for node in tree.body if isinstance(node,ast.FunctionDef) and node.name=='fig1_architecture')
    before_numbers=[node.value for node in ast.walk(function) if isinstance(node,ast.Constant) and isinstance(node.value,(int,float))]
    labels={
        'Biological specification':'Metabolic model',
        'Abstract problem':'Mathematical formulation',
        'Native execution':'Solver model',
        'Named variables and rows\nObjective and sense\nInspectable, serializable':'Variables and constraints\nObjective function\nInspect, compare and save',
        'Gurobi model emitted once\nSolver parameter profile\nSolve, retrieve, check':'Construct Gurobi model once\nSolver settings\nSolve, retrieve, check',
        'emit':'build','Declaration':'Formulation',
        'Worker ':'Process ',': own Gurobi,\nmin / max endpoints':': Gurobi model\nMin/max reaction fluxes',
        'Native\nproblem':'Solver\nmodel',
        'Independent endpoints':'Independent flux queries',
        'Two execution patterns':'Independent queries and repeated steps',
    }
    class LabelEdit(ast.NodeTransformer):
        def visit_Constant(self,node):
            if isinstance(node.value,str) and node.value in labels:
                return ast.copy_location(ast.Constant(labels[node.value]),node)
            return node
    edited=LabelEdit().visit(function)
    ast.fix_missing_locations(edited)
    after_numbers=[node.value for node in ast.walk(edited) if isinstance(node,ast.Constant) and isinstance(node.value,(int,float))]
    if before_numbers!=after_numbers:
        raise ValueError('Architecture geometry changed during label-only revision')
    entry={}
    def save_architecture(layout,stem,aliases,panels,caption_facts,data):
        qa=S.audit(layout)
        if not qa['passed']:raise ValueError('Reworded architecture QA failed: '+json.dumps(qa,indent=2))
        formats={}
        for ext in ('pdf','png','svg'):
            path=OUT/f'{stem}.{ext}'
            metadata={'Creator':'STRATA biological-terminology diagram derivative','CreationDate':None,'ModDate':None} if ext=='pdf' else ({'Creator':'STRATA biological-terminology diagram derivative','Date':None} if ext=='svg' else {'Software':'STRATA biological-terminology diagram derivative'})
            layout.fig.savefig(path,dpi=600 if ext=='png' else None,bbox_inches=None,metadata=metadata)
            formats[ext]={'path':recorded_name(str(path.relative_to(ROOT))),'sha256':sha(path)}
        plt.close(layout.fig)
        entry.update(copy.deepcopy(previous))
        entry.update({'formats':formats,'pdf':formats['pdf']['path'],'output_sha256':formats['pdf']['sha256'],'qa':qa,
          'caption_facts':{'A':'Metabolic model, mathematical formulation and solver model are distinct. The formulation holds named variables, constraints and objective and can be inspected, compared and saved before constructing the solver model.',
                           'B':'Independent flux queries can use separate processes with their own Gurobi models; repeated dependent steps can retain a solver model and update bounds.',
                           'numbers_printed':'none'},
          'editorial_origin':{'baseline_stem':'fig1_architecture','baseline_pdf_sha256':previous['output_sha256'],
                              'all_formats_byte_identical':False,'label_only_derivative':True,'geometry_numeric_constants_identical':True,
                              'original_renderer':recorded_name(str(original.relative_to(ROOT))),'original_renderer_sha256':sha(original),'label_substitutions':labels}})
    module=ast.Module(body=[edited],type_ignores=[])
    ast.fix_missing_locations(module)
    namespace={'S':S,'save':save_architecture}
    exec(compile(module,str(original),'exec'),namespace)
    namespace['fig1_architecture']()
    return entry


def main():
    old=json.loads(OLD.read_text()); payload=json.loads(PAYLOAD.read_text())
    if payload.get('status')!='passed_completed_measured_experiment':
        raise ValueError('The experiment payload must be complete and independently checked')
    for path,expected in old['input_sha256'].items():
        if frozen_policy.verified_sha256(ROOT/path,expected)!=expected:
            raise ValueError('Frozen numerical/style input differs: '+path)
    for path,expected in payload['source_sha256'].items():
        if frozen_policy.verified_sha256(ROOT/path,expected)!=expected:
            raise ValueError('Completed experiment input differs: '+path)
    OUT.mkdir(parents=True,exist_ok=True)
    figures={}; partition=[]
    remap={'fig3_cohort':'fig4_cohort','fig4_yeast_audit':'figS10_yeast_audit'}
    for stem,rec in old['figures'].items():
        new=remap.get(stem,stem); entry=copy.deepcopy(rec)
        for ext,info in entry['formats'].items():
            source=ROOT/info['path']; dest=OUT/f'{new}.{ext}'
            if sha(source)!=info['sha256']:
                raise ValueError('Frozen artwork differs: '+str(source))
            shutil.copyfile(source,dest); info['path']=recorded_name(str(dest.relative_to(ROOT)))
        entry['pdf']=entry['formats']['pdf']['path']
        entry['editorial_origin']={'baseline_stem':stem,'all_formats_byte_identical':True,'baseline_pdf_sha256':rec['output_sha256']}
        figures[new]=entry
        for i,panel in enumerate(rec['panels']):
            partition.append({'old_stem':stem,'new_stem':new,'old_panel_index':i,'new_panel_index':i,'panel':panel,'operation':'byte-identical copy'})
    cohort_facts=figures['fig4_cohort']['caption_facts']
    cohort_facts['A']=cohort_facts['A'].replace('wall time from job start to the last answer','elapsed time from job launch through the complete three-condition job, cleanup, final output and process exit')
    cohort_facts['C']='Second and third condition phases WITHIN the same three-condition job; these values are already included in panel A. '+cohort_facts['C']
    cohort_facts['editorial_clarifications']='Panel B uses medians for construction, setup, switching and solving; the remainder is panel-A median minus their sum. The derived remainder is not itself a measured component median and can include checks, solution retrieval and process overheads.'
    figures['fig1_architecture']=redraw_architecture(old['figures']['fig1_architecture'])
    for item in partition:
        if item['old_stem']=='fig1_architecture':item['operation']='label-only derivative; identical geometry and panel content'
    figures['fig3_query_budget']=render_new(payload)
    figures={stem:figures[stem] for stem in MAIN+SUPP}
    manifest={'schema_version':3,'producer':recorded_name(str(Path(__file__).relative_to(ROOT))),
        'command':'python scripts/strata/figures/_lib/architecture_figure.py','new_solver_calls_by_figure_producer':0,
        'style':old['style'],'input_sha256':{**old['input_sha256'],**payload['source_sha256'],recorded_name(str(PAYLOAD.relative_to(ROOT))):sha(PAYLOAD)},
        'figures':figures,'tables_data':copy.deepcopy(old['tables_data']),
        'editorial_partition':{'main_stems':MAIN,'supplementary_stems':SUPP,'main_artworks':4,'supplementary_artworks':10,
            'main_panels':sum(len(figures[s]['panels']) for s in MAIN),'supplementary_panels':sum(len(figures[s]['panels']) for s in SUPP),
            'total_artworks':len(figures),'total_panels':sum(len(r['panels']) for r in figures.values()),
            'old_to_new_panels':partition,'all_37_old_panels_preserved':len(partition)==37,'new_panels':3},
        'preservation':{'baseline_manifest':recorded_name(str(OLD.relative_to(ROOT))),'baseline_sha256':sha(OLD),
            'historical_numerical_data_unchanged':True,'copied_artworks_byte_identical':12,'architecture_label_only_derivative':True,'source_template_not_changed':True},
        'new_experiment':{'payload_path':recorded_name(str(PAYLOAD.relative_to(ROOT))),'payload_sha256':sha(PAYLOAD),'trials':48,'technical_blocks':3}}
    MANIFEST.write_text(json.dumps(manifest,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'manifest':recorded_name(str(MANIFEST.relative_to(ROOT))),'artworks':len(figures),'panels':manifest['editorial_partition']['total_panels']},indent=2))

if __name__=='__main__':
    main()
