#!/usr/bin/env python3
"""Render the five thesis results figures from retained measurements only.

No solver, model loader, benchmark runner or original renderer is imported.
Original artwork and measurements are preserved. Every selected input is hashed
and every plotted summary is saved in the adjacent results_manifest.json.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import statistics as st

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

RAW = ROOT / 'results/strata/benchmark/publication_panel'
OUT = ROOT / 'figures/strata/thesis_refresh_v1'
os.environ.setdefault('MPLCONFIGDIR', '/tmp/strata_thesis_refresh_mpl')
os.environ.setdefault('SOURCE_DATE_EPOCH', '0')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

CASES = ['PUB_EC', 'PUB_SC', 'PUB_HS']
LABELS = ['iJO1366\nETFL', 'Yeast8.3.4\nyETFL curated', 'Recon3D\nredHUMAN']
SHORT = ['E. coli', 'Yeast', 'Human']
COLORS = {'cobra': '#D69E00', 'pytfa': '#D69E00', 'strata': '#0072B2',
          'native': '#0072B2', 'optlang': '#D69E00'}
CASE_COLORS = ['#0072B2', '#009E73', '#CC79A7']
HASHES = {}
FIGURES = {}
CURRENT = None


def read(path):
    path = Path(path)
    HASHES[recorded_name(str(path.relative_to(ROOT)))] = hashlib.sha256(path.read_bytes()).hexdigest()
    data = json.loads(path.read_text())
    return data


def load(folder):
    rows = []
    for path in sorted((RAW / folder).glob('*.json')):
        data = read(path)
        data['_file'] = recorded_name(str(path.relative_to(ROOT)))
        rows.append(data)
    return rows


def pick(rows, n, **selector):
    selected = [row for row in rows if all(row.get(key) == value for key, value in selector.items())]
    if len(selected) != n or any(row.get('error') for row in selected):
        raise ValueError(f'Incomplete/error-bearing selection: {selector}: expected {n}, found {len(selected)}')
    return selected


def cell(name, rows, values, statistic='median', extra=None):
    values = list(map(float, values))
    if not all(np.isfinite(values)):
        raise ValueError(f'Nonfinite plotted values: {name}')
    d = {'n': len(values), 'mean': st.mean(values), 'median': st.median(values),
         'min': min(values), 'max': max(values), 'plotted_statistic': statistic,
         'plotted_value': st.mean(values) if statistic == 'mean' else st.median(values),
         'sources': [row['_file'] for row in rows]}
    if extra:
        d.update(extra)
    FIGURES[CURRENT]['cells'][name] = d
    return d


def begin(name, caption, scope):
    global CURRENT
    CURRENT = name
    FIGURES[name] = {'caption': caption, 'scope': scope, 'cells': {}}


def finish(fig, footer, rect=(0, .12, 1, .98)):
    fig.text(.015, .015, footer, fontsize=8, va='bottom')
    fig.tight_layout(rect=rect, h_pad=2, w_pad=1.8)
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ('pdf', 'png'):
        metadata = {'Creator': 'STRATA retained-results thesis renderer'}
        if ext == 'pdf':
            metadata.update({'CreationDate': None, 'ModDate': None})
        path = OUT / f'{CURRENT}.{ext}'
        fig.savefig(path, dpi=200, metadata=metadata)
    plt.close(fig)


def axes_style(ax, letter, title, ylabel=None):
    ax.set_title(f'{letter}  {title}', loc='left', fontweight='bold', fontsize=10)
    if ylabel:
        ax.set_ylabel(ylabel)
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='y', alpha=.18, zorder=0)
    ax.set_axisbelow(True)


def bar(ax, x, summary, color, width=.33, label=None, alpha=1, annotate=True, hatch=None, digits=None):
    value = summary['plotted_value']
    ax.bar(x, value, width, color=color, alpha=alpha, edgecolor='#333333', linewidth=.4,
           label=label, hatch=hatch, zorder=2)
    ax.errorbar(x, value, yerr=[[value-summary['min']], [summary['max']-value]],
                fmt='none', color='#222222', linewidth=.7, capsize=2, zorder=3)
    if annotate:
        label = (f'{value:.{digits}g}' if digits else
                 f'{value:.3g}' if value < 1 else f'{value:.2f}' if value < 10 else f'{value:.1f}')
        ax.annotate(label, (x, summary['max']), xytext=(0, 3), textcoords='offset points',
                    ha='center', va='bottom', fontsize=7.5)


def first_answer():
    begin('first_checked_answer',
          'First LP answer and independently prepared thermodynamic pipelines. LP stacks are arithmetic means of recorded phases plus the unclassified residual, so their heights equal the mean complete process timer (five repeats). Thermodynamic stacks are means of the recorded construction and solve phase sums, not a complete process timer. They are diagnostic: source packages are shared but Gibbs coverage differs, and the yeast objectives disagree.',
          'LP own-framework workflow comparison; full TFA timings do not establish a framework speedup.')
    rows = load('raw_ladder')
    fig, axs = plt.subplots(1, 2, figsize=(7.5, 3.9))
    phase_names = ['Startup', 'Construction', 'Solve', 'Extract/check', 'Unclassified']
    phase_colors = ['#AAAAAA', '#009E73', '#0072B2', '#D55E00', '#DDDDDD']
    for i, case in enumerate(CASES):
        for j, arm in enumerate(['cobra', 'strata_compact']):
            selected = pick(rows, 5, arm=arm, case=case)
            series = []
            for row in selected:
                p = row['phases']
                construction = p['load_formulate_translate_combined'] if arm == 'cobra' else sum(p.get(k, 0) for k in ['load', 'prepare', 'formulate', 'translate'])
                vals = [p['startup'], construction, p['solve'], p['extract_check'], row['unclassified_residue_s']]
                if abs(sum(vals) - row['total_process_s']) > 1e-8:
                    raise ValueError('LP phase sum does not close to recorded process total')
                series.append(vals)
            result = cell(f'LP/{case}/{arm}', selected, [d['total_process_s'] for d in selected], 'mean')
            x, bottom = i + (j-.5)*.38, 0
            phases = np.mean(series, axis=0)
            result['mean_phases'] = dict(zip(phase_names, phases.tolist()))
            for k, height in enumerate(phases):
                axs[0].bar(x, height, .34, bottom=bottom, color=phase_colors[k], edgecolor='white', linewidth=.2)
                bottom += height
            axs[0].annotate(f'{bottom:.2f}', (x, bottom), xytext=(0, 4), textcoords='offset points', ha='center', fontsize=8)
    axes_style(axs[0], 'a', 'LP: complete process boundary', 'Mean process time (s)')
    axs[0].set_xticks(range(3), LABELS)
    axs[0].set_ylim(0, 7.1)
    axs[0].text(.02, .98, 'Pair: COBRApy | STRATA compact', transform=axs[0].transAxes, fontsize=8, va='top')
    configs = [('matched', 'source_etfl_alberty_matched'), ('sc', 'source_yetfl'), ('hs', 'source_recon3')]
    tfa_notes = []
    for i, (prefix, reference) in enumerate(configs):
        details = []
        for j, fw in enumerate(['pytfa', 'strata']):
            selected = []
            for path in sorted((RAW / 'tfa/reps').glob(f'{prefix}_{fw}_r*.json')):
                data = read(path)
                row = data if fw == 'pytfa' else data['arms'][reference]
                if not row['evidence']['accepted_optimal']:
                    raise ValueError('Unqualified historical TFA record')
                selected.append(dict(row, _file=recorded_name(str(path.relative_to(ROOT)))))
            if len(selected) != 5:
                raise ValueError('Expected five TFA phase records')
            constructs = [sum(float(v) for v in d['phases'].values() if isinstance(v, (int, float))) for d in selected]
            solves = [d['solve_s'] for d in selected]
            result = cell(f'TFA/{CASES[i]}/{fw}', selected, [a+b for a,b in zip(constructs, solves)], 'mean',
                          {'gibbs_rows': selected[0]['structure']['gibbs_rows'], 'objectives': [d['evidence']['objective'] for d in selected]})
            x = i + (j-.5)*.38
            axs[1].bar(x, st.mean(constructs), .34, color=phase_colors[1])
            axs[1].bar(x, st.mean(solves), .34, bottom=st.mean(constructs), color=phase_colors[2])
            axs[1].annotate(f"{result['mean']:.1f}", (x, result['mean']), xytext=(0, 4), textcoords='offset points', ha='center', fontsize=8)
            details.append(result['gibbs_rows'])
        tfa_notes.append(f'{SHORT[i]} {details[0]}/{details[1]}')
    axes_style(axs[1], 'b', 'Full TFA: unmatched pipelines', 'Mean construction + solve sum (s)')
    axs[1].set_xticks(range(3), LABELS)
    axs[1].set_ylim(0, 270)
    axs[1].text(.02, .98, 'Pair: pyTFA | STRATA\nUnequal Gibbs sets; no speedup claim', transform=axs[1].transAxes, fontsize=8, va='top')
    fig.legend([Patch(facecolor=c) for c in phase_colors], phase_names, loc='lower center', bbox_to_anchor=(.5,.15), ncol=5, fontsize=7.5, frameon=False)
    finish(fig, 'Gibbs rows (pyTFA/STRATA): ' + '; '.join(tfa_notes) + '.\nYeast TFA optimum: pyTFA 0; STRATA 0.0991. Thermodynamic bars are recorded phase sums only.', rect=(0,.27,1,.98))


def next_answer():
    begin('next_checked_answer',
          'One bound change or objective replacement after an independently solved base LP. Bars show median complete operation time, including change or reconstruction, reoptimization and the recorded check, with min/max across five repeats. Each framework is shown with its in-place and rebuilding route. The missing human bound operation was absent under the prespecified source rule. Ratios in the manifest compare complete rebuild and reuse operations, not setter calls alone.',
          'Routine updates are feasible without topology changes in both frameworks; no universal reuse or STRATA speedup is implied.')
    rows = load('raw_fig2')
    fig, axs = plt.subplots(1, 2, figsize=(7.5, 3.6))
    for axis, kind, letter, title in zip(axs, ['bound', 'objective'], ['a', 'b'], ['One bound change', 'One objective change']):
        for i, case in enumerate(CASES):
            if kind == 'bound' and case == 'PUB_HS':
                axis.text(i, .055, 'Not available\nfor this source', ha='center', fontsize=8)
                continue
            for j, (arm, route) in enumerate([('cobra','persistent'),('cobra','rebuild'),('strata_compact','persistent'),('strata_compact','rebuild')]):
                selected = pick(rows, 5, case=case, arm=arm, op=f'{kind}_{route}')
                if not all(d['evidence']['accepted_optimal'] for d in selected):
                    raise ValueError('Next-answer evidence gate failed')
                result = cell(f'{kind}/{case}/{arm}/{route}', selected, [d['operation_s'] for d in selected])
                color = COLORS['cobra' if arm == 'cobra' else 'strata']
                bar(axis, i+(j-1.5)*.19, result, color, width=.17, alpha=1 if route=='persistent' else .42, digits=2)
            for arm in ['cobra', 'strata_compact']:
                a = FIGURES[CURRENT]['cells'][f'{kind}/{case}/{arm}/persistent']['median']
                b = FIGURES[CURRENT]['cells'][f'{kind}/{case}/{arm}/rebuild']['median']
                FIGURES[CURRENT]['cells'][f'{kind}/{case}/{arm}/persistent']['complete_operation_rebuild_over_reuse'] = b/a
        axes_style(axis, letter, title, 'Median operation time (s)')
        axis.set_yscale('log'); axis.set_ylim(.012, 12)
        axis.set_xticks(range(3), LABELS)
    fig.legend([Patch(facecolor=COLORS['cobra']),Patch(facecolor=COLORS['strata']),Patch(facecolor='#555555'),Patch(facecolor='#555555',alpha=.42)],
               ['COBRApy','STRATA compact','In place','Rebuild'], loc='lower center', bbox_to_anchor=(.5,.105), ncol=4, frameon=False, fontsize=8)
    finish(fig, 'Five repeats per available operation; whiskers show the observed range. Both axes are logarithmic.\nReconstruction is the implemented route, not an assumption that these interventions require rebuilding.', rect=(0,.23,1,.98))


def variability():
    begin('variability',
          'Serial endpoint workflows and an earlier native replay experiment. (a) Median full LP flux variability times, three repeats, all reaction extrema, reduction disabled. (b) Median directionality-only MILP flux variability over 100 reactions (200 endpoints), two repeats per declared solver policy; no Gibbs constraints in either framework. (c) Earlier exported-formulation replay: means over three model cases with two repeats each, 400 native variable intervals per LP or 60 per MILP. Its whiskers span the heterogeneous model cases as well as repeats. The timed boundary is native reading/wrapping plus endpoint driving; source formulation precedes this timer. This replay is separate from the controlled architecture factorial.',
          'Panels a/b compare own-framework pipelines. Strict-policy yeast favors pyTFA; there is no universal integer-workflow speedup. Replay targets are native columns, not necessarily flux reactions.')
    rows = load('raw_variability')
    fig = plt.figure(figsize=(7.5, 6.1)); grid = fig.add_gridspec(2, 2)
    a, b, c = fig.add_subplot(grid[0,0]), fig.add_subplot(grid[0,1]), fig.add_subplot(grid[1,:])
    for i, case in enumerate(CASES):
        for j, fw in enumerate(['cobra','strata']):
            selected = pick(rows, 3, case=case, framework=fw, level='lp', variable='flux', workers=1, fva_preprocessing=False)
            result = cell(f'LP/{case}/{fw}', selected, [d['total_seconds'] for d in selected], extra={'native_endpoints':2*selected[0]['n_results']})
            bar(a, i+(j-.5)*.36, result, COLORS[fw], label=fw if i==0 else None)
        for j, (fw, pol) in enumerate([('pytfa','loose'),('strata','loose'),('pytfa','strict'),('strata','strict')]):
            selected = pick(rows, 2, case=case, framework=fw, level='milp_nothermo', variable='flux', workers=1, fva_preprocessing=False, policy=pol)
            result = cell(f'MILP_direction/{case}/{fw}/{pol}', selected, [d['total_seconds'] for d in selected])
            bar(b, i+(j-1.5)*.19, result, COLORS[fw], width=.17, hatch='///' if pol=='strict' else None, alpha=1 if pol=='strict' else .5)
    axes_style(a, 'a', 'LP: all reaction intervals', 'Median workflow time (s)')
    a.set_yscale('log'); a.set_ylim(6,600); a.set_xticks(range(3),LABELS)
    a.legend([Patch(facecolor=COLORS['cobra']),Patch(facecolor=COLORS['strata'])],['COBRApy','STRATA'],frameon=False,fontsize=8)
    axes_style(b, 'b', 'MILP: directionality only', 'Median workflow time (s)')
    b.set_ylim(0,690); b.set_xticks(range(3),LABELS)
    b.legend([Patch(facecolor=COLORS['pytfa'],alpha=.5),Patch(facecolor=COLORS['strata'],alpha=.5),Patch(facecolor='white',hatch='///',edgecolor='black')],['pyTFA','STRATA','Strict policy'],frameon=False,fontsize=7.5,loc='upper left')
    labels = []
    for i, (level, source, label) in enumerate([('lp','strata','LP\nsigned flux'),('milp','strata','Full MILP\nSTRATA formulation'),('milp','pytfa','Full MILP\npyTFA formulation')]):
        labels.append(label)
        for j, fw in enumerate(['optlang','native']):
            selected = pick(rows, 6, framework=fw, level=level, problem_source=source, variable='flux', workers=1, policy='strict')
            result = cell(f'replay/{level}/{source}/{fw}', selected, [d['build_seconds']+d['analysis_seconds'] for d in selected], 'mean',
                          {'cases':sorted(set(d['case'] for d in selected)), 'intervals_per_case':selected[0]['n_results']})
            bar(c, i+(j-.5)*.36, result, COLORS[fw], label=('optlang replay' if fw=='optlang' else 'Native replay') if i==0 else None, annotate=True)
    axes_style(c,'c','Export replay: mean over three model cases','Mean read/wrap + endpoint time (s)')
    c.set_xticks(range(3),labels);c.legend(frameon=False,fontsize=8);c.set_ylim(0,180)
    finish(fig,'Strict MILP: Presolve=0, MIPGap=10⁻⁶, IntFeasTol=10⁻⁹; loose: auto presolve, 10⁻⁴, 10⁻⁵.\nFeasibility/optimality tolerances: strict/LP 10⁻⁷, loose 10⁻⁶. Whiskers show observed ranges.',rect=(0,.13,1,.98))


def parallel():
    begin('parallel_variability',
          'Worker scaling from one consistent campaign: two repeats at each of 1, 2, 4, 8 and 16 workers. (a) Median full LP variability workflows with preprocessing disabled, COBRApy dashed and STRATA solid. (b) STRATA thermodynamic MILP speedup relative to its own one-worker median, with strict policy fixed; this is not a cross-framework thermodynamic speedup. (c) E. coli STRATA LP preprocessing on/off: fewer numerical endpoints can lose their serial advantage as worker count increases. Each ratio uses its own model, formulation, preprocessing state and solver policy.',
          'All worker curves explicitly select policy=strict; LP backend settings are the matched declared LP profile. No mixture of loose and strict MILP baselines.')
    rows = load('raw_parallel'); workers=[1,2,4,8,16]
    fig, axs=plt.subplots(1,3,figsize=(7.5,3.7))
    for i,case in enumerate(CASES):
        for fw in ['cobra','strata']:
            values=[]
            for w in workers:
                selected=pick(rows,2,case=case,framework=fw,level='lp',variable='flux',workers=w,policy='strict',fva_preprocessing=False)
                result=cell(f'LP/{case}/{fw}/w{w}',selected,[d['total_seconds'] for d in selected]);values.append(result['median'])
            axs[0].plot(workers,values,color=CASE_COLORS[i],ls='--' if fw=='cobra' else '-',marker='o' if fw=='strata' else 's',markersize=3,lw=1.3)
        times=[]
        for w in workers:
            selected=pick(rows,2,case=case,framework='strata',level='milp',variable='flux',workers=w,policy='strict',fva_preprocessing=False)
            result=cell(f'TFA/{case}/w{w}',selected,[d['total_seconds'] for d in selected]);times.append(result['median'])
        speeds=[times[0]/value for value in times]
        FIGURES[CURRENT]['cells'][f'TFA/{case}/w16']['speedup_over_own_w1']=speeds[-1]
        axs[1].plot(workers,speeds,color=CASE_COLORS[i],marker='o',markersize=3,label=SHORT[i])
    for enabled in [False,True]:
        values=[]
        for w in workers:
            selected=pick(rows,2,case='PUB_EC',framework='strata',level='lp',variable='flux',workers=w,policy='strict',fva_preprocessing=enabled)
            result=cell(f'LP_preprocessing/{enabled}/w{w}',selected,[d['total_seconds'] for d in selected],extra={'native_endpoint_calls':[d.get('solver_calls') for d in selected]});values.append(result['median'])
        axs[2].plot(workers,values,color='#0072B2' if enabled else '#444444',ls='--' if enabled else '-',marker='o',markersize=3,label='Reduction on' if enabled else 'Reduction off')
    for ax in axs:
        ax.set_xscale('log',base=2);ax.set_xticks(workers,[str(w) for w in workers]);ax.set_xlabel('Workers')
    axes_style(axs[0],'a','LP: complete workflows','Median time (s)');axs[0].set_yscale('log')
    axs[0].legend([Line2D([],[],color=color) for color in CASE_COLORS]+[Line2D([],[],color='black',ls='--'),Line2D([],[],color='black')],SHORT+['COBRApy','STRATA'],frameon=False,fontsize=7)
    axes_style(axs[1],'b','TFA: STRATA scaling','Speedup over one worker')
    axs[1].plot(workers,workers,':',color='#999999',label='Ideal');axs[1].set_ylim(0,17);axs[1].legend(frameon=False,fontsize=7)
    axes_style(axs[2],'c','LP reduction: E. coli','Median time (s)');axs[2].legend(frameon=False,fontsize=7)
    finish(fig,'Every curve uses one fixed case, policy and preprocessing state. The full TFA curves compare STRATA with itself.\nLP uses all reaction intervals; TFA uses the declared sampled targets. Median of two repeats per point.',rect=(0,.21,1,.98))


def sequential():
    begin('sequential_solving',
          'Dependent optimization steps and problem reuse. (a) STRATA rebuilding versus persistence for the same dynamic LP, directionality-only MILP and full TFA workflow; medians and observed ranges from three repeats. The ordinate is the recorded construction plus summed timed step windows, not a whole-process wall timer. (b,c) First recorded LP biomass trajectories show COBRApy and persistent STRATA on both cases; quantitative trajectory checks over all recorded repetitions are in the manifest. Cross-framework timings are not compared: COBRApy materializes a full Solution, STRATA times native optimization before selected reads, and the COBRApy LP policy lacks matching readback. Thermodynamic trajectories across frameworks disagree.',
          'Within-STRATA reuse demonstration only; the interventions do not require rebuilding. Reuse is also available in COBRApy. Thermodynamic timings cannot establish cross-framework gains.')
    rows=load('raw_dynamic')
    fig=plt.figure(figsize=(7.5,5.7));grid=fig.add_gridspec(2,2,height_ratios=[1.35,1])
    a=fig.add_subplot(grid[0,:]);bottom=[fig.add_subplot(grid[1,i]) for i in range(2)]
    pairs=[('LP','strata_rebuild','strata_persistent'),('Direction MILP','strata_nothermo_rebuild','strata_nothermo'),('Full TFA','strata_thermo_rebuild','strata_thermo')]
    labels=[];checks=[]
    for i,case in enumerate(CASES[:2]):
        for k,(label,rebuild,persistent) in enumerate(pairs):
            x=i*3+k;labels.append(SHORT[i]+'\n'+label)
            selections=[]
            for j,arm in enumerate([rebuild,persistent]):
                selected=pick(rows,3,case=case,arm=arm);selections.append(selected)
                result=cell(f'{case}/{arm}',selected,[d['total_seconds'] for d in selected])
                bar(a,x+(j-.5)*.34,result,'#888888' if j==0 else '#0072B2',width=.30,label='Rebuild each step' if x==0 and j==0 else 'Keep native problem' if x==0 else None)
            ratio=FIGURES[CURRENT]['cells'][f'{case}/{rebuild}']['median']/FIGURES[CURRENT]['cells'][f'{case}/{persistent}']['median']
            FIGURES[CURRENT]['cells'][f'{case}/{persistent}']['rebuild_over_persistent_total']=ratio
            deltas=[]
            for left in selections[0]:
                for right in selections[1]:
                    u,v=np.asarray(left['trajectory']),np.asarray(right['trajectory'])
                    if u.shape!=v.shape:raise ValueError('Within-STRATA trajectory lengths differ')
                    deltas.append(np.max(np.abs(u-v),axis=0))
            checks.append({'case':case,'level':label,'arms':[rebuild,persistent],
                           'maximum_absolute_trajectory_difference_t_X_S_mu':np.max(deltas,axis=0).tolist()})
        for fw,arm,ls in [('cobra','cobra','--'),('strata','strata_persistent','-')]:
            selected=pick(rows,3,case=case,arm=arm);trajectory=np.asarray(selected[0]['trajectory'])
            bottom[i].plot(trajectory[:,0],trajectory[:,1],ls,color=COLORS[fw],label='COBRApy' if fw=='cobra' else 'STRATA persistent',lw=1.4)
        cobra=pick(rows,3,case=case,arm='cobra');strata=pick(rows,3,case=case,arm='strata_persistent')
        differences=[np.max(np.abs(np.asarray(l['trajectory'])-np.asarray(r['trajectory'])),axis=0) for l in cobra for r in strata]
        checks.append({'case':case,'level':'LP','arms':['cobra','strata_persistent'],
                       'maximum_absolute_trajectory_difference_t_X_S_mu':np.max(differences,axis=0).tolist()})
        axes_style(bottom[i],chr(ord('b')+i),SHORT[i]+': LP trajectory','Biomass (gDW L⁻¹)')
        bottom[i].set_xlabel('Time (h)');bottom[i].legend(frameon=False,fontsize=8)
    FIGURES[CURRENT]['trajectory_checks']=checks
    axes_style(a,'a','STRATA: rebuilding versus persistence','Median recorded time (s)')
    a.set_yscale('log');a.set_ylim(.5,18000);a.set_xticks(range(6),labels);a.legend(frameon=False,fontsize=8,loc='upper left')
    finish(fig,'Reuse preserves the formulation; these updates can also be made in place in COBRApy.\nCross-framework timing claims are withheld: output/timer contracts and LP policy verification differ.',rect=(0,.13,1,.98))


def main():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,
                         'xtick.labelsize':8,'ytick.labelsize':8,'svg.hashsalt':'strata_thesis_results'})
    registry=read(ROOT/'configs/strata/benchmark/publication_panel/publication_panel_registry.json')
    if next(row for row in registry if row['case_id']=='PUB_SC')['display']!='Yeast8.3.4 (yETFL curated)':
        raise ValueError('Review the yeast source label before rendering changed inputs')
    for function in [first_answer,next_answer,variability,parallel,sequential]:
        function()
    manifest={'schema_version':1,'producer':recorded_name(str(Path(__file__).relative_to(ROOT))),
              'producer_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'new_optimizations':0,'original_artifacts_modified':False,
              'source_sha256':dict(sorted(HASHES.items())),
              'figures':FIGURES,
              'output_sha256':{recorded_name(str(p.relative_to(ROOT))):hashlib.sha256(p.read_bytes()).hexdigest()
                               for name in sorted(FIGURES) for ext in ('pdf','png')
                               for p in [OUT / f'{name}.{ext}']}}
    (OUT/'results_manifest.json').write_text(json.dumps(manifest,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'figures':list(FIGURES),'hashed_sources':len(HASHES),'manifest':recorded_name(str((OUT/'results_manifest.json').relative_to(ROOT)))}))


if __name__=='__main__':
    main()
