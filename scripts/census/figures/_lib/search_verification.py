"""Matched rational union comparison, transfer and model-policy qualification.

Panels (figures and letters come from the manifest):

  comparison  closures_vs_budget  core FBA targets closed vs discovery budget, by method and
                                  qualification encoding (uncapped rerun + archived point)
              c34_proof_time  Ethos time for the one C = 34 residual, two encodings
              transfer        broader ATP pools and the lysine task (all open, log scale)
              matched_cost    archived 30 s campaign: discovery + qualification wall time
  robustness  robust_bounds   GLCDpp-unavailable C = 15 union in every layer x floor
              ed_membership   EDD/EDA at C = 15/16, loopless and TFA, both floors
              conditioned     fixed FBA flux vectors extended into loopless/TFA variables
              accounting      solver calls, proof checks and pre-API attempts

Colours follow ``_lib.kit.CENSUS_COLORS``: black = CENSUS expansion,
reddish purple = brave reasoning, blue/green/vermillion = FBA/loopless/TFA,
sky blue/orange = GLCDpp available/unavailable; yellow = unresolved only.
"""
from matplotlib.lines import Line2D
import matplotlib.patches as mpatches
from matplotlib.ticker import FuncFormatter, NullFormatter

from _lib.kit import (CENSUS_COLORS, CENSUS_STATES, INK, OUTLINE, PT,
                         QUALIFICATION_GREY, UNRESOLVED_FILL, draw_bound,
                         evidence, load_json, matches_pin, rel, state_cell, style_axes)

CAMPAIGN = evidence('validation_campaign', 'summary.json')
REPORT = evidence('validation_summary', 'summary.json')
EXACT = evidence('exact_summary', 'summary.json')
FOLLOWUP = evidence('soundness_followup', 'summary.json')
#: the twelve core-FBA C = 34 rerun records: they carry the per-run Ethos times
C34_RUNS = sorted(evidence('soundness_followup', 'C_brave_vs_expansion',
                           'targets').glob('core_fba_C34_*.json.gz'))
#: 2026-10-08: the GLCDpp-unavailable C = 16 union of the exact parent family is
#: closed (one qualified residual refutation).  Its outer set transfers to the
#: loopless/TFA/higher-floor children only through the checked projection, so
#: the parent family itself is a source: its digest must be the projection's.
GLCD = evidence('glcd_minimum', 'summary.json')
GLCD_PROTOCOL = evidence('glcd_minimum', 'protocol.json')
PARENT_FAMILY = evidence('exact_biology_reduced', 'frozen', 'glcd_unavailable.json.gz')
#: 2026-10-08: C = 10 ATP unions on the broader pools (exact on 1,201 candidates;
#: numerical only on the full 2,373)
GENOME = evidence('genome_closure', 'summary.json')
SOURCES = [CAMPAIGN, REPORT, EXACT, FOLLOWUP, *C34_RUNS, GLCD, GLCD_PROTOCOL, PARENT_FAMILY,
           GENOME]

METHOD = {'census_expansion': ('CENSUS', CENSUS_COLORS['census_expansion']),
          'clingo_lpx_brave': ('reference search', CENSUS_COLORS['brave_reasoning'])}
LAYER = {'fba': ('FBA', CENSUS_COLORS['fba']),
         'loopless': ('loopless', CENSUS_COLORS['loopless']),
         'tfa': ('TFA, δ = 0', CENSUS_COLORS['tfa'])}
GREY_TEXT = '#4D4D4D'


def load():
    import gzip
    import json

    a, b, e = load_json(CAMPAIGN), load_json(REPORT), load_json(EXACT)
    assert a['qualification_passed'] and b['qualification_passed']
    assert e['qualification_passed']
    f = load_json(FOLLOWUP)
    assert f['incident'] is False
    assert len(C34_RUNS) == 12, C34_RUNS
    c34 = [json.loads(gzip.open(path).read()) for path in C34_RUNS]
    return {'campaign': a, 'report': b, 'exact': e, 'followup': f, 'c34': c34,
            'glcd_c16_outer': _closed_parent_c16(b), 'genome': load_json(GENOME)}


def _closed_parent_c16(report):
    """The closed C = 16 parent union, only if the projection's parent is that family."""
    import gzip
    import hashlib
    import json

    plan = load_json(GLCD_PROTOCOL)['plan']
    raw = PARENT_FAMILY.read_bytes()
    assert matches_pin(PARENT_FAMILY, plan['frozen_family_sha256'])  # or its published copy
    from _lib.kit import recorded_rel
    assert plan['frozen_family'] == recorded_rel(PARENT_FAMILY)
    parent = json.loads(gzip.decompress(raw))
    # census_rational_smt.digest: sha256 of the canonical JSON
    digest = hashlib.sha256(json.dumps(parent['untightened_data'], sort_keys=True,
                                       separators=(',', ':')).encode()).hexdigest()
    for child in ('atp_glcd_unavailable', 'atp_glcd_unavailable_loopless',
                  'atp_glcd_unavailable_tfa'):
        proj = report['family_projections'][child]
        assert proj['valid'] and proj['parent_family_sha256'] == digest, child
    u = load_json(GLCD)['union_C16']
    assert u['union_closed'] and u['a_minus'] == u['a_plus'] and u['absolute_ceiling'] == 16
    assert u['queries'][0]['qualified_negative'] and plan['epsilon'] == 1e-7
    return frozenset(u['a_plus'])


def source(ctx, label, x, y, measure, report=REPORT, **extra):
    ctx.src.src(ctx.panel, label, x, y, measure, rel(report), **extra)


def floor_tex(eps):
    return {1e-7: r'$10^{-7}$', 1e-6: r'$10^{-6}$'}[eps]


# ---------------------------------------------------------------------------
# the comparison figure
# ---------------------------------------------------------------------------
#: qualification settings of the uncapped rerun, in the order of the legend
_ENCODINGS = [
    ('closed_bool60', 'logical count', 's', '-'),
    ('closed_q60', 'sum of activities (A)', 'o', (0, (4, 2))),
    ('closed_q20', 'sum of activities (B)', '^', (0, (1, 1.6))),
]
_RERUN_METHODS = {'census_expansion_uncapped': 'census_expansion',
                  'clingo_lpx_brave': 'clingo_lpx_brave'}


def closures_vs_budget(ax, ctx):
    ctx.title = ('Complete reaction sets')
    rows = [r for r in ctx.data['followup']['C'] if r['method'] in _RERUN_METHODS]
    budgets = sorted({r['budget'] for r in rows if r['context'] == 'core_fba'})
    assert all(r['closed_bool60'] == r['closed_bool300'] for r in rows)
    tfa_closed = sum(r[k] for r in rows if r['context'] == 'core_tfa'
                     for k, *_ in _ENCODINGS)
    assert tfa_closed == 0
    n_fba = len({(r['C'], r['seed']) for r in rows if r['context'] == 'core_fba'})
    ratio = 1.07
    for field, label, marker, ls in _ENCODINGS:
        line = []
        for budget in budgets:
            per_method = {}
            for m_raw, m in _RERUN_METHODS.items():
                sel = [r for r in rows if r['context'] == 'core_fba'
                       and r['budget'] == budget and r['method'] == m_raw]
                assert len(sel) == n_fba, (field, budget, m_raw, len(sel))
                per_method[m] = sum(r[field] for r in sel)
                source(ctx, f'{m_raw}/B{budget:g}/{field}', budget, per_method[m],
                       'core_FBA_targets_closed', FOLLOWUP)
            for m, x in (('census_expansion', budget / ratio), ('clingo_lpx_brave', budget * ratio)):
                ax.plot(x, per_method[m], marker, ms=6.5, color=METHOD[m][1],
                        mec=INK, mew=0.5, zorder=4)
            line.append(sum(per_method.values()) / 2)
        ax.plot(budgets, line, ls=ls, color='#6E6E6E', lw=1.0, zorder=2)
    # the archived run: 30 s, 12-query cap, archived qualification limits
    arch = [r for r in ctx.data['campaign']['targets']
            if r['stage'] == 'comparison' and r['context'] == 'core_fba']
    for m, x in (('census_expansion', 30 / ratio), ('clingo_lpx_brave', 30 * ratio)):
        closed = sum(r['union_closed'] for r in arch if r['method'] == m)
        ax.plot(x, closed, 'D', ms=11, mfc='none', mec=METHOD[m][1], mew=1.3, zorder=5)
        source(ctx, f'archived/{m}', 30, closed, 'core_FBA_targets_closed', CAMPAIGN)
    ax.set_xscale('log')
    ax.set_xticks(budgets, [f'{b:g}' for b in budgets])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set(xlim=(24, 150), ylim=(-0.4, n_fba + 0.5))
    ax.set_yticks(range(n_fba + 1))
    ax.set_xlabel('search time limit (s)')
    ax.set_ylabel('complete FBA analyses')
    style_axes(ax, grid_y=True)
    handles = [Line2D([], [], ls=ls, color='#6E6E6E', marker=mk, ms=6, mfc='#BDBDBD',
                      mec=INK, mew=0.5, label=lab) for _, lab, mk, ls in _ENCODINGS]
    handles += [Line2D([], [], ls='none', marker='o', ms=6, color=METHOD['census_expansion'][1],
                       mec=INK, mew=0.5, label='CENSUS'),
                Line2D([], [], ls='none', marker='o', ms=6, color=METHOD['clingo_lpx_brave'][1],
                       mec=INK, mew=0.5, label='reference search'),
                Line2D([], [], ls='none', marker='D', ms=8, mfc='none', mec=INK, mew=1.2,
                       label='earlier run')]
    ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(1.04, 1.02),
              frameon=False, fontsize=PT.BODY, handletextpad=0.5, labelspacing=0.55,
              borderaxespad=0.0, handlelength=2.6)


def c34_proof_time(ax, ctx):
    ctx.title = ('Proof-checking time')
    runs = ctx.data['c34']
    shas = {q['query_sha256'] for r in runs for q in r['qualification']}
    assert len(shas) == 1, 'the C = 34 runs did not submit one residual'
    assert {q['residual_size'] for r in runs for q in r['qualification']} == {40}
    arith = [q for r in runs for q in r['qualification'] if q['solver_sec'] == 60]
    no_proof_20 = sum(1 for r in runs for q in r['qualification']
                      if q['solver_sec'] == 20 and q['cvc5'] != 'unsat')
    passed = [q['ethos_sec'] for q in arith if q['ethos'] == 'correct']
    timeouts = [q['ethos_sec'] for q in arith if q['ethos'] == 'timeout']
    no_cvc5 = sum(1 for q in arith if q['cvc5'] != 'unsat')
    limit = {q['checker_sec'] for q in arith}
    assert len(limit) == 1
    limit = limit.pop()
    boolean = [r for r in ctx.data['followup']['C_requalify']
               if r['context'] == 'core_fba' and r['ceiling'] == 34]
    assert boolean and all(r['label'] == 'qualified_negative' and r['residual_size'] == 40
                           for r in boolean)
    dark = '#4D4D4D'
    ax.plot(passed, [0] * len(passed), 'o', ms=6, color=dark, mec=INK, mew=0.5)
    ax.plot(timeouts, [0] * len(timeouts), 'o', ms=6, mfc='white', mec=dark, mew=1.0)
    ax.plot([r['ethos_sec'] for r in boolean], [1] * len(boolean), 's', ms=6,
            color=dark, mec=INK, mew=0.5)
    ax.axvline(limit, color=INK, lw=0.7, ls=(0, (4, 2)))
    ax.text(limit, -0.62, f'limit {limit:g} s', ha='center', va='bottom',
            fontsize=PT.BODY)
    for q in arith:
        source(ctx, 'arithmetic/' + str(q.get('ethos')), q.get('ethos_sec'), 0,
               'C34_residual_ethos_sec', FOLLOWUP, cvc5=q['cvc5'])
    for r in boolean:
        source(ctx, 'boolean/' + r['key'], r['ethos_sec'], 1, 'C34_residual_ethos_sec',
               FOLLOWUP, cvc5_sec=r['cvc5_sec'])
    ax.set_xscale('log')
    ax.set(xlim=(2, 1500), ylim=(1.6, -0.6))
    ax.set_xticks([3, 10, 30, 100, 300, 1000], ['3', '10', '30', '100', '300', '1,000'])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_yticks([0, 1], ['sum formulation', 'logical formulation'])
    ax.set_xlabel('proof-check time (s)')
    style_axes(ax, grid_x=True)
    ax.tick_params(axis='y', length=0)


def _genome_closure(ctx):
    """C = 10 ATP closures of 2026-10-08, checked against the archived rows."""
    g = ctx.data['genome']
    assert g['ceiling'] == 10 and g['epsilon'] == 1e-7
    archived = {r['context']: r for r in ctx.data['report']['aggregate_transfer_targets']
                if r['absolute_ceiling'] == 10}
    exp = g['pools']['atp_expanded']
    eb = exp['exact_boolean']
    assert exp['statement']['exact_union_closed'] and eb['union_closed']
    assert eb['a_plus_size'] == len(eb['a_minus']) and eb['queries'][0]['qualified_negative']
    assert set(eb['a_minus']) == set(archived['atp_expanded']['a_minus'])
    assert exp['exact_minimum_C9']['qualified_negative'] and exp['exact_minimum_C9']['k_star_exact'] == 10
    full = g['pools']['atp_full']
    assert full['statement']['numerical_union_closed'] and not full['statement']['exact_union_closed']
    assert full['scip_crosscheck']['status'] == 'infeasible' and full['scip_crosscheck']['presolve_disabled']
    assert set(full['numerical_gurobi']['numerical_a_minus']) == set(archived['atp_full']['a_minus'])
    assert not full['exact_boolean']['union_closed']
    return {'atp_expanded': len(eb['a_minus']),
            'atp_full_numerical': len(full['numerical_gurobi']['numerical_a_minus'])}


def transfer(ax, ctx):
    ctx.title = 'Broader reaction selections'
    rows = ctx.data['report']['aggregate_transfer_targets']
    closure = _genome_closure(ctx)
    groups = [('atp_expanded', 'ATP, 1,201 reactions'),
              ('atp_full', 'ATP, all 2,373 reactions'),
              ('lysine_candidate', 'Lysine, 595 reactions'),
              ('lysine_full', 'Lysine, all 2,373 reactions')]
    color = CENSUS_COLORS['census_expansion']
    y, ys, labels = 0.0, [], []
    for key, name in groups:
        ax.text(9.0, y, name, ha='left', va='center', fontsize=PT.BODY,
                fontweight='bold')
        y += 1.0
        for r in sorted([r for r in rows if r['context'] == key],
                        key=lambda r: r['absolute_ceiling']):
            assert r['method'] == 'census_expansion' and not r['union_closed']
            lo, hi = r['inner_size'], r['outer_size']
            exact_closed = key == 'atp_expanded' and r['absolute_ceiling'] == 10
            numerical = key == 'atp_full' and r['absolute_ceiling'] == 10
            if exact_closed:
                lo = hi = closure['atp_expanded']
                assert lo == r['inner_size']
                draw_bound(ax, y, lo, hi, color=color, closed=True, band=0.5)
                ax.text(lo * 1.3, y, str(lo), va='center', fontsize=PT.BODY)
                source(ctx, r['key'], lo, hi, 'transfer_union_size', GENOME,
                       closure='exact')
            else:
                draw_bound(ax, y, lo, hi, color=color, closed=False, band=0.5)
                ax.text(hi * 1.25, y, f'{lo}–{hi:,}', va='center', fontsize=PT.BODY)
                source(ctx, r['key'], lo, hi, 'transfer_qualified_union_size')
            ys.append(y)
            labels.append(f"C = {r['absolute_ceiling']}")
            if numerical:
                n = closure['atp_full_numerical']
                ax.plot(n, y, 's', ms=9.5, mfc='none', mec='#6E6E6E', mew=1.0, zorder=5)
                source(ctx, r['key'] + '/numerical', n, n, 'numerical_union_size', GENOME,
                       closure='numerical (Gurobi Presolve 0, SCIP presolve off)')
                y += 0.85
            y += 1.0
    ax.set_yticks(ys, labels)
    ax.set(xscale='log', xlim=(8, 30000), ylim=(y - 0.4, -0.6))
    ax.set_xticks([10, 100, 1000, 10000])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:,.0f}'))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel('participating reactions (log scale)')
    style_axes(ax, grid_x=True)
    ax.tick_params(axis='y', length=0)


def matched_cost(ax, ctx):
    ctx.title = 'Search and verification time'
    rows = ctx.data['campaign']['targets']
    labels = []
    pairs = [(c, m) for c in ['core_fba', 'core_tfa']
             for m in ['clingo_lpx_brave', 'census_expansion']]
    for y, (context, method) in enumerate(pairs):
        runs = [r for r in rows if r['stage'] == 'comparison'
                and r['context'] == context and r['method'] == method]
        assert len(runs) == 4
        discovery = sum(r['discovery_wall_sec'] for r in runs)
        qualification = sum(r['qualification_wall_sec'] for r in runs)
        name, color = METHOD[method]
        ax.barh(y, discovery, color=color, height=0.62)
        ax.barh(y, qualification, left=discovery, color=QUALIFICATION_GREY,
                height=0.62)
        closed = sum(r['union_closed'] for r in runs)
        ax.text(1.03, y, f'{closed}/4', transform=ax.get_yaxis_transform(),
                va='center', ha='left', fontsize=PT.BODY)
        labels.append(('FBA' if context == 'core_fba' else 'TFA') + ', ' + name)
        source(ctx, context + '/' + method, discovery, qualification,
               'total_discovery_and_qualification_sec', CAMPAIGN)
    ax.set_yticks(range(4), labels)
    ax.invert_yaxis()
    ax.set(xlim=(0, 270))
    ax.set_xticks([0, 100, 200])
    ax.set_xlabel('total wall time (s)')
    ax.text(1.03, -0.75, 'complete', transform=ax.get_yaxis_transform(),
            va='center', ha='left', fontsize=PT.BODY, color=GREY_TEXT)
    style_axes(ax, grid_x=True)
    ax.tick_params(axis='y', length=0)
    handles = [mpatches.Patch(fc=METHOD['clingo_lpx_brave'][1],
                              label='reference search'),
               mpatches.Patch(fc=METHOD['census_expansion'][1],
                              label='CENSUS'),
               mpatches.Patch(fc=QUALIFICATION_GREY,
                              label='verification')]
    ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(-0.02, -0.42),
              frameon=False, fontsize=PT.BODY, handletextpad=0.4,
              labelspacing=0.4, borderaxespad=0.0)


# ---------------------------------------------------------------------------
# the robustness figure
# ---------------------------------------------------------------------------
def _strict_margin(ctx):
    """The strict-TFA follow-up, checked before anything is drawn from it.

    Under a strict direction margin (delta >= 1e-3 kJ/mol) the reactions whose
    Gibbs energy is pinned at zero cannot carry flux, so the FBA family with
    them fixed to zero is an outer bound of strict TFA.  Returns, per floor,
    the qualified-empty ceilings, the first nonempty one and the strict unions.
    """
    f = ctx.data['followup']
    out = {}
    for eps in (1e-7, 1e-6):
        pinned = {r['ceiling']: r for r in f['A_pinned_fba']
                  if r['context'] == 'glcd_unavailable' and r['epsilon'] == eps
                  and 'unseen' not in r['key'].split('_C')[-1] and r['ceiling']}
        empty = sorted(c for c, r in pinned.items() if r['label'] == 'qualified_negative')
        assert empty == [15, 16, 17], (eps, empty)
        assert pinned[18]['label'] == 'exact_point'
        lifts = [r for r in f['A_lifts'] if r['ceiling'] == 18 and r['epsilon'] == eps
                 and r['key'].startswith('fba_glcd_unavailable')]
        assert {r['delta_kj_per_mol'] for r in lifts if r['label'] == 'exact_point'} == {0.001, 1.0}
        unions = {}
        for r in f['A_strict_unions']:
            if r['epsilon'] != eps or not r['key'].startswith('union_glcd_unavailable'):
                continue
            assert r['fba_outer_closed'] and not any(r['strict_unresolved'].values())
            members = {tuple(sorted(v)) for v in r['strict_a_minus'].values()}
            assert len(members) == 1
            ed = {r['EDD_in_strict'][d] for d in r['EDD_in_strict']} | \
                 {r['EDA_in_strict'][d] for d in r['EDA_in_strict']}
            assert len(ed) == 1
            unions[r['ceiling']] = (len(members.pop()), ed.pop())
        assert set(unions) == {18, 19}
        # the exemption lift was tested for exactly these three TFA witnesses
        exempt = {r['witness']: r for r in f['A'] if r['key'].endswith('_delta1.0_exemptpinned')
                  and r['epsilon'] == eps}
        assert set(exempt) == {'blocked_C15_0', 'blocked_C15_1', 'blocked_ED_C16'}
        assert all(r['label'] == 'exact_point' for r in exempt.values())
        margins = sorted({r['delta_kj_per_mol'] for r in f['A_lifts']})
        assert margins == [0.001, 1.0], margins
        out[eps] = {'empty': empty, 'minimum': 18, 'unions': unions,
                    'exempt_lifts': len(exempt)}
    return out


def robust_bounds(ax, ctx):
    ctx.title = 'Reaction sets at C = 15'
    rows = [r for r in ctx.data['report']['robustness_targets']
            if r['context'] == 'glcd_unavailable' and r['ceiling'] == 15]
    parent = next(r for r in ctx.data['exact']['targets']
                  if r['context'] == 'glcd_unavailable' and r['absolute_ceiling'] == 15)
    cells = {(r['layer'], r['epsilon']): (r['inner_size'], r['outer_size'],
                                          r['union_closed'], 'projected child')
             for r in rows}
    assert ('fba', 1e-7) not in cells
    cells[('fba', 1e-7)] = (parent['inner_size'], parent['outer_size'],
                            parent['closed'], 'exact parent')
    strict = _strict_margin(ctx)
    layers, floors = ['fba', 'loopless', 'tfa', 'strict'], [1e-7, 1e-6]
    for yy, layer in enumerate(layers):
        name, color = LAYER['tfa' if layer == 'strict' else layer]
        ax.text(-0.62, yy, 'TFA, δ > 0' if layer == 'strict' else name,
                ha='right', va='center', fontsize=PT.BODY)
        for xx, eps in enumerate(floors):
            if layer == 'strict':
                state_cell(ax, xx, yy, 'empty', text='infeasible', w=0.94, h=0.84)
                source(ctx, f'strict/{eps}', 0, 0, 'strict_TFA_C15_family_empty',
                       FOLLOWUP, strict_minimum=strict[eps]['minimum'])
                continue
            lo, hi, closed, kind = cells[(layer, eps)]
            ax.add_patch(mpatches.Rectangle((xx - 0.47, yy - 0.42), 0.94, 0.84,
                                            fc='#FFFFFF', ec='#D0D0D0', lw=0.5))
            yc = yy
            if closed:
                ax.plot(xx - 0.17, yc, 's', ms=6, color=color, mec=INK, mew=0.5)
                ax.text(xx - 0.02, yc, str(lo), ha='left', va='center',
                        fontsize=PT.BODY + 1)
            else:
                ax.text(xx, yc, f'{lo}–{hi}', ha='center', va='center',
                        fontsize=PT.BODY)
            src = EXACT if kind == 'exact parent' else REPORT
            source(ctx, f'{layer}/{eps}', lo, hi, 'glcd_unavailable_C15_union',
                   src)
    for xx, eps in enumerate(floors):
        ax.text(xx, -0.72, floor_tex(eps), ha='center', va='bottom',
                fontsize=PT.MATH)
    ax.text(0.5, -1.45, 'activity threshold', ha='center', va='bottom',
            fontsize=PT.BODY, color=GREY_TEXT)
    ax.set(xlim=(-0.5, 1.5), ylim=(3.5, -0.5))
    ax.axis('off')


def ed_membership(ax, ctx):
    ctx.title = 'EDD and EDA participation'
    rows = [r for r in ctx.data['report']['robustness_targets']
            if r['context'] == 'glcd_unavailable' and r['layer'] in {'loopless', 'tfa'}]
    key = {(r['epsilon'], r['layer'], r['ceiling']): r for r in rows}
    strict = _strict_margin(ctx)
    floors = (1e-7, 1e-6)
    lines = [('loopless', 15), ('loopless', 16), ('tfa', 15), ('tfa', 16),
             ('strict', 18), ('strict', 19)]
    for yy, (layer, ceiling) in enumerate(lines):
        label = (f'TFA, δ > 0, C = {ceiling}' if layer == 'strict'
                 else f'{LAYER[layer][0]}, C = {ceiling}')
        ax.text(-0.62, yy, label, ha='right', va='center', fontsize=PT.BODY)
        unions = set()
        for xx, eps in enumerate(floors):
            if layer == 'strict':
                size, ed_in = strict[eps]['unions'][ceiling]
                state = 'witnessed' if ed_in else 'excluded'
                unions.add((size, size, True))
                origin = FOLLOWUP
            else:
                r = key[(eps, layer, ceiling)]
                states = set()
                for j in ('EDD', 'EDA'):
                    states.add('witnessed' if j in r['participants'] else
                               'unresolved' if j in r['unresolved'] else 'excluded')
                assert len(states) == 1, (layer, ceiling, eps, states)
                state = states.pop()
                outer = r['outer_size']
                origin = REPORT
                if ceiling == 16:
                    # the closed parent union bounds every projected child (floor >= 1e-7)
                    closed16 = ctx.data['glcd_c16_outer']
                    assert eps >= 1e-7 and set(r['participants']) <= closed16
                    outer = len(closed16)
                    origin = GLCD
                unions.add((r['inner_size'], outer, r['inner_size'] == outer))
            word = {'witnessed': 'confirmed', 'excluded': 'excluded',
                    'unresolved': 'unresolved'}[state]
            state_cell(ax, xx, yy, state, text=word, w=0.94, h=0.8)
            source(ctx, f'{layer}/{eps}/C{ceiling}/EDD+EDA',
                   {'witnessed': 1, 'unresolved': 2}.get(state, 0), ceiling,
                   'ED_pair_union_membership', origin)
        assert len(unions) == 1, (layer, ceiling, unions)
        lo, hi, closed = unions.pop()
        if closed:
            ax.plot(1.98, yy, 's', ms=5.5, color=LAYER['tfa' if layer == 'strict'
                                                          else layer][1], mec=INK, mew=0.5)
            ax.text(2.12, yy, str(lo), ha='left', va='center', fontsize=PT.BODY)
        else:
            ax.text(1.92, yy, f'{lo}–{hi}', ha='left', va='center', fontsize=PT.BODY)
    ax.axhline(3.5, xmin=0.0, xmax=1.0, color='#9E9E9E', lw=0.6)
    for xx, eps in enumerate(floors):
        ax.text(xx, -0.62, floor_tex(eps), ha='center', va='bottom', fontsize=PT.MATH)
    ax.text(0.5, -1.38, 'EDD and EDA', ha='center', va='bottom', fontsize=PT.BODY,
            fontweight='bold')
    ax.text(2.2, -0.62, 'reactions', ha='center', va='bottom', fontsize=PT.BODY,
            fontweight='bold')
    ax.set(xlim=(-0.5, 2.7), ylim=(len(lines) - 0.5, -0.5))
    ax.axis('off')


def conditioned(ax, ctx):
    ctx.title = ('Feasibility of fixed flux distributions')
    rows = [('native_C10', 'GLCDpp available, C = 10', 'vector 1'),
            ('native_C10_1', 'GLCDpp available, C = 10', 'vector 2'),
            ('blocked_C15_0', 'GLCDpp unavailable, C = 15', 'vector 1'),
            ('blocked_C15_1', 'GLCDpp unavailable, C = 15', 'vector 2'),
             ('blocked_ED_C16', 'GLCDpp unavailable, C = 16', 'ED solution')]
    columns = [('loopless', 1e-7), ('loopless', 1e-6), ('tfa', 1e-7), ('tfa', 1e-6)]
    query = {r['key']: r for r in ctx.data['report']['targeted_queries']}
    words = {'witnessed': 'extends', 'excluded': 'rejected', 'unresolved': 'open'}
    for yy, (label, context, vec) in enumerate(rows):
        ax.text(-0.62, yy, vec, ha='right', va='center', fontsize=PT.BODY)
        ax.text(-1.75, yy, context, ha='right', va='center', fontsize=PT.BODY,
                color=GREY_TEXT)
        for xx, (layer, eps) in enumerate(columns):
            k = label + '_' + layer + '_eps' + str(eps)
            r = query.get(k)
            if r and r['n_positive_points']:
                state = 'witnessed'
            elif r and r['qualified_negative']:
                state = 'excluded'
            else:
                state = 'unresolved'
            state_cell(ax, xx, yy, state, text=words[state], w=0.94, h=0.8)
            value = {'witnessed': 1, 'excluded': 0}.get(state, 2)
            source(ctx, k, value, eps, 'conditioned_witness_lift_status')
    for layer in ('loopless', 'tfa'):
        xs = [i for i, (lay, _) in enumerate(columns) if lay == layer]
        name, color = LAYER[layer]
        x0, x1 = min(xs) - 0.47, max(xs) + 0.47
        ax.add_patch(mpatches.Rectangle((x0, -1.46), x1 - x0, 0.09, fc=color,
                                        ec='none', clip_on=False))
        ax.text((x0 + x1) / 2, -1.54, name, ha='center', va='bottom',
                fontsize=PT.BODY, fontweight='bold')
    for xx, (_, eps) in enumerate(columns):
        ax.text(xx, -0.62, floor_tex(eps), ha='center', va='bottom',
                fontsize=PT.MATH)
    ax.set(xlim=(-0.5, len(columns) - 0.5), ylim=(len(rows) - 0.5, -0.5))
    ax.axis('off')
    handles = [mpatches.Patch(fc=CENSUS_STATES['witnessed']['fc'],
                              label='feasible'),
               mpatches.Patch(fc=CENSUS_STATES['excluded']['fc'], ec=OUTLINE, lw=0.5,
                              label='infeasible'),
               mpatches.Patch(fc=UNRESOLVED_FILL, ec=OUTLINE, lw=0.5, label='unresolved')]
    ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(1.04, 1.0),
              frameon=False, fontsize=PT.BODY, handletextpad=0.4,
              labelspacing=0.5, borderaxespad=0.0)


def accounting(ax, ctx):
    ctx.title = 'Recorded operations'
    rows = ctx.data['report']['ledgers']
    groups = [('setup and diagnostics', rows[:7]), ('matched campaign', rows[7:8]),
              ('Boolean-counter controls', rows[8:9]), ('targeted follow-up', rows[9:])]
    assert rows[7]['phase'].startswith('validation_campaign')
    assert rows[8]['phase'].startswith('boolean_validation')
    assert rows[9]['phase'].startswith('validation_targeted')
    api_fc, chk_fc = '#4D4D4D', QUALIFICATION_GREY
    labels = []
    for y, (label, group) in enumerate(groups):
        api = sum(r['native_solver_api_calls'] for r in group)
        proofs = sum(r['external_proof_checks'] for r in group)
        pre = sum(r['pre_api_attempts'] for r in group)
        ax.barh(y, api, color=api_fc, height=0.62)
        ax.barh(y, proofs, left=api, color=chk_fc, height=0.62)
        ax.barh(y, pre, left=api + proofs, color='#FFFFFF', edgecolor=INK,
                lw=0.5, hatch='////', height=0.62)
        ax.text(api + proofs + pre + 4, y, str(api + proofs + pre), va='center',
                fontsize=PT.BODY)
        labels.append('activity-count controls' if label == 'Boolean-counter controls' else label)
        ctx.src.src(ctx.panel, label, api, proofs,
                    'actual_solver_calls_and_external_checks', rel(REPORT),
                    pre_api_attempts=pre)
    ax.set_yticks(range(len(groups)), labels)
    ax.invert_yaxis()
    ax.set(xlim=(0, 230))
    ax.set_xticks([0, 50, 100, 150, 200])
    ax.set_xlabel('operations')
    style_axes(ax, grid_x=True)
    ax.tick_params(axis='y', length=0)
    handles = [mpatches.Patch(fc=api_fc, label='solver calls'),
               mpatches.Patch(fc=chk_fc, label='proof checks'),
               mpatches.Patch(fc='#FFFFFF', ec=INK, lw=0.5, hatch='////',
                              label='interrupted before solving')]
    ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(1.04, 1.0),
              frameon=False, fontsize=PT.BODY, handletextpad=0.4,
              labelspacing=0.5, borderaxespad=0.0)


PANELS = {'closures_vs_budget': closures_vs_budget,
          'c34_proof_time': c34_proof_time,
          'transfer': transfer, 'matched_cost': matched_cost,
          'robust_bounds': robust_bounds, 'ed_membership': ed_membership,
          'conditioned': conditioned, 'accounting': accounting}
