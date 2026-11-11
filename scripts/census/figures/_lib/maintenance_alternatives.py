"""One checked refutation per union versus one per excluded reaction (P. putida budget series).

Panels (figure number and letters come from the manifest):

    union_series           exact |A(C)| for every budget C = 10..24 of the frozen
                           P. putida maintenance FBA family (floor 1e-7), each closed
                           by ONE qualified residual refutation; discovery queries per
                           budget; floor 1e-3 gives identical unions
    participation_spectrum first-participation budget b_j of every possible
                           candidate (exact lo = hi), and the candidates still
                           excluded at the largest budget, with pathway labels
    membership_cost        qualified refutations and CPU seconds: one membership
                           query per candidate against CENSUS on the same targets

Evidence: ``results/census/ceiling_series/summary.json`` and
``results/census/membership_baseline/summary.json``.

N(C), the number of distinct networks
-------------------------------------
From ``results/census/support_count/summary.json`` (final 2026-10-08):
exact Z3 per-size enumeration, every network rationally audited.  Sizes up to
22 have qualified exhaustion (Z3 and cvc5 UNSAT plus an Ethos-checked proof);
sizes 23-24 are exhaustive by Z3 enumeration only.  Drawn on its own log-scale
strip above the unions (filled = qualified exhaustion, open = Z3 only).  The
phase's Gurobi pool counts are a numerical comparator and are never drawn.
:func:`support_counts` refuses a phase that still has running or external jobs;
the only queued tasks it accepts are the never-run Gurobi-support audits
(``audit_*``), which cannot change N(C).
"""
import json
from pathlib import Path

import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, NullFormatter

from _lib.kit import (CENSUS_COLORS, CENSUS_STATES, INK, OUTLINE, PT,
                         evidence, load_json, mm_axes, rel, style_axes)

SERIES = evidence('ceiling_series', 'summary.json')
BASELINE = evidence('membership_baseline', 'summary.json')

SUPPORT_COUNT_SUMMARY = evidence('support_count', 'summary.json')
SOURCES = [SERIES, BASELINE, SUPPORT_COUNT_SUMMARY]

GREY_TEXT = '#4D4D4D'
CENSUS = CENSUS_COLORS['census_expansion']
MEMBERSHIP = '#A6A6A6'      # per-reaction membership baseline (neutral)


def load():
    s, b = load_json(SERIES), load_json(BASELINE)
    assert s['all_ceilings_closed'] and s['ledgers_closed'] and s['monotone_in_ceiling']
    assert not s['soundness_scan']['contradictions']
    assert b['ledgers_closed'] and b['ecoli_glcd_unavailable_C15']['ledgers_closed']
    data = {'series': s, 'baseline': b, 'networks': None,
            'series_unions': {u['ceiling']: u['a_minus_size'] for u in s['unions']}}
    if SUPPORT_COUNT_SUMMARY is not None:
        data['networks'] = support_counts(Path(SUPPORT_COUNT_SUMMARY))
    return data


def support_counts(path: Path) -> dict:
    """Per-budget enumeration record for the P. putida family, only from a FINAL phase."""
    state = json.loads((path.parent / 'scheduler_state.json').read_text())
    if state.get('running') or state.get('external'):
        raise RuntimeError(f'{rel(path.parent)} is not final (running or external '
                           f'jobs remain); N(C) is not drawn from it')
    if any(not q.startswith('audit_') for q in state.get('queue') or []):
        raise RuntimeError(f'{rel(path.parent)} has queued enumeration work')
    fam = load_json(path)['families']['putida_maintenance_fba']['ceilings']
    out = {}
    for c, v in fam.items():
        assert v['exhaustive'], c
        minimal = set().union(*map(set, v['minimal']['supports']))
        out[int(c)] = {'N': int(v['N']), 'qualified': bool(v['exhaustion_qualified']),
                       'union': int(v['union_size']), 'union_minimal': len(minimal),
                       'loop_wall_sec': v['z3_union_loop']['wall_sec'],
                       'enumeration_wall_sec': v['time_to_exhaustion_wall_sec']}
    return out


def record(ctx, label, x, y, measure, origin=SERIES, **extra):
    ctx.src.src(ctx.panel, label, x, y, measure, rel(origin), **extra)


# ---------------------------------------------------------------------------
def study_schematic(ax, ctx):
    """Conceptual network, followed by the two different counting questions."""
    ctx.title = 'Same metabolic problem, different outputs'
    w, h = mm_axes(ax)
    teal = '#007B90'

    def box(x, y, bw, bh, label, *, fc='white', fs=PT.BODY):
        ax.add_patch(mpatches.FancyBboxPatch((x, y), bw, bh,
                     boxstyle='round,pad=0,rounding_size=1.2',
                     fc=fc, ec=OUTLINE, lw=.6))
        ax.text(x+bw/2, y+bh/2, label, ha='center', va='center',
                fontsize=fs, linespacing=1.2)

    def arrow(x0, y0, x1, y1):
        ax.annotate('', xy=(x1, y1), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle='-|>', color=INK, lw=.8,
                                    mutation_scale=7, shrinkA=0, shrinkB=0))

    # A cartoon, not a biochemical network map or a drawn subset of iJN1462.
    points = [(3, 21), (8, 29), (9, 14), (14, 34), (15, 24), (15, 7),
              (21, 29), (22, 17), (25, 8), (30, 32), (32, 23), (35, 13)]
    points = [(x,y+3) for x,y in points]
    edges = [(0,1),(0,2),(0,4),(1,3),(1,4),(2,4),(2,5),(3,6),(4,6),
             (4,7),(5,7),(5,8),(6,9),(6,10),(7,8),(7,10),(8,11),(9,10),(10,11)]
    active = {(0,4), (4,6), (6,10), (10,11), (4,7), (7,10)}
    for edge in edges:
        (x0,y0),(x1,y1) = [points[i] for i in edge]
        ax.plot([x0,x1],[y0,y1],color=teal if edge in active else '#D8D8D8',
                lw=1.25 if edge in active else .65, zorder=1)
    ax.scatter(*zip(*points),s=9,color='white',edgecolor='#A9A9A9',lw=.5,zorder=2)
    ax.text(19,h-1,'iJN1462',ha='center',va='top',fontsize=PT.BODY,fontweight='bold')
    ax.text(19,1,'125 allowed\n114 after zero-flux checks',ha='center',va='bottom',
            fontsize=PT.BODY,color=GREY_TEXT,linespacing=1.2)
    ax.text(101,h-1,'ATP maintenance; same maximum size C',ha='center',va='top',
            fontsize=PT.BODY)

    for y, label, result in [(24, 'Enumerate distinct\nreaction sets', '$N(16)=1{,}825$\nsubnetworks'),
                              (5, 'CENSUS: find unseen reactions;\ncombine feasible solutions', '$|A(16)|=42$\nreactions')]:
        arrow(38,22,47,y+6)
        box(47,y,59,12,label)
        arrow(106,y+6,115,y+6)
        box(115,y,43,12,result,fc='#F2F7F8',fs=PT.MATH)
    n = ctx.data['networks'][16]['N']
    a = ctx.data['series_unions'][16]
    assert (n,a)==(1825,42)
    record(ctx, 'C16',16,n,'N(C) distinct networks',origin=SUPPORT_COUNT_SUMMARY)
    record(ctx, 'C16',16,a,'|A(C)| closed')


# ---------------------------------------------------------------------------
def union_series(ax, ctx):
    networks = ctx.data.get('networks')
    ctx.title = 'Subnetworks and participating reactions'
    s = ctx.data['series']
    unions = sorted(s['unions'], key=lambda u: u['ceiling'])
    floor = {r['ceiling']: r for r in s['floor_sensitivity']['comparison_with_1e-7']}
    cs = [u['ceiling'] for u in unions]
    sizes = [u['a_minus_size'] for u in unions]
    for u in unions:
        assert u['closed'] and u['a_minus_size'] == u['a_plus_size'], u['ceiling']
        assert u['refutations_qualified'] == 1, u['ceiling']
        assert floor[u['ceiling']]['identical'] and floor[u['ceiling']]['closed_1e-3']
        record(ctx, f"C{u['ceiling']}", u['ceiling'], u['a_minus_size'], '|A(C)| closed',
               discovery_queries=u['discovery_queries'],
               qualified_refutations=u['refutations_qualified'],
               total_cpu_sec=round(u['total_cpu_sec'], 3),
               identical_at_floor_1e_3=floor[u['ceiling']]['identical'])
    pool = s['possible_candidates']
    ax.axhline(pool, color=INK, lw=0.7, ls=(0, (1, 2)))
    ax.plot(cs, sizes, color='#9E9E9E', lw=0.9, zorder=2)
    ax.plot(cs, sizes, 's', ms=5.5, color='#6E6E6E', mec=INK, mew=0.5, zorder=3)
    for c, n in zip(cs, sizes, strict=True):
        if c in (10, 24):
            ax.text(c, n + 4.5, str(n), ha='center', va='bottom', fontsize=PT.BODY)
    ax.text(18.5, 42 + 4.5, '42', ha='center', va='bottom',
            fontsize=PT.BODY)
    # Search counts belong in Table B; mixing a third quantity into this
    # two-output comparison obscures the distinction introduced in panel a.
    ax.set_xlabel('Maximum active reactions, C', labelpad=3)
    ax.set_xticks(cs)
    ax.set(xlim=(9.3, 26.4), ylim=(0, 130))
    ax.set_yticks([0, 40, 80, 120])
    ax.set_ylabel('combined reactions\n|A(C)|')
    style_axes(ax, grid_y=True)
    ax.spines['bottom'].set_bounds(cs[0] - 0.5, cs[-1] + 0.5)
    if networks:
        _networks_strip(ax, ctx, networks)


def _networks_strip(ax, ctx, networks):
    """N(C) on its own log axis above the unions (not a twin axis)."""
    top = ax.inset_axes((0.0, 1.12, 1.0, 0.56))
    cs = sorted(networks)
    top.plot(cs, [networks[c]['N'] for c in cs], color='#9E9E9E', lw=0.8, zorder=1)
    for c in cs:
        n, q = networks[c]['N'], networks[c]['qualified']
        top.plot(c, n, 'o', ms=4.6, color=INK, mfc=INK if q else 'white', mew=0.8, zorder=3)
        record(ctx, f'N{c}', c, n, 'N(C) distinct networks', origin=SUPPORT_COUNT_SUMMARY,
               exhaustion_qualified=q)
        if c in (10, 16, 21, 24):
            top.text(c, n * 2.6, f'{n:,}', ha='center', va='bottom', fontsize=PT.BODY)
    top.set_yscale('log')
    top.set_xlim(ax.get_xlim())
    top.set_ylim(0.6, 1e7)
    top.set_yticks([1, 100, 10000, 1000000], ['1', '100', '10,000', '1,000,000'])
    top.yaxis.set_minor_formatter(NullFormatter())
    top.set_xticks(cs)
    top.set_ylabel('subnetworks\nN(C)')
    style_axes(top, grid_y=True)
    top.tick_params(axis='x', labelbottom=False)
    top.spines['bottom'].set_bounds(cs[0] - 0.5, cs[-1] + 0.5)
    handles = [Line2D([], [], ls='none', marker='o', ms=4.6, color=INK, mew=0.8,
                      label='checked'),
               Line2D([], [], ls='none', marker='o', ms=4.6, color=INK, mfc='white',
                      mew=0.8, label='Z3 only')]
    top.legend(handles=handles, loc='upper left', bbox_to_anchor=(0.0, 1.02),
               frameon=False, fontsize=PT.BODY, handletextpad=0.3, labelspacing=0.3,
               borderaxespad=0.0)
    # the union of the inclusion-minimal networks, lighter, under |A(C)|
    ax.plot(cs, [networks[c]['union_minimal'] for c in cs], color='#BDBDBD', lw=0.9,
            marker='o', ms=3.2, mfc='white', mec='#8C8C8C', mew=0.7, zorder=2)
    ax.legend(handles=[Line2D([], [], color='#6E6E6E', marker='s', ms=4,
                             label='all feasible'),
                       Line2D([], [], color='#BDBDBD', marker='o', ms=3.2,
                              mfc='white', label='inclusion-minimal')],
              loc='upper left', bbox_to_anchor=(.02,.78), frameon=False, fontsize=PT.BODY,
              handlelength=1.8, handletextpad=0.4, labelspacing=0.3)
    for c in cs:
        u = ctx.data['series_unions'][c]
        assert networks[c]['union'] == u, (c, networks[c]['union'], u)
        record(ctx, f'minimal_union{c}', c, networks[c]['union_minimal'],
               'union of inclusion-minimal networks', origin=SUPPORT_COUNT_SUMMARY,
               loop_wall_sec=round(networks[c]['loop_wall_sec'], 1),
               enumeration_wall_sec=round(networks[c]['enumeration_wall_sec'], 1))


# ---------------------------------------------------------------------------
#: (k* values, label, (x, y, ha) of the label in data units, reactions that must
#: be in the group for the label to hold).  The assertion keeps a label from
#: silently drifting if the spectrum changes.
_GROUPS = [
    ((10,), 'glucose → gluconate (GLCDpp),\nrespiration, ATP synthase', (9.45, 50, 'left'),
     {'GLCDpp', 'CYTBO3_4pp', 'ATPS4rpp'}),
    ((11, 12, 13, 14, 15, 16), 'alternative oxidases, transhydrogenases,\npyruvate, oxaloacetate and acetate cycles',
     (10.6, 19.5, 'left'), {'CYTCBB3pp', 'NADTRHD', 'PPC', 'ACS'}),
    ((22, 23), '22: ED pathway, lower glycolysis, pyruvate export\n23: hexokinase, upper glycolysis, G6PDH',
     (23.55, 29, 'right'), {'EDD', 'EDA', 'ENO', 'PYRtex', 'HEX1', 'PGI', 'G6PDH2r'}),
    ((25,), 'TCA cycle, PDH,\npentose phosphate,\nglyoxylate shunt', (25.6, 41, 'center'),
     {'CS', 'AKGDH', 'PDH', 'GND', 'TKT1', 'ICL'}),
]


def participation_spectrum(ax, ctx):
    ctx.title = 'Minimum size permitting reaction activity'
    s = ctx.data['series']
    spec = s['participation_spectrum']
    top = max(u['ceiling'] for u in s['unions'])
    by_k = {}
    for r in spec['reactions']:
        if r['exact']:
            assert r['lo'] == r['hi']
            k = r['lo']
        else:
            assert r['hi'] is None and r['lo'] == top + 1, r
            k = top + 1
        by_k.setdefault(k, []).append(r['reaction'])
        record(ctx, r['reaction'], k, int(r['exact']), 'b_j (exact) or excluded through top',
               lo=r['lo'], hi=r['hi'])
    assert sum(len(v) for v in by_k.values()) == s['possible_candidates']
    x_excl = top + 1.6
    xs = {k: (k if k <= top else x_excl) for k in by_k}
    for k, members in by_k.items():
        excluded = k > top
        fc = CENSUS_STATES['excluded']['fc'] if excluded else '#6E6E6E'
        ax.bar(xs[k], len(members), width=0.72, color=fc,
               edgecolor=OUTLINE if excluded else fc, lw=0.5)
        ax.text(xs[k], len(members) + 0.8, str(len(members)), ha='center',
                va='bottom', fontsize=PT.BODY)
    for ks, label, (lx, ly, ha), required in _GROUPS:
        ks = tuple(top + 1 if k == 25 else k for k in ks)
        present = [k for k in ks if k in by_k]
        members = set().union(*(by_k[k] for k in present))
        assert required <= members, (ks, required - members)
        # Biological interpretation of these validated groups is in the caption.
    ax.set_xticks([10, 12, 14, 16, 18, 20, 22, 24, x_excl],
                  ['10', '12', '14', '16', '18', '20', '22', '24', 'excluded'])
    ax.set(xlim=(9.3, 26.4), ylim=(0, 42))
    ax.set_yticks([0, 10, 20, 30])
    ax.set_xlabel('Minimum subnetwork size, $b_j$',
                  fontsize=PT.MATH)
    ax.set_ylabel('reactions')
    ax.yaxis.set_label_coords(-0.06, 0.28)
    style_axes(ax, grid_y=False)
    ax.xaxis.label.set_fontsize(PT.MATH)     # carries a subscript


# ---------------------------------------------------------------------------
def membership_cost(ax, ctx):
    ctx.title = 'Computational cost'
    b = ctx.data['baseline']
    rows = []
    for c in sorted(b['ceilings'], key=lambda c: c['ceiling']):
        n, cen = c['naive'], c['census_union_same_target']
        assert c['agreement_with_union']['witnessed_equals_union_a_minus']
        rows.append({'label': f"P. putida\nC = {c['ceiling']}",
                     'mem_ref': n['qualified_refutations'], 'mem_cpu': n['total_cpu_sec'],
                     'cen_ref': cen['refutations_qualified'], 'cen_cpu': cen['total_cpu_sec'],
                     'key': f"putida_C{c['ceiling']}"})
    e = b['ecoli_glcd_unavailable_C15']
    ecen = e['census_union_same_target']
    assert e['agreement_with_union']['witnessed_equals_census_a_minus']
    rows.append({'label': 'E. coli\nC = 15', 'mem_ref': len(e['excluded_qualified']),
                 'mem_cpu': e['naive']['total_cpu_sec'], 'cen_ref': 1,
                 'cen_cpu': ecen['ledger_runtime_sec'] + ecen['proof_extension_ethos_sec'],
                 'key': 'ecoli_glcd_unavailable_C15'})
    ax.axis('off')
    w = 0.36
    for k, (field, ylabel, ylim, ticks) in enumerate(
            [('ref', 'checked proofs', (0.7, 400), [1, 10, 100]),
             ('cpu', 'time (s)', (8, 150000), [10, 100, 1000, 10000])]):
        sub = ax.inset_axes((k * 0.56, 0.0, 0.44, 1.0))
        for i, r in enumerate(rows):
            for dx, who, color in ((-w / 2, 'mem', MEMBERSHIP), (w / 2, 'cen', CENSUS)):
                v = r[f'{who}_{field}']
                sub.bar(i + dx, v, width=w, color=color, log=True)
                txt = f'{v:,.0f}'
                if field == 'cpu' and who == 'cen' and r['key'].startswith('ecoli'):
                    txt += '\nwall'      # ledger time + later proof check, not CPU
                sub.text(i + dx, v * 1.18, txt, ha='center', va='bottom',
                         fontsize=PT.BODY)
            record(ctx, r['key'], r[f'mem_{field}'], r[f'cen_{field}'],
                   f'{field}: membership baseline vs CENSUS', origin=BASELINE)
        sub.set_yscale('log')
        sub.set_ylim(*ylim)
        sub.set_yticks(ticks)
        sub.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:,.0f}'))
        sub.yaxis.set_minor_formatter(NullFormatter())
        sub.set_xticks(range(len(rows)), [r['label'] for r in rows])
        sub.set_xlim(-0.6, len(rows) - 0.4)
        sub.set_ylabel(ylabel)
        style_axes(sub)
        sub.tick_params(axis='x', length=0)
    handles = [mpatches.Patch(fc=MEMBERSHIP, label='reaction tests'),
               mpatches.Patch(fc=CENSUS, label='CENSUS')]
    ax.legend(handles=handles, loc='lower left', bbox_to_anchor=(0.0, 1.0),
              ncol=2, frameon=False, fontsize=PT.BODY, handletextpad=0.4,
              columnspacing=1.4, borderaxespad=0.2)
    c16 = next(c for c in b['ceilings'] if c['ceiling'] == 16)['naive']
    reruns = c16['refinement_queries']
    assert reruns == c16['resolved_only_at_refinement'] == 65


PANELS = {'study_schematic': study_schematic, 'union_series': union_series, 'participation_spectrum': participation_spectrum,
          'membership_cost': membership_cost}
