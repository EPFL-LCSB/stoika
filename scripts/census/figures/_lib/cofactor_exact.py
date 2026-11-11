"""Proof-qualified cardinality and direct participation in a curated ATP family.

Panels (letters come from the manifest):

    minima          checked minimum-size bounds with GLCDpp available / unavailable
    unions          inner and outer union bounds at common absolute ceilings C
    participation   selected reactions (BiGG ID + enzyme name) x targets; the
                    Entner-Doudoroff exclusion at C = 15 -> participation at 16
    proof_cost      solver API time vs external proof-check time per query

Colours follow the CENSUS mapping in ``_lib.kit.CENSUS_COLORS``: sky blue =
GLCDpp available, orange = GLCDpp unavailable.  Evidence states are the
neutral grey ramp plus yellow for unresolved (``CENSUS_STATES``).
"""
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, NullFormatter
import matplotlib.patches as mpatches

from _lib.kit import (CENSUS_COLORS, CENSUS_STATES, INK, OUTLINE, PT,
                         UNRESOLVED_FILL, draw_bound, evidence, load_json, rel,
                         state_cell, style_axes)

REPORT = evidence('exact_summary', 'summary.json')
TABLE = evidence('exact_summary', 'queries.tsv')
#: 2026-10-08: a qualified C = 14 refutation closes the GLCDpp-unavailable
#: minimum at 15, and one qualified residual refutation closes its C = 16 union
GLCD = evidence('glcd_minimum', 'summary.json')
#: 2026-10-08: exact enumeration closes the GLCDpp-available C = 15 and 16 unions
#: (every size's exhaustion refuted with Z3, cvc5 and an Ethos-checked proof)
COUNTS = evidence('support_count', 'summary.json')
SOURCES = [REPORT, TABLE, GLCD, COUNTS]
#: reactions that enter the GLCDpp-unavailable union between C = 15 and C = 16
ENTERING_AT_16 = {'EDD', 'EDA', 'PFK', 'FBA', 'PYK', 'G6PDH2r', 'PGL', 'NADTRHD'}

CONTEXT = {'native': ('GLCDpp available', CENSUS_COLORS['glcd_available']),
           'glcd_unavailable': ('GLCDpp unavailable', CENSUS_COLORS['glcd_unavailable'])}

#: BiGG ID -> enzyme / reaction name.  Checked against the reaction names in
#: models/e_coli/iML1515/model.json (2026-10-08); GLCDpp's model name is "glucose
#: dehydrogenase (ubiquinone-8 as acceptor) (periplasm)", the PQQ-dependent
#: membrane enzyme encoded by gcd (b0124).
ENZYME = {
    'GLCDpp': 'glucose dehydrogenase (PQQ)',
    'ATPM': 'ATP maintenance demand',
    'ATPS4rpp': 'ATP synthase',
    'CYTBO3_4pp': 'cytochrome bo3 oxidase',
    'CYTBDpp': 'cytochrome bd oxidase',
    'GLCptspp': 'glucose PTS transport',
    'F6PA': 'fructose-6-phosphate aldolase',
    'LDH_D': 'D-lactate dehydrogenase',
    'EDD': '6-phosphogluconate dehydratase',
    'EDA': 'KDPG aldolase',
}
REACTIONS = list(ENZYME)
GREY_TEXT = '#4D4D4D'


def load():
    import copy

    data = copy.deepcopy(load_json(REPORT))
    assert data['qualification_passed']
    new = load_json(GLCD)
    # the minimum: the archived bracket 14-15 closes at 15
    m = new['minimum']
    assert m['closed'] and m['lower'] == m['upper'] == 15 and m['query']['qualified_negative']
    row = next(r for r in data['minima'] if r['context'] == 'glcd_unavailable')
    assert row['upper'] == m['upper'] and row['lower'] <= m['lower']
    row.update(lower=m['lower'], closed=True, _origin=GLCD)
    # the C = 16 union: closed by one qualified residual refutation
    u = new['union_C16']
    assert u['union_closed'] and u['a_minus'] == u['a_plus'] and u['absolute_ceiling'] == 16
    assert len(u['queries']) == 1 and u['queries'][0]['qualified_negative']
    t16 = next(r for r in data['targets']
               if r['context'] == 'glcd_unavailable' and r['absolute_ceiling'] == 16)
    t15 = next(r for r in data['targets']
               if r['context'] == 'glcd_unavailable' and r['absolute_ceiling'] == 15)
    assert set(t16['participants']) <= set(u['a_minus'])
    assert set(u['a_minus']) <= set(t16['participants']) | set(t16['unresolved'])
    assert t15['closed'] and set(t15['participants']) <= set(u['a_minus'])
    assert set(u['a_minus']) - set(t15['participants']) == ENTERING_AT_16
    t16.update(participants=list(u['a_minus']), unresolved=[], closed=True,
               inner_size=len(u['a_minus']), outer_size=len(u['a_plus']), _origin=GLCD)
    # GLCDpp available, C = 15 and 16: closed by qualified exhaustive enumeration
    native = load_json(COUNTS)['families']['ecoli_native']['ceilings']
    loss = {}
    for c in (15, 16):
        rec = native[str(c)]
        assert rec['exhaustive'] and rec['exhaustion_qualified'], c
        union = set(rec['union'])
        t = next(r for r in data['targets']
                 if r['context'] == 'native' and r['absolute_ceiling'] == c)
        assert set(t['participants']) <= union <= set(t['participants']) | set(t['unresolved'])
        t.update(participants=sorted(union), unresolved=[], closed=True,
                 inner_size=len(union), outer_size=len(union), _origin=COUNTS)
        g = next(r for r in data['targets']
                 if r['context'] == 'glcd_unavailable' and r['absolute_ceiling'] == c)
        assert g['closed'] and set(g['participants']) <= union
        loss[c] = len(union - set(g['participants']))
    data['_loss'] = loss
    return data


def source(ctx, label, x, y, measure, origin=REPORT):
    ctx.src.src(ctx.panel, label, x, y, measure, rel(origin))


def _ordered_targets(data):
    order = {'native': 0, 'glcd_unavailable': 1}
    return sorted(data['targets'], key=lambda r: (order[r['context']], r['absolute_ceiling']))


# ---------------------------------------------------------------------------
def minima(ax, ctx):
    ctx.title = 'Minimum network size'
    rows = ctx.data['minima']
    for y, row in enumerate(rows):
        low, high = row['lower'], row['upper']
        label, color = CONTEXT[row['context']]
        draw_bound(ax, y, low, high, color=color, closed=row['closed'],
                   lo_marker='|', hi_marker='o', band=0.42)
        txt = str(low) if row['closed'] else f'{low}–{high}'
        ax.text(high + 0.55, y, txt, va='center', fontsize=PT.BODY)
        source(ctx, row['context'], low, high, 'exact_cardinality_bounds',
               row.get('_origin', REPORT))
    ax.set_yticks(range(len(rows)), [CONTEXT[r['context']][0] for r in rows])
    ax.set(xlim=(8, 18), ylim=(len(rows) - 0.4, -0.6))
    ax.set_xticks([8, 10, 12, 14, 16, 18])
    ax.set_xlabel('active counted reactions')
    style_axes(ax, grid_x=True)
    ax.tick_params(axis='y', length=0)
    # one legend for the bound grammar of panels a and b (only marks in use)
    open_any = (any(not r['closed'] for r in rows)
                or any(not r['closed'] for r in ctx.data['targets']))
    handles = [
        Line2D([], [], ls='none', marker='s', ms=5.5, color='#9E9E9E', mec=INK,
               mew=0.5, label='closed: bounds equal'),
        Line2D([], [], ls='none', marker='o', ms=5.5, color='#9E9E9E', mec=INK,
               mew=0.5, label='from an accepted network'),
        Line2D([], [], ls='none', marker='|', ms=7.5, color=INK, mew=1.2,
               label='from a checked refutation'),
        mpatches.Patch(fc=UNRESOLVED_FILL, ec=OUTLINE, lw=0.5, label='unresolved'),
    ]
    if not open_any:
        handles = [Line2D([], [], ls='none', marker='s', ms=5.5, color='#9E9E9E',
                          mec=INK, mew=0.5,
                          label='exact')]
    ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(-0.62, -0.62),
              frameon=False, fontsize=PT.BODY, ncol=2, handletextpad=0.4,
              columnspacing=1.2, labelspacing=0.45, borderaxespad=0.0)


def unions(ax, ctx):
    ctx.title = 'Combined reaction sets'
    rows = _ordered_targets(ctx.data)
    ys, labels = [], []
    y = 0.0
    previous = None
    for row in rows:
        if row['context'] != previous:
            name, color = CONTEXT[row['context']]
            ax.plot(2, y, 's', ms=6.5, color=color, mec='none')
            ax.text(7, y, name, ha='left', va='center', fontsize=PT.BODY,
                    fontweight='bold', color=INK)
            y += 1.0
            previous = row['context']
        _, color = CONTEXT[row['context']]
        lo, hi = row['inner_size'], row['outer_size']
        draw_bound(ax, y, lo, hi, color=color, closed=row['closed'], band=0.46)
        if row['empty_family']:
            label = 'infeasible'
        else:
            label = str(lo) if row['closed'] else f'{lo}–{hi}'
        ax.text((lo if row['closed'] else hi) + 5, y, label, va='center',
                fontsize=PT.BODY)
        ys.append(y)
        labels.append(f"C = {row['absolute_ceiling']}")
        source(ctx, row['context'] + f"/C={row['absolute_ceiling']}", lo, hi,
               'curated_union_size_bounds', row.get('_origin', REPORT))
        y += 1.0
    ax.set_yticks(ys, labels)
    loss = ctx.data['_loss']
    for c, n in loss.items():
        source(ctx, f'loss_without_GLCDpp/C={c}', c, n, '|N(C) minus G(C)|', COUNTS)
    xmax = max(r['outer_size'] for r in rows)
    ax.set(xlim=(-2, max(78, xmax * 1.3)), ylim=(y - 0.4, -0.6))
    ax.set_xticks([0, 20, 40, 60] if xmax < 70 else [0, 50, 100, 150])
    ax.set_xlabel('participating reactions')
    style_axes(ax, grid_x=True)
    ax.tick_params(axis='y', length=0)


def participation(ax, ctx):
    ctx.title = 'Reaction participation'
    targets = _ordered_targets(ctx.data)
    n_r, n_t = len(REACTIONS), len(targets)
    for x, r in enumerate(targets):
        for yy, j in enumerate(REACTIONS):
            if r['empty_family']:
                state, sym = 'empty', ''
            elif j in r['participants']:
                state, sym = 'witnessed', '+'
            elif j in r['unresolved']:
                state, sym = 'unresolved', '?'
            else:
                state, sym = 'excluded', '–'
            state_cell(ax, x, yy, state, text=sym, fontsize=PT.BODY + 1,
                       w=0.92, h=0.84)
            v = {'witnessed': 1, 'unresolved': 2}.get(state, 0)
            source(ctx, r['context'] + '/C' + str(r['absolute_ceiling']) + '/' + j,
                   v, r['absolute_ceiling'], 'union_membership_status',
                   r.get('_origin', REPORT))
    # empty families: one hatched block per run of adjacent columns
    empty = [i for i, r in enumerate(targets) if r['empty_family']]
    runs = []
    for i in empty:
        if runs and i == runs[-1][-1] + 1:
            runs[-1].append(i)
        else:
            runs.append([i])
    for run in runs:
        x0, x1 = run[0] - 0.46, run[-1] + 0.46
        ax.add_patch(mpatches.Rectangle((x0, -0.42), x1 - x0, n_r - 0.16,
                                        fc='#FFFFFF', ec='#B5B5B5', lw=0.5,
                                        hatch='////', zorder=4))
        ax.text((x0 + x1) / 2, (n_r - 1) / 2, 'infeasible', ha='center',
                va='center', fontsize=PT.BODY, color=INK, zorder=5,
                linespacing=1.15, bbox=dict(fc='#FFFFFF', ec='none', pad=1.2))
    # headers: context bars and ceilings
    for ctx_key, (name, color) in CONTEXT.items():
        xs = [i for i, r in enumerate(targets) if r['context'] == ctx_key]
        x0, x1 = min(xs) - 0.46, max(xs) + 0.46
        ax.add_patch(mpatches.Rectangle((x0, -2.35), x1 - x0, 0.85, fc=color,
                                        ec='none', clip_on=False))
        ax.text((x0 + x1) / 2, -1.925, name, ha='center', va='center',
                fontsize=PT.BODY, color=INK)
    for x, r in enumerate(targets):
        ax.text(x, -1.0, str(r['absolute_ceiling']), ha='center', va='center',
                fontsize=PT.BODY)
    ax.text(-0.62, -1.0, 'size limit C', ha='right', va='center', fontsize=PT.BODY,
            color=GREY_TEXT)
    # row labels: BiGG ID and enzyme
    for yy, j in enumerate(REACTIONS):
        ax.text(-0.62, yy, j, ha='right', va='center', fontsize=PT.BODY,
                fontweight='bold' if j in ('EDD', 'EDA') else 'normal')
        ax.text(-2.75, yy, ENZYME[j], ha='right', va='center', fontsize=PT.BODY,
                color=GREY_TEXT)
    # the ED exclusion -> participation, in both contexts
    rows_ed = [REACTIONS.index('EDD'), REACTIONS.index('EDA')]
    for ctx_key in CONTEXT:
        cols = [i for i, r in enumerate(targets)
                if r['context'] == ctx_key and r['absolute_ceiling'] in (15, 16)]
        by_c = {r['absolute_ceiling']: r for r in targets if r['context'] == ctx_key}
        assert not ({'EDD', 'EDA'} & set(by_c[15]['participants']))
        assert by_c[15]['closed'] and {'EDD', 'EDA'} <= set(by_c[16]['participants'])
        ax.add_patch(mpatches.Rectangle((min(cols) - 0.5, min(rows_ed) - 0.5),
                                        len(cols), len(rows_ed), fc='none', ec=INK,
                                        lw=1.6, zorder=6, clip_on=False))
    ax.set_xlim(-0.5, n_t - 0.5)
    ax.set_ylim(n_r - 0.5, -0.5)
    ax.axis('off')
    handles = [mpatches.Patch(fc=CENSUS_STATES['witnessed']['fc'], ec='none',
                              label='+  confirmed'),
               mpatches.Patch(fc=CENSUS_STATES['excluded']['fc'], ec=OUTLINE, lw=0.5,
                              label='–  excluded')]
    if any(r['unresolved'] and set(r['unresolved']) & set(REACTIONS) for r in targets):
        handles.append(mpatches.Patch(fc=UNRESOLVED_FILL, ec=OUTLINE, lw=0.5,
                                      label='?  unresolved'))
    handles.append(mpatches.Patch(fc='#FFFFFF', ec='#B5B5B5', lw=0.5, hatch='////',
                                  label='infeasible'))
    ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(1.02, 1.0),
              ncol=1, frameon=False, fontsize=PT.BODY, handletextpad=0.4,
              columnspacing=1.1, borderaxespad=0.0, handlelength=1.4)


def proof_cost(ax, ctx):
    ctx.title = 'Solving and proof checking'
    kinds = [('exact_biology_20261004b', 'o', 'original formulation'),
             ('exact_biology_reduced_20261004b', 's', 'equivalent formulation'),
             ('exact_proof_extension_20261004b', '^', 'proof recheck')]
    dark = '#4D4D4D'
    for phase, marker, _ in kinds:
        for row in ctx.data['query_costs']:
            if row['phase'] != phase or not row['checker_sec']:
                continue
            x, y = row['solver_sec'] or row['preserved_solver_sec'], row['checker_sec']
            q = row['qualified_negative']
            ax.plot(x, y, marker, ms=5.0, color=dark, mfc=dark if q else 'white',
                    mec=dark, mew=0.8, zorder=3)
            source(ctx, phase + '/' + row['key'], x, y, 'solver_and_external_checker_sec')
    ax.plot([0.05, 1000], [0.05, 1000], ls=(0, (4, 2)), lw=0.7, color='#9E9E9E',
            zorder=1)
    ax.set(xscale='log', yscale='log', xlim=(0.1, 300), ylim=(0.2, 600))
    plain = FuncFormatter(lambda v, _: f'{v:g}')
    ax.set_xticks([0.1, 1, 10, 100])
    ax.set_yticks([1, 10, 100])
    ax.xaxis.set_major_formatter(plain)
    ax.yaxis.set_major_formatter(plain)
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel('solver time (s)')
    ax.set_ylabel('proof-check time (s)')
    style_axes(ax)
    handles = [Line2D([], [], ls='none', marker=m, ms=5.0, color=dark, mfc=dark,
                      mec=dark, label=lab) for _, m, lab in kinds]
    ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(1.04, 1.0),
              frameon=False, fontsize=PT.BODY, handletextpad=0.4,
              labelspacing=0.5, borderaxespad=0.0)


PANELS = {'minima': minima, 'unions': unions, 'participation': participation,
          'proof_cost': proof_cost}
