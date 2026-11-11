"""Task, budget and full-model scope in the independent P. putida application.

Panels (letters come from the manifest):

    task_minima           resolved minimum network sizes, two tasks x FBA/loopless
    full_model_witnesses  EDD-free witnesses in the unrestricted native model
    edd_decisions         EDD classification per task, layer and budget, in words;
                          archived decisions plus the EDD-absent export queries
                          (C = 24-30) of the 2026-10-08 follow-up

The union-versus-budget series that this module drew until 2026-10-08 is now
drawn, for every C = 10..24, by ``maintenance_alternatives.py``.

Colours follow ``_lib.kit.CENSUS_COLORS`` (blue FBA, green loopless);
evidence states use ``CENSUS_STATES`` (grey ramp, yellow = open).
"""
import matplotlib.patches as mpatches

from _lib.kit import (CENSUS_COLORS, CENSUS_STATES, PT,
                         draw_bound, evidence, load_json, rel, state_cell,
                         style_axes)

REPORT = evidence('maintenance_summary', 'summary.json')
FOLLOWUP = evidence('soundness_followup', 'summary.json')
SERIES = evidence('ceiling_series', 'summary.json')
SOURCES = [REPORT, FOLLOWUP, SERIES]
LAYER = {'fba': ('FBA', CENSUS_COLORS['fba']),
         'loopless': ('loopless', CENSUS_COLORS['loopless'])}
TASK = {'maintenance': 'ATP maintenance', 'pyruvate_export': 'pyruvate export'}
FLOORS = (1e-7, 1e-6)
SHOWN_FLOOR = 1e-7
GREY_TEXT = '#4D4D4D'
NEUTRAL = '#6E6E6E'


def load():
    report = load_json(REPORT)
    assert report['qualification_passed'] and report['all_ledgers_closed']
    followup, series = load_json(FOLLOWUP), load_json(SERIES)
    assert followup['incident'] is False and series['all_ceilings_closed']
    report = dict(report)
    report['_followup'], report['_series'] = followup, series
    return report


def record(ctx, label, x, y, measure, origin=REPORT, **extra):
    ctx.src.src(ctx.panel, label, x, y, measure, rel(origin), **extra)


# ---------------------------------------------------------------------------
def task_minima(ax, ctx):
    ctx.title = 'Minimum subnetwork size'
    rows = [r for r in ctx.data['minima'] if r['epsilon'] == SHOWN_FLOOR]
    other = {(r['context']): r for r in ctx.data['minima'] if r['epsilon'] != SHOWN_FLOOR}
    labels = []
    for y, r in enumerate(rows):
        lo, hi = r['minimum_lower'], r['minimum_upper']
        twin = other[r['context']]
        assert (twin['minimum_lower'], twin['minimum_upper'],
                twin['qualified_minimum']) == (lo, hi, r['qualified_minimum']), \
            'the 1e-6 minimum differs; panel a would need both floors'
        _, color = LAYER[r['layer']]
        closed = bool(r['qualified_minimum']) and lo == hi
        draw_bound(ax, y, lo, hi, color=color, closed=closed, lo_marker='|',
                   hi_marker='o', ms=6.0)
        ax.text((hi if hi is not None else lo) + 0.9, y,
                str(lo) if closed else f'{lo}–{hi}', fontsize=PT.BODY, va='center')
        labels.append(f"{TASK[r['task']]}, {LAYER[r['layer']][0]}")
        for eps in FLOORS:
            src = r if eps == SHOWN_FLOOR else twin
            record(ctx, f"{r['context']}/{eps}", src['minimum_lower'],
                   src['minimum_upper'], 'qualified_minimum_interval',
                   qualified=src['qualified_minimum'])
    ax.set_yticks(range(len(rows)), labels)
    ax.invert_yaxis()
    ax.set(xlim=(6, 26), ylim=(len(rows) - 0.5, -0.5))
    ax.set_xticks([10, 15, 20, 25])
    ax.set_xlabel('minimum active reactions')
    style_axes(ax, grid_x=True)
    ax.tick_params(axis='y', length=0)


# ---------------------------------------------------------------------------
_STATE = {'empty family': 'empty', 'excluded participant': 'excluded',
          'optional': 'optional', 'budget-required': 'required',
          'unresolved': 'unresolved'}
_WORD = {'empty': 'empty', 'excluded': 'excluded', 'optional': 'optional',
         'required': 'required', 'unresolved': 'open'}


#: budgets shown; 24 and 29 are separated by a gap (25-28 follow by nesting)
_EDD_CEILINGS = [16, 22, 23, 24, 29, 30]


def _export_edd_absent(ctx):
    """EDD-absent pyruvate-export queries inside the pool, per layer (floor 1e-7)."""
    out = {}
    for r in ctx.data['_followup']['B']:
        c = r['ceiling']
        if not c.startswith('C'):
            continue
        out.setdefault(r['layer'], {})[int(c[1:])] = r
    return out


def _classify_edd(ctx, name, c):
    """(state, basis) for EDD at budget c, from recorded evidence only.

    Archived classifications are used where they are decisive.  An archived
    'unresolved' and the budgets beyond the archive are decided by the
    follow-up EDD-absent queries: an EDD-free family that is empty (qualified
    refutation) at some C' >= c is empty at c (nesting), and an exact EDD-free
    point at C' <= c remains in the family at c.
    """
    task, layer = name.rsplit('_', 1)
    lookup = {(r['context'], r['absolute_ceiling'], r['epsilon']): r
              for r in ctx.data['decisions']}
    r = lookup.get((name, c, SHOWN_FLOOR))
    if r is not None and r['classification'] != 'unresolved':
        twin = lookup.get((name, c, 1e-6))
        assert twin is not None and twin['classification'] == r['classification'], \
            (name, c, 'floors differ')
        return _STATE[r['classification']], 'archived decision (identical at 1e-6)'
    if task != 'pyruvate_export':
        assert r is None, (name, c)
        return None, 'not queried'
    absent = _export_edd_absent(ctx)[layer]
    # EDD-containing networks exist from the first budget at which EDD was required
    required_from = min(rr['absolute_ceiling'] for rr in ctx.data['decisions']
                        if rr['context'] == name and rr['epsilon'] == SHOWN_FLOOR
                        and rr['classification'] == 'budget-required')
    assert c >= required_from
    neg = [cc for cc, rr in absent.items() if cc >= c and rr['label'] == 'qualified_negative']
    pos = [cc for cc, rr in absent.items() if cc <= c and rr['label'] == 'exact_point']
    assert not (neg and pos), (name, c, neg, pos)
    if neg:
        return 'required', f'EDD-free family refuted at C = {min(neg)} (nesting)'
    if pos:
        return 'optional', f'exact EDD-free point at C = {max(pos)}'
    return 'unresolved', 'no decisive evidence'


def edd_decisions(ax, ctx):
    ctx.title = 'EDD requirement'
    names = ['maintenance_fba', 'maintenance_loopless',
             'pyruvate_export_fba', 'pyruvate_export_loopless']
    series = {u['ceiling']: u for u in ctx.data['_series']['unions']}
    xs = {c: i + (0.35 if c >= 29 else 0.0) for i, c in enumerate(_EDD_CEILINGS)}
    used = set()
    for yy, name in enumerate(names):
        task, layer = name.rsplit('_', 1)
        ax.text(-0.62, yy, f'{TASK[task]}, {LAYER[layer][0]}', ha='right',
                va='center', fontsize=PT.BODY)
        for c in _EDD_CEILINGS:
            state, basis = _classify_edd(ctx, name, c)
            x = xs[c]
            if state is None:
                ax.text(x, yy, '—', ha='center', va='center', fontsize=PT.BODY + 1,
                        color=GREY_TEXT)
                record(ctx, f'{name}/C{c}', 'not queried', c, 'EDD_budget_classification')
                continue
            used.add(state)
            text = _WORD[state]
            if name == 'maintenance_fba' and c in series:
                u = series[c]
                assert u['closed'] and u['EDD_in_a_minus'] == (state != 'excluded')
            state_cell(ax, x, yy, state, text=text, w=0.95, h=0.88,
                       fontsize=PT.BODY + (0 if '\n' in text else 1),
                       weight='bold' if state == 'required' else 'normal')
            origin = REPORT if basis.startswith('archived') else FOLLOWUP
            record(ctx, f'{name}/C{c}', state, c, 'EDD_budget_classification',
                   origin=origin, basis=basis)
    for c in _EDD_CEILINGS:
        ax.text(xs[c], -0.62, f'C = {c}', ha='center', va='bottom', fontsize=PT.BODY + 1)
    ax.text((xs[24] + xs[29]) / 2, -0.62, '…', ha='center', va='bottom',
            fontsize=PT.BODY + 1)
    ax.axhline(1.5, color='#FFFFFF', lw=3.0)
    ax.set(xlim=(-0.5, xs[30] + 0.5), ylim=(len(names) - 0.5, -0.5))
    ax.axis('off')
    # definitions, below the matrix
    defs = [('required', 'required'), ('optional', 'optional'),
            ('excluded', 'excluded'), ('empty', 'infeasible'),
            ('unresolved', 'unresolved')]
    defs = [d for d in defs if d[0] in used]
    per_row = 3
    for i, (state, gloss) in enumerate(defs):
        x = -1.9 + (i % per_row) * 3.05
        y = len(names) - 0.5 + 0.55 + (i // per_row) * 0.62
        st = CENSUS_STATES[state]
        ax.add_patch(mpatches.Rectangle(
            (x, y - 0.2), 0.3, 0.4, fc=st['fc'], clip_on=False,
            ec='#B5B5B5' if state in ('empty', 'excluded', 'unresolved') else st['fc'],
            lw=0.5, hatch='////' if state == 'empty' else None))
        ax.text(x + 0.42, y, gloss, ha='left', va='center',
                fontsize=PT.BODY)
    i = len(defs)
    ax.text(-1.9 + (i % per_row) * 3.05 + 0.15, len(names) - 0.5 + 0.55 + (i // per_row) * 0.62,
            '—', ha='center', va='center', fontsize=PT.BODY + 1, color=GREY_TEXT)
    ax.text(-1.9 + (i % per_row) * 3.05 + 0.42, len(names) - 0.5 + 0.55 + (i // per_row) * 0.62,
            'not tested', ha='left', va='center', fontsize=PT.BODY)


# ---------------------------------------------------------------------------
def full_model_witnesses(ax, ctx):
    ctx.title = 'EDD-free subnetworks'
    labels = []
    y = 0
    for r in ctx.data['full_family_checks']:
        for layer in ['fba', 'loopless']:
            sizes = (r['fba_support_sizes'] if layer == 'fba'
                     else [w['support_size'] for w in r['loopless_certificates']])
            found = (r['fba_EDD_absent_witnessed'] if layer == 'fba'
                     else r['loopless_EDD_absent_witnessed'])
            labels.append(f"{TASK[r['task']]}, {LAYER[layer][0]}")
            if found:
                size = min(sizes)
                ax.barh(y, size, color=LAYER[layer][1], height=0.6)
                ax.text(size + 0.8, y, str(size), va='center', fontsize=PT.BODY)
            else:
                size = None
                ax.text(1.0, y, 'no accepted extension', va='center',
                        fontsize=PT.BODY)
            record(ctx, r['task'] + '/' + layer, int(found), size,
                   'full_native_EDD_free_witness_size')
            y += 1
    ax.set_yticks(range(y), labels)
    ax.invert_yaxis()
    ax.set(xlim=(0, 45))
    ax.set_xticks([0, 10, 20, 30, 40])
    ax.set_xlabel('EDD-free network size')
    style_axes(ax, grid_x=True)
    ax.tick_params(axis='y', length=0)


PANELS = {'task_minima': task_minima, 'edd_decisions': edd_decisions,
          'full_model_witnesses': full_model_witnesses}
