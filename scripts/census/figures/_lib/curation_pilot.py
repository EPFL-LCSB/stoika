"""Model-curation pilot: certified corrections, exact residual bypasses, blind test, proof cost.

Panels (figure number and letters come from the manifest):

    case_outcomes    six cases x {qualified minimum k*, pre-registered correction,
                     first-found (FBA-traced) fix, published single fix,
                     wild-type growth after the correction}
    residual_routes  the three exact residual bypasses, as reaction lists
    heldout_null     blind held-out test of the P. putida carAB correction: delta MCC
                     against 1,000 random edits
    proof_cost       the qualified k*-1 refutations: Z3 decision, cvc5 solve, cvc5
                     process including proof export, Ethos check; proof size

Evidence (read only): ``results/census/curation_pilot/`` --
``summarize/summary.json``, ``heldout/eval/decision_condition4.json``,
``heldout/eval/summary_blind.json``, ``heldout/eval/putida_model_blind_random/
results.json`` and the proB cvc5 retry log.  Every number drawn is read from
these files; the few names and pathway words in the labels are asserted against
them.  States use ``_lib.kit.CENSUS_STATES``: dark = a network remains
(witnessed), light = no network of any size (certified), yellow = not qualified.
"""
from fractions import Fraction
import math

import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, NullFormatter

from _lib.kit import (INK, PT, evidence, load_json, rel, state_cell, style_axes)

ROOT = ('curation_pilot',)
SUMMARY = evidence(*ROOT, 'summarize', 'summary.json')
DECISION = evidence(*ROOT, 'heldout', 'eval', 'decision_condition4.json')
BLIND = evidence(*ROOT, 'heldout', 'eval', 'summary_blind.json')
NULL = evidence(*ROOT, 'heldout', 'eval', 'putida_model_blind_random', 'results.json')
PROB_LOG = evidence(*ROOT, 'minimum-retry', 'pp_proB', 'logs', 'min_refute_C21_retry_cvc5.log')
SOURCES = [SUMMARY, DECISION, BLIND, NULL, PROB_LOG]

GREY_TEXT = '#4D4D4D'

#: (case key, row label, pre-registered correction, its short description)
CASES = [
    ('ec_gpsA', 'E. coli gpsA', 'GLYK_off_on_glucose', 'GLYK off on glucose'),
    ('ec_folD', 'E. coli folD', 'FTHFLi_off_GARFT_forward', 'FTHFLi off, GARFT forward'),
    ('ec_prs', 'E. coli prs', 'R1PK_off', 'R1PK off'),
    ('ec_carAcarB', 'E. coli carA/carB', 'CBMKr_catabolic_OXAMTC_off',
     'control; CBMKr catabolic, OXAMTC off'),
    ('pp_carAB', 'P. putida carAB', 'CBMKr_catabolic', 'CBMKr catabolic'),
    ('pp_proB', 'P. putida proB', 'ORNCD_off', 'ORNCD off'),
]
#: the published single fix tested for the control case (Orth and Palsson 2012)
PUBLISHED_FIX = {'ec_carAcarB': 'CBMKr_catabolic_only'}

#: the three residual bypasses of panel b: (case, family group, family, header,
#: reactions set in bold -- each must be in the residual)
ROUTES = [
    ('ec_folD', 'counterfactual', 'mutant+counterfactual',
     ('E. coli folD', ' · first-found fix · {n} reactions, via methylglyoxal'), {'MGSA', 'FTHFLi'}),
    ('pp_proB', 'corrected', 'mutant+ORNCD_off',
     ('P. putida proB', ' · literature fix, ORNCD off · {n} reactions, via NACODA'), {'NACODA'}),
    ('ec_carAcarB', 'corrected', 'mutant+CBMKr_catabolic_only',
     ('E. coli carA/carB', ' · published fix, CBMKr catabolic only · {n} reactions, via '
      'OXAMTC and allantoin'), {'OXAMTC', 'ALLTN', 'URIC'}),
]


def load():
    s = load_json(SUMMARY)
    dec = load_json(DECISION)
    for key, _, corr, _ in CASES:
        assert key in s['cases'], key
        assert dec['cases'][key]['primary'] == corr, (key, dec['cases'][key]['primary'])
    log = PROB_LOG.read_text(errors='replace')
    assert 'bad_alloc' in log
    blind = load_json(BLIND)
    pub = [r for r in blind['rows'] if r['case'] == 'ec_carAcarB'
           and r['edit_set'] == PUBLISHED_FIX['ec_carAcarB']]
    assert pub and pub[0]['role'] == 'published_single_fix'
    null = load_json(NULL)
    assert null['n_conditions'] == 96 and null['n_labelled_pairs'] == 107974
    return {'summary': s, 'decision': dec, 'blind': blind, 'null': null}


def record(ctx, label, x, y, measure, origin=SUMMARY, **extra):
    ctx.src.src(ctx.panel, label, x, y, measure, rel(origin), **extra)


# ---------------------------------------------------------------------------
def _value_cell(ax, x, y, text, fontsize=PT.BODY):
    """A plain value (no evidence state): white cell, light outline."""
    ax.add_patch(mpatches.Rectangle((x - 0.47, y - 0.43), 0.94, 0.86, fc='#FFFFFF',
                                    ec='#BDBDBD', lw=0.6))
    ax.text(x, y, text, ha='center', va='center', fontsize=fontsize, color=INK)


def _k_star(case):
    retry = case['minimum_retry']
    if retry.get('qualified_negative'):
        k = retry['k_star_exact']
        assert retry['k_star_bracket'] == [k, k] and case['budgets']['k_star'] == k
        return k, True
    upper = case['minimum']['k_star_upper_exact_witness']
    assert retry['k_star_exact'] is None and case['budgets']['k_star_bracket'][1] == upper
    return upper, False


def _fix_outcome(rec):
    """('excluded' | 'witnessed', text, residual size or None) for one fixed family."""
    out = rec['outcome']
    if out == 'task_infeasible_at_every_budget':
        certs = ' '.join(rec['certificates'])
        assert 'Farkas' in certs and 'Ethos' in certs
        assert rec['base_task']['verdict'] == 'qualified_unsat'
        return 'excluded', 'no network\nof any size', None
    n = rec['residual_witness_size']
    assert n and all(len(set(sup)) == n for sup in rec['residual_supports'])
    assert rec['residual_exactify']['verdict'] == 'sat'
    assert out == 'residual_bypass_within_budget' or out.endswith(f'size {n}'), out
    return 'witnessed', f'bypass of {n}\nreactions', n


def case_outcomes(ax, ctx):
    ctx.title = ('Certified corrections, and three fixes that leave an exact bypass')
    s = ctx.data['summary']['cases']
    cols = ['minimum k*', 'pre-registered\ncorrection', 'first-found fix\n(FBA-traced)',
            'published\nsingle fix', 'wild-type growth\nafter correction']
    highlight = []
    for yy, (key, label, corr, desc) in enumerate(CASES):
        c = s[key]
        ax.text(-0.62, yy - 0.16, label, ha='right', va='center', fontsize=PT.BODY,
                fontstyle='italic', fontweight='bold')     # species and gene names
        ax.text(-0.62, yy + 0.2, desc, ha='right', va='center', fontsize=PT.BODY,
                color=GREY_TEXT)
        # minimum
        k, qualified = _k_star(c)
        if qualified:
            _value_cell(ax, 0, yy, str(k), fontsize=PT.BODY + 1)
        else:
            state_cell(ax, 0, yy, 'unresolved', text=f'≤ {k}\n(not qualified)')
        record(ctx, f'{key}/k*', k, int(qualified), 'qualified minimum (or upper bound)')
        # pre-registered correction
        st, txt, n = _fix_outcome(c['corrected']['mutant+' + corr])
        state_cell(ax, 1, yy, st, text=txt)
        if n:
            highlight.append((1, yy))
        record(ctx, f'{key}/correction', st, n, 'pre-registered correction outcome')
        # first-found fix
        st, txt, n = _fix_outcome(c['counterfactual']['mutant+counterfactual'])
        state_cell(ax, 2, yy, st, text=txt)
        if n and key == 'ec_folD':
            highlight.append((2, yy))
        record(ctx, f'{key}/first_found', st, n, 'first-found fix outcome')
        # published single fix
        if key in PUBLISHED_FIX:
            st, txt, n = _fix_outcome(c['corrected']['mutant+' + PUBLISHED_FIX[key]])
            state_cell(ax, 3, yy, st, text=txt)
            if n:
                highlight.append((3, yy))
            record(ctx, f'{key}/published', st, n, 'published single fix outcome')
        else:
            ax.text(3, yy, '—', ha='center', va='center', fontsize=PT.BODY + 1,
                    color=GREY_TEXT)
        # exact wild-type growth after the correction
        w = c['wildtype']
        before = Fraction(w['wildtype']['growth_exact_signfixed']['exact_growth_lower_bound'])
        after = Fraction(w['wildtype+' + corr]['growth_exact_signfixed']['exact_growth_lower_bound'])
        txt = f'≥ {float(after):.3f}\n' + ('(unchanged)' if after == before
                                            else f'(was ≥ {float(before):.3f})')
        _value_cell(ax, 4, yy, txt)
        record(ctx, f'{key}/growth', float(after), float(before),
               'exact wild-type growth lower bound after / before')
    for x, y in highlight:
        ax.add_patch(mpatches.Rectangle((x - 0.5, y - 0.47), 1.0, 0.94, fc='none',
                                        ec=INK, lw=1.8, zorder=6))
    assert len(highlight) == 3, highlight
    for x, name in enumerate(cols):
        ax.text(x, -0.62, name, ha='center', va='bottom', fontsize=PT.BODY,
                fontweight='bold', linespacing=1.1)
    ax.set(xlim=(-0.5, len(cols) - 0.5), ylim=(len(CASES) - 0.5, -0.5))
    ax.axis('off')


# ---------------------------------------------------------------------------
def _flow(ax, x0, y_top, width, items, bold, fontsize, line_h):
    """Lay out words left to right, wrapping at ``width`` (axes data = mm)."""
    renderer = ax.figure.canvas.get_renderer()
    inv = ax.transData.inverted()
    x, y = x0, y_top
    for word in items:
        t = ax.text(x, y, word, ha='left', va='top', fontsize=fontsize,
                    fontweight='bold' if word in bold else 'normal')
        bb = t.get_window_extent(renderer)
        (wx0, _), (wx1, _) = inv.transform([(bb.x0, bb.y0), (bb.x1, bb.y1)])
        w = wx1 - wx0
        if x > x0 and x + w > x0 + width:
            x, y = x0, y - line_h
            t.set_position((x, y))
        x += w + 2.2
    return y - line_h


def residual_routes(ax, ctx):
    ctx.title = 'The three exact residual bypasses (bold: reactions named in the text)'
    from _lib.kit import mm_axes
    w, h = mm_axes(ax)
    s = ctx.data['summary']['cases']
    y = h - 0.5
    for key, group, fam, header, bold in ROUTES:
        rec = s[key][group][fam]
        sup = sorted(rec['residual_supports'][0])
        assert all(sorted(x) == sup for x in rec['residual_supports'])
        assert bold <= set(sup), (key, bold - set(sup))
        n = len(sup)
        assert n == rec['residual_witness_size']
        name, rest = header
        t = ax.text(0, y, name, ha='left', va='top', fontsize=PT.BODY, fontweight='bold',
                    fontstyle='italic', color=INK)
        renderer = ax.figure.canvas.get_renderer()
        bb = t.get_window_extent(renderer)
        x_end = ax.transData.inverted().transform((bb.x1, bb.y0))[0]
        ax.text(x_end, y, rest.format(n=n), ha='left', va='top', fontsize=PT.BODY,
                fontweight='bold', color=INK)
        y = _flow(ax, 3.0, y - 4.4, w - 3.0, sup, bold, PT.BODY, 3.9) - 1.6
        record(ctx, f'{key}/{fam}', n, ' '.join(sup), 'exact residual bypass support')


# ---------------------------------------------------------------------------
def heldout_null(ax, ctx):
    ctx.title = r'Blind held-out test of the $\mathit{P.}$ $\mathit{putida}$ $\mathit{carAB}$ correction'
    r = ctx.data['null']['cases']['pp_carAB']
    rc = r['random_control']
    null = [x['delta_MCC'] for x in rc['null']]
    assert len(null) == rc['n_accepted'] == 1000
    # every random edit is one single-reaction direction restriction, like the correction
    assert all(len(x['edits']) == 1 and x['edits'][0]['type'].startswith('restrict_')
               for x in rc['null'])
    assert len(r['edit_sets']['CBMKr_catabolic']['edits']) == 1
    obs = rc['observed_delta_MCC']
    dec = ctx.data['decision']['cases']['pp_carAB']
    assert math.isclose(dec['delta_MCC'], obs)
    assert sum(v >= obs for v in null) == rc['n_random_ge_observed'] == 0
    fixed, new_fl = dec['FPV_fixed'], dec['new_false_lethals_all']
    assert dec['new_false_lethals_robust'] == 0 and new_fl == 0
    p_holm = ctx.data['decision']['p_holm']['pp_carAB']
    row = next(x for x in ctx.data['blind']['rows']
               if x['case'] == 'pp_carAB' and x['role'] == 'primary')
    lo, hi, width = -0.08, 0.03, 0.0025
    edges = [lo + i * width for i in range(int(round((hi - lo) / width)) + 1)]
    shown = [v for v in null if lo <= v < hi]
    ax.hist(shown, bins=edges, color='#9E9E9E', edgecolor='#FFFFFF', lw=0.3)
    ax.set_yscale('log')
    ax.axvline(obs, color=INK, lw=1.4)
    ax.text(obs - 0.0015, 600, f'correction\n+{obs:.4f}', ha='right', va='top',
            fontsize=PT.BODY, linespacing=1.1)
    below = sum(v < lo for v in null)
    ax.text(lo + 0.001, 600, f'{below} random edits\nbelow {lo:g} not shown',
            ha='left', va='top', fontsize=PT.BODY, color=GREY_TEXT, linespacing=1.1)
    ax.text(-0.15, -0.40, f'{fixed} false-viability pairs fixed, {new_fl} new false lethals;\n'
            f'{row["n_pairs"]:,} blind pairs; above all {len(null):,} random edits;\n'
            f'Holm-adjusted p = {p_holm:.3f}', transform=ax.transAxes, ha='left',
            va='top', fontsize=PT.BODY, linespacing=1.15)
    record(ctx, 'observed', obs, fixed, 'delta MCC / false-viability pairs fixed', NULL,
           new_false_lethals=new_fl, p_holm=round(p_holm, 4))
    for i, v in enumerate(null):
        record(ctx, f'null_{i}', round(v, 6), None, 'random-edit delta MCC', NULL)
    ax.set(xlim=(lo, hi), ylim=(0.7, 1500))
    ax.set_xticks([-0.08, -0.06, -0.04, -0.02, 0.0, 0.02])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:+.2f}' if v else '0'))
    ax.set_yticks([1, 10, 100, 1000], ['1', '10', '100', '1,000'])
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel('ΔMCC on the blind set')
    ax.set_ylabel('random edits')
    style_axes(ax)


# ---------------------------------------------------------------------------
_STAGES = [
    ('z3_native_sec', 'Z3 decision', 'o', 'white'),
    ('cvc5_native_sec', 'cvc5 solve', 'o', '#4D4D4D'),
    ('wall_sec', 'cvc5 incl. proof export', 's', '#4D4D4D'),
    ('ethos_wall_sec', 'Ethos proof check', '^', '#9E9E9E'),
]


def proof_cost(ax, ctx):
    ctx.title = 'Proof export, not solving, sets the cost'
    s = ctx.data['summary']['cases']
    rows = [(key, label) for key, label, _, _ in CASES]
    for yy, (key, label) in enumerate(rows):
        q = s[key]['minimum_retry']['query']
        k, qualified = _k_star(s[key])
        if qualified:
            assert q['verdict'] == 'qualified_unsat' and q['ethos'] == 'correct'
            for field, _, marker, fc in _STAGES:
                ax.plot(q[field], yy, marker, ms=5.5, mfc=fc, mec=INK, mew=0.7, zorder=3)
            ax.plot([q['z3_native_sec'], q['wall_sec']], [yy, yy], color='#BDBDBD',
                    lw=0.8, zorder=1)
            mb = q['proof_bytes'] / 1e6
            ax.text(1.02, yy, f'{mb:.0f} MB', transform=ax.get_yaxis_transform(),
                    ha='left', va='center', fontsize=PT.BODY)
            record(ctx, key, q['cvc5_native_sec'], q['wall_sec'],
                   'cvc5 solve / process seconds (k*-1 refutation)',
                   z3_sec=round(q['z3_native_sec'], 1), ethos_sec=round(q['ethos_wall_sec'], 1),
                   proof_mb=round(mb, 1))
        else:
            assert q['z3'] == 'unsat' and q['cvc5'] == 'worker_error'
            ax.plot(q['z3_native_sec'], yy, 'o', ms=5.5, mfc='white', mec=INK, mew=0.7)
            ax.text(q['z3_native_sec'] * 1.6, yy, 'cvc5 out of memory (40 GB)',
                    ha='left', va='center', fontsize=PT.BODY, color=GREY_TEXT)
            record(ctx, key, q['z3_native_sec'], None, 'Z3 decision only; cvc5 bad_alloc',
                   PROB_LOG)
    ax.set_yticks(range(len(rows)), [lab for _, lab in rows])
    for tick in ax.get_yticklabels():
        tick.set_fontstyle('italic')
    ax.invert_yaxis()
    ax.set_xscale('log')
    ax.set(xlim=(10, 60000))
    ax.set_xticks([10, 100, 1000, 10000], ['10', '100', '1,000', '10,000'])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel('seconds (log scale)')
    style_axes(ax, grid_x=True)
    ax.tick_params(axis='y', length=0)
    ax.text(1.02, -0.75, 'proof', transform=ax.get_yaxis_transform(), ha='left',
            va='center', fontsize=PT.BODY, color=GREY_TEXT)
    handles = [Line2D([], [], ls='none', marker=m, ms=5.5, mfc=fc, mec=INK, mew=0.7,
                      label=lab) for _, lab, m, fc in _STAGES]
    ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(-0.08, -0.33),
              ncol=1, frameon=False, fontsize=PT.BODY, handletextpad=0.3,
              columnspacing=1.0, labelspacing=0.35, borderaxespad=0.0)


PANELS = {'case_outcomes': case_outcomes, 'residual_routes': residual_routes,
          'heldout_null': heldout_null, 'proof_cost': proof_cost}
