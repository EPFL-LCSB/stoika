#!/usr/bin/env python
"""CENSUS curation pilot, DESIGN phase: Pseudomonas putida KT2440 / iJN1462 probes.

Phase ``census_curation_pilot_design_20261030`` (putida part).  Quick, bounded
feasibility probes that support the candidate table of the pilot design.  They
are NUMERICAL (floating-point Gurobi), not certificates.

Probes per candidate genotype (Boolean GPR evaluation of the SBML fbc rules,
the listed locus tags false):

  (a) growth   FBA maximum biomass on the archived defined medium of the paper
               (frozen ``original_data`` of
               results/census/maintenance_application/frozen/maintenance_full_fba.json.gz:
               glucose uptake <= 10, CO2 and HCO3- uptake closed, ATPM [0.92, 0.92],
               flux cap 100).  Two biomass variants:
                 core2      BiomassKT2440_Core2 freed to [0, 100], archived medium unchanged;
                 wt3_pqqA   BiomassKT2440_WT3 freed to [0, 100] and sink_pqqA_kt_c restored
                            to its native SBML bounds [-1, 0] (the archived medium closes
                            it, which makes WT3 exactly zero).
  (b) task     precursor task: both biomass reactions [0, 0]; a demand DM_<X>
               (X -> nothing, uncounted) is added; LP maximum of DM_<X> in WT and
               mutant; the task is "DM_<X> >= REQUIREMENT".
  (c) kstar    minimum number of active counted reactions of the task (counted set =
               the paper's native counted universe of the bundle, 2,546 reactions: all
               reactions except biomass, EX_, DM_ and sink_), linear-activity MILP at
               eps = 1e-3: z = f + b, v >= eps f + lb b, v <= ub f - eps b, f + b <= 1.
               Each MILP is a separate OS process (subprocess, never fork) with a
               120 s time limit.

Gurobi: Threads 4, Presolve 0, NumericFocus 3, IntegralityFocus 1,
FeasibilityTol = OptimalityTol = IntFeasTol = 1e-9, MIPGap 0, MIPGapAbs 0.99
(objective is integral), Seed 0.

Outputs: results/census/curation_pilot_design/putida/ only.

Run:
  python scripts/census/pilot_design_putida.py prepare
  python scripts/census/pilot_design_putida.py growth
  python scripts/census/pilot_design_putida.py task
  python scripts/census/pilot_design_putida.py kstar-all [--jobs 4]
  python scripts/census/pilot_design_putida.py kstar --cand thrB --met thr__L_c --genotype mutant --atpm fixed
  python scripts/census/pilot_design_putida.py summarize
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / 'results/census/curation_pilot_design/putida'
PROBES = OUT / 'probes'
BUNDLE = REPO / 'results/census/maintenance_application/frozen/maintenance_full_fba.json.gz'
SBML = REPO / 'models/pseudomonas/iJN1462/model.xml'
PREPARED = OUT / 'prepared.json'
PHASE = 'census_curation_pilot_design_20261030_putida'

EPS = 1e-3
REQUIREMENT = 0.1          # mmol gDW-1 h-1 on DM_<X>
BIOMASS = ('BiomassKT2440_Core2', 'BiomassKT2440_WT3')
BIOMASS_UB = 100.0
MILP_SEC = 120
LP_PARAMS = {'Threads': 4, 'Presolve': 0, 'NumericFocus': 3, 'FeasibilityTol': 1e-9,
             'OptimalityTol': 1e-9, 'Seed': 0, 'Method': -1}
MILP_PARAMS = {**LP_PARAMS, 'IntegralityFocus': 1, 'IntFeasTol': 1e-9, 'MIPGap': 0.0,
               'MIPGapAbs': 0.99, 'TimeLimit': MILP_SEC}

# label -> (locus tags deleted, precursor metabolites for the task probes, role)
CANDIDATES = {
    'thrB': (['PP_0121'], ['thr__L_c'], 'candidate'),
    'hisA': (['PP_0292'], ['his__L_c'], 'candidate'),
    'hisI': (['PP_5014'], ['his__L_c'], 'candidate'),
    'proB': (['PP_0691'], ['pro__L_c'], 'candidate'),
    'metZ': (['PP_2001'], ['met__L_c'], 'candidate'),
    'ilvE': (['PP_3511'], ['ile__L_c', 'val__L_c', 'leu__L_c'], 'candidate'),
    'carAB': (['PP_4723', 'PP_4724'], ['cbp_c', 'arg__L_c', 'ump_c'], 'candidate'),
    'purN': (['PP_1664'], ['fgam_c', 'imp_c'], 'candidate'),
    'pycAB': (['PP_5346', 'PP_5347'], ['oaa_c'], 'candidate'),
    'tal': (['PP_2168'], ['e4p_c'], 'candidate'),
    'PP_4799': (['PP_4799'], [], 'growth_only'),
    # controls: the model is known to predict no growth (true negatives in Nogales 2020 Table S4)
    'ctrl_hisB': (['PP_0289'], [], 'control'),
    'ctrl_trpA': (['PP_0082'], [], 'control'),
    'ctrl_leuA': (['PP_1025'], [], 'control'),
}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(obj, indent=1, sort_keys=False))
    tmp.replace(path)


# ------------------------------------------------------------------ prepare

def gpr_alive(rule, off):
    if not rule.strip():
        return True
    tokens = []
    for t in rule.replace('(', ' ( ').replace(')', ' ) ').split():
        tokens.append(t if t in ('and', 'or', '(', ')') else ('False' if t in off else 'True'))
    return bool(eval(' '.join(tokens)))  # only True/False/and/or/parentheses reach eval


def prepare():
    import libsbml
    bundle = json.load(gzip.open(BUNDLE))
    base = bundle['original_data']
    doc = libsbml.readSBML(str(SBML))
    model = doc.getModel()
    fbc = model.getPlugin('fbc')
    gene_name = {fbc.getGeneProduct(i).getLabel(): fbc.getGeneProduct(i).getName()
                 for i in range(fbc.getNumGeneProducts())}
    gpr = {}
    for i in range(model.getNumReactions()):
        r = model.getReaction(i)
        ga = r.getPlugin('fbc').getGeneProductAssociation()
        gpr[r.getId()[2:]] = ga.getAssociation().toInfix() if ga else ''
    names = {v['name'] for v in base['variables']}
    if set(gpr) != names:
        raise RuntimeError('SBML reaction identities do not match the frozen bundle')
    rows = {c['name'] for c in base['constraints']}
    # KT2440 is the plasmid-free mt-2 derivative: the reconstruction also carries the 17
    # TOL-plasmid pWW0 genes; background 'kt2440' sets them false as well.
    plasmid = sorted(g for g in gene_name if not g.startswith('PP_'))
    plasmid_off = sorted(j for j, rule in gpr.items() if not gpr_alive(rule, set(plasmid)))
    cands = {}
    for label, (loci, mets, role) in CANDIDATES.items():
        for g in loci:
            if g not in gene_name:
                raise RuntimeError(f'{label}: locus {g} not in the SBML')
        off = sorted(j for j, rule in gpr.items() if not gpr_alive(rule, set(loci)))
        off_kt = sorted(j for j, rule in gpr.items() if not gpr_alive(rule, set(loci) | set(plasmid)))
        for m in mets:
            if 'stoich_' + m not in rows:
                raise RuntimeError(f'{label}: metabolite row stoich_{m} absent')
        cands[label] = {'loci': {g: gene_name[g] for g in loci}, 'reactions_off': off,
                        'reactions_off_kt2440': off_kt,
                        'gpr_off': {j: gpr[j] for j in off}, 'precursors': mets, 'role': role}
    counted = list(bundle['case']['counted'])
    out = {'phase': PHASE, 'bundle': str(BUNDLE.relative_to(REPO)), 'bundle_sha256': sha(BUNDLE),
           'sbml': str(SBML.relative_to(REPO)), 'sbml_sha256': sha(SBML),
           'base': 'original_data (untightened, unrestricted full FBA problem of the paper)',
           'base_digest_recorded': base['sha256'], 'n_variables': len(base['variables']),
           'n_rows': len(base['constraints']), 'n_counted': len(counted),
           'atpm_in_counted': 'ATPM' in counted, 'plasmid_genes': plasmid,
           'plasmid_reactions_off': plasmid_off, 'core_anchors': core_anchors(),
           'candidates': cands}
    write_json(PREPARED, out)
    for label, c in cands.items():
        print(label, c['loci'], '->', c['reactions_off'])


# ------------------------------------------------------------------ model

def build(changes=None, demand=None, objective=None, sense='max'):
    """Gurobi LP from the frozen original_data with bound changes and an optional demand."""
    import gurobipy as gp
    from gurobipy import GRB
    bundle = json.load(gzip.open(BUNDLE))
    base = bundle['original_data']
    env = gp.Env(empty=True)
    env.setParam('OutputFlag', 0)
    env.start()
    m = gp.Model('putida_pilot', env=env)
    for k, v in LP_PARAMS.items():
        m.setParam(k, v)
    bounds = {v['name']: [v['lb'], v['ub']] for v in base['variables']}
    for j, (lb, ub) in (changes or {}).items():
        bounds[j] = [lb, ub]
    x = {j: m.addVar(lb=lb, ub=ub, name=j) for j, (lb, ub) in bounds.items()}
    dm = None
    if demand:
        dm = m.addVar(lb=0.0, ub=BIOMASS_UB, name='DM_' + demand)
    for c in base['constraints']:
        expr = gp.LinExpr([(a, x[j]) for j, a in c['expression'].items()])
        if dm is not None and c['name'] == 'stoich_' + demand:
            expr.add(dm, -1.0)
        if c['lb'] == c['ub']:
            m.addLConstr(expr, GRB.EQUAL, c['lb'], name=c['name'])
        else:
            if c['lb'] is not None and c['lb'] > -GRB.INFINITY:
                m.addLConstr(expr, GRB.GREATER_EQUAL, c['lb'], name=c['name'] + '_lb')
            if c['ub'] is not None and c['ub'] < GRB.INFINITY:
                m.addLConstr(expr, GRB.LESS_EQUAL, c['ub'], name=c['name'] + '_ub')
    if objective is not None:
        target = dm if objective == 'DEMAND' else x[objective]
        m.setObjective(target, GRB.MAXIMIZE if sense == 'max' else GRB.MINIMIZE)
    m.update()
    return m, x, dm, env, bundle


def genotype_changes(label, genotype, background='model'):
    prep = json.loads(PREPARED.read_text())
    if genotype == 'wt':
        off = prep['plasmid_reactions_off'] if background == 'kt2440' else []
    else:
        key = 'reactions_off_kt2440' if background == 'kt2440' else 'reactions_off'
        off = prep['candidates'][label][key]
    return {j: [0.0, 0.0] for j in off}


def core_anchors():
    cfg = json.loads((REPO / 'configs/census/maintenance_application.json').read_text())
    return sorted(set(cfg['common_reaction_anchors']) | set(cfg['putida_reaction_anchors']))


def status_name(code):
    from gurobipy import GRB
    return {GRB.OPTIMAL: 'OPTIMAL', GRB.INFEASIBLE: 'INFEASIBLE', GRB.INF_OR_UNBD: 'INF_OR_UNBD',
            GRB.UNBOUNDED: 'UNBOUNDED', GRB.TIME_LIMIT: 'TIME_LIMIT',
            GRB.SUBOPTIMAL: 'SUBOPTIMAL', GRB.NUMERIC: 'NUMERIC'}.get(code, str(code))


# ------------------------------------------------------------------ (a) growth

def growth():
    prep = json.loads(PREPARED.read_text())
    variants = {
        'core2': ({'BiomassKT2440_Core2': [0.0, BIOMASS_UB]}, 'BiomassKT2440_Core2'),
        'wt3_pqqA': ({'BiomassKT2440_WT3': [0.0, BIOMASS_UB], 'sink_pqqA_kt_c': [-1.0, 0.0]},
                     'BiomassKT2440_WT3'),
    }
    res = {'probe': 'growth', 'label': 'NUMERICAL', 'params': LP_PARAMS, 'rows': []}
    for (vname, (vchg, obj)), background in [(kv, bg) for bg in ('model', 'kt2440') for kv in variants.items()]:
        for label in ['WT'] + list(prep['candidates']):
            chg = dict(vchg)
            chg.update(genotype_changes(label, 'wt' if label == 'WT' else 'mutant', background))
            t0 = time.time()
            m, x, _, env, _ = build(chg, objective=obj)
            m.optimize()
            st = status_name(m.Status)
            val = m.ObjVal if m.Status == 2 else None
            route = {}
            if m.Status == 2:
                route = {j: x[j].X for j in ('GLCtex', 'EDD', 'EDA', 'PGI', 'G6PDH2r', 'GND', 'PC', 'PPC',
                                             'CBPS', 'CBMKr', 'HSK', 'THRAr', 'TAL', 'GLU5K', 'ORNCD',
                                             'AHSERL2', 'SHSL2r', 'PRMICI', 'PRICIh', 'PRAMPC',
                                             'PRACHh', 'GARFT', 'GART', 'TALA', 'ILETA', 'ILEDHr',
                                             'VALTA', 'VALDHr', 'LEUTA', 'LEUDHr') if j in x}
            res['rows'].append({'variant': vname, 'background': background, 'genotype': label, 'objective': obj,
                                'status': st, 'growth': val, 'sec': round(time.time() - t0, 2),
                                'flux_readout': route})
            print(vname, background, label, st, val, flush=True)
            m.dispose()
            env.dispose()
    wt = {(r['variant'], r['background']): r['growth'] for r in res['rows'] if r['genotype'] == 'WT'}
    for r in res['rows']:
        w = wt[(r['variant'], r['background'])]
        r['ratio_to_wt'] = (r['growth'] / w) if (r['growth'] is not None and w) else None
    write_json(PROBES / 'growth.json', res)


# ------------------------------------------------------------------ (b) task

def task():
    prep = json.loads(PREPARED.read_text())
    res = {'probe': 'task', 'label': 'NUMERICAL', 'params': LP_PARAMS, 'requirement': REQUIREMENT,
           'setting': 'biomass [0,0]; DM_<X> maximised; archived medium; ATPM fixed [0.92,0.92] or ATPM [0,100]',
           'rows': []}
    for label, c in prep['candidates'].items():
        for met in c['precursors']:
            for genotype, background, atpm in [(g, bg, a) for bg in ('model', 'kt2440')
                                               for g in ('wt', 'mutant') for a in ('fixed', 'free')]:
                chg = genotype_changes(label, genotype, background)
                if atpm == 'free':
                    chg['ATPM'] = [0.0, BIOMASS_UB]
                t0 = time.time()
                m, x, dm, env, _ = build(chg, demand=met, objective='DEMAND')
                m.optimize()
                st = status_name(m.Status)
                val = m.ObjVal if m.Status == 2 else None
                res['rows'].append({'candidate': label, 'metabolite': met, 'genotype': genotype,
                                    'background': background, 'atpm': atpm, 'status': st, 'max_demand': val,
                                    'feasible_at_requirement': (val is not None and val >= REQUIREMENT),
                                    'sec': round(time.time() - t0, 2)})
                print(label, met, genotype, background, atpm, st, val, flush=True)
                m.dispose()
                env.dispose()
    write_json(PROBES / 'task.json', res)


# ------------------------------------------------------------------ (c) k*

def kstar(label, met, genotype, atpm, background='model', count='all'):
    import gurobipy as gp
    from gurobipy import GRB
    chg = genotype_changes(label, genotype, background)
    if atpm == 'free':
        chg['ATPM'] = [0.0, BIOMASS_UB]
    m, x, dm, env, bundle = build(chg, demand=met)
    for k, v in MILP_PARAMS.items():
        m.setParam(k, v)
    dm.LB = REQUIREMENT
    counted = list(bundle['case']['counted'])
    if count == 'noncore':   # central carbon / energy anchors of the paper uncounted (free)
        anchors = set(core_anchors())
        counted = [j for j in counted if j not in anchors]
    f, b, z = {}, {}, {}
    for j in counted:
        v = x[j]
        lb, ub = v.LB, v.UB
        fj = m.addVar(vtype=GRB.BINARY, name='f_' + j) if ub > 0 else None
        bj = m.addVar(vtype=GRB.BINARY, name='b_' + j) if lb < 0 else None
        if fj is None and bj is None:
            continue  # fixed to zero: never active
        fe = fj if fj is not None else 0.0
        be = bj if bj is not None else 0.0
        # v >= eps f + lb b ; v <= ub f - eps b ; f + b <= 1
        if bj is not None:
            m.addLConstr(v - EPS * fe - lb * bj, GRB.GREATER_EQUAL, 0.0, name='act_lo_' + j)
        else:
            m.addLConstr(v - EPS * fe, GRB.GREATER_EQUAL, 0.0, name='act_lo_' + j)
        if fj is not None:
            m.addLConstr(v - ub * fj + EPS * be, GRB.LESS_EQUAL, 0.0, name='act_hi_' + j)
        else:
            m.addLConstr(v + EPS * be, GRB.LESS_EQUAL, 0.0, name='act_hi_' + j)
        if fj is not None and bj is not None:
            m.addLConstr(fj + bj, GRB.LESS_EQUAL, 1.0, name='dir_' + j)
        f[j], b[j] = fj, bj
        z[j] = gp.LinExpr([(1.0, t) for t in (fj, bj) if t is not None])
    m.setObjective(gp.quicksum(z.values()), GRB.MINIMIZE)
    t0 = time.time()
    m.optimize()
    sec = time.time() - t0
    st = status_name(m.Status)
    out = {'probe': 'kstar', 'label': 'NUMERICAL', 'candidate': label, 'metabolite': met,
           'genotype': genotype, 'background': background, 'count': count, 'atpm': atpm, 'eps': EPS, 'requirement': REQUIREMENT,
           'params': MILP_PARAMS, 'n_counted': len(counted), 'n_counted_switchable': len(z),
           'status': st, 'sec': round(sec, 2)}
    if m.SolCount > 0:
        import math
        active = sorted(j for j in z if z[j].getValue() > 0.5)
        flux = {j: x[j].X for j in active}
        # float audit of the incumbent (NUMERICAL; no exact claim)
        worst_row = 0.0
        for c in m.getConstrs():
            if c.ConstrName.startswith('stoich_'):
                worst_row = max(worst_row, abs(m.getRow(c).getValue() - c.RHS) if c.Sense == '=' else 0.0)
        inactive_max = max((abs(x[j].X) for j in z if z[j].getValue() < 0.5), default=0.0)
        active_min = min((abs(x[j].X) for j in active), default=None)
        uncounted_active = sorted(j for j in x if j not in z and abs(x[j].X) > 1e-9)
        out.update({'incumbent': int(round(m.ObjVal)), 'bound': m.ObjBound,
                    'bound_ceil': int(math.ceil(m.ObjBound - 1e-6)),
                    'proved_optimal_numerically': st == 'OPTIMAL',
                    'active_counted': active, 'flux': flux, 'demand_flux': dm.X,
                    'audit_float': {'max_abs_stoich_residual': worst_row,
                                    'max_abs_inactive_flux': inactive_max,
                                    'min_abs_active_flux': active_min},
                    'uncounted_active': {j: x[j].X for j in uncounted_active}})
    else:
        out.update({'incumbent': None, 'bound': m.ObjBound if m.Status != 3 else None})
    write_json(PROBES / kname(label, met, genotype, atpm, background, count), out)
    print(json.dumps({k: v for k, v in out.items() if k not in ('flux', 'active_counted', 'uncounted_active', 'params')}))
    m.dispose()
    env.dispose()


def kname(label, met, genotype, atpm, background, count):
    return f'kstar_{label}_{met}_{genotype}_{background}_{count}_atpm-{atpm}.json'


# (genotype, background, count, atpm) settings of the k* probe
KSTAR_SETTINGS = [('mutant', 'model', 'all', 'fixed'), ('wt', 'model', 'all', 'fixed'),
                  ('mutant', 'model', 'all', 'free'), ('mutant', 'model', 'noncore', 'fixed'),
                  ('wt', 'model', 'noncore', 'fixed'), ('mutant', 'kt2440', 'all', 'fixed'),
                  # added after the first batch: plasmid-free KT2440 background, noncore counting
                  ('mutant', 'kt2440', 'noncore', 'fixed'), ('wt', 'kt2440', 'noncore', 'fixed')]


def kstar_all(jobs, only=None, atpm_modes=('fixed', 'free')):
    prep = json.loads(PREPARED.read_text())
    queue = []
    for label, c in prep['candidates'].items():
        if only and label not in only:
            continue
        for met in c['precursors']:
            for genotype, background, count, atpm in KSTAR_SETTINGS:
                if atpm not in atpm_modes:
                    continue
                if (PROBES / kname(label, met, genotype, atpm, background, count)).exists():
                    continue
                queue.append((label, met, genotype, atpm, background, count))
    print(f'{len(queue)} MILPs queued, {jobs} concurrent', flush=True)
    logs = OUT / 'logs'
    logs.mkdir(parents=True, exist_ok=True)
    running = []
    while queue or running:
        while queue and len(running) < jobs:
            key = queue.pop(0)
            label, met, genotype, atpm, background, count = key
            log = open(logs / kname(*key).replace('.json', '.log'), 'w')
            p = subprocess.Popen([sys.executable, str(Path(__file__).resolve()), 'kstar', '--cand', label,
                                  '--met', met, '--genotype', genotype, '--atpm', atpm,
                                  '--background', background, '--count', count],
                                 stdout=log, stderr=subprocess.STDOUT, env=os.environ.copy())
            running.append((p, log, key, time.time()))
        time.sleep(2)
        still = []
        for p, log, key, t0 in running:
            if p.poll() is None:
                if time.time() - t0 > MILP_SEC + 240:   # hard wall: build + solve + audit
                    p.kill()
                    p.wait()
                    log.close()
                    print('KILLED (wall)', key, flush=True)
                else:
                    still.append((p, log, key, t0))
            else:
                log.close()
                print('done', key, 'rc', p.returncode, round(time.time() - t0, 1), flush=True)
        running = still


# ------------------------------------------------------------------ (d) correction preview

# Candidate corrections (design-phase hypotheses, NOT CENSUS results): bound changes applied
# to every genotype.  'speculative' marks corrections without direct biochemical support.
CORRECTIONS = {
    'thrB': ({'THRAr': ('lb', 0.0)}, 'threonine aldolase (ltaE) cleavage direction only', 'supported'),
    'hisA': ({'PRICIh': ('both', 0.0)}, 'remove the duplicate ProFAR isomerase PRICIh (hisA or hisF)', 'supported'),
    'hisI': ({'PRACHh': ('both', 0.0)}, 'remove the duplicate PR-AMP cyclohydrolase PRACHh (PP_3320 or hisI)', 'supported'),
    'proB': ({'ORNCD': ('both', 0.0)}, 'ornithine cyclodeaminase off on glucose (catabolic, induced)', 'regulatory'),
    'metZ': ({'AHSERL2': ('gpr', 'PP_2001')}, 'AHSERL2 GPR reduced to metZ (PP_2001)', 'gpr'),
    'ilvE': ({'ILEDHr': ('lb', 0.0), 'VALDHr': ('lb', 0.0), 'LEUDHr': ('lb', 0.0)},
             'BCAA dehydrogenase (ldh) deamination direction only', 'regulatory'),
    'carAB': ({'CBMKr': ('ub', 0.0)}, 'carbamate kinase (arcC) ATP-forming direction only', 'supported'),
    'purN': ({'GART': ('both', 0.0)}, 'formate-dependent GAR transformylase (purT) off', 'speculative'),
    'pycAB': ({'PPC': ('both', 0.0)}, 'PEP carboxylase off', 'speculative'),
}
SUPPLEMENTS = {
    'thrB': ['EX_thr__L_e'], 'hisA': ['EX_his__L_e'], 'hisI': ['EX_his__L_e'], 'proB': ['EX_pro__L_e'],
    'metZ': ['EX_met__L_e'], 'ilvE': ['EX_ile__L_e', 'EX_val__L_e', 'EX_leu__L_e'],
    'carAB': ['EX_arg__L_e', 'EX_ura_e'], 'purN': ['EX_hxan_e'], 'pycAB': ['EX_asp__L_e'],
}
CARBON = {'glucose': ('EX_glc__D_e', 10.0), 'acetate': ('EX_ac_e', 30.0), 'p-coumarate': ('EX_T4hcinnm_e', 60.0 / 9)}


def correction_changes(label, genotype, background):
    prep = json.loads(PREPARED.read_text())
    edits, _, _ = CORRECTIONS[label]
    chg = {}
    loci = set(prep['candidates'][label]['loci']) if genotype == 'mutant' else set()
    if background == 'kt2440':
        loci |= set(prep['plasmid_genes'])
    for j, (kind, val) in edits.items():
        if kind == 'lb':
            chg[j] = ('lb', val)
        elif kind == 'ub':
            chg[j] = ('ub', val)
        elif kind == 'both':
            chg[j] = ('both', 0.0)
        elif kind == 'gpr':
            if val in loci:
                chg[j] = ('both', 0.0)
    return chg


def correction():
    prep = json.loads(PREPARED.read_text())
    bundle = json.load(gzip.open(BUNDLE))
    base_bounds = {v['name']: [v['lb'], v['ub']] for v in bundle['original_data']['variables']}
    res = {'probe': 'correction_preview', 'label': 'NUMERICAL', 'params': LP_PARAMS,
           'biomass': 'BiomassKT2440_Core2 [0,100]', 'carbon_uptake': {k: v[1] for k, v in CARBON.items()},
           'corrections': {k: {'edits': v[0], 'rationale': v[1], 'support': v[2]} for k, v in CORRECTIONS.items()},
           'rows': []}
    for label in CORRECTIONS:
        for background in ('model', 'kt2440'):
            for carbon, (ex, up) in CARBON.items():
                for genotype in ('wt', 'mutant'):
                    for corrected in (False, True):
                        for supplemented in ((False, True) if (genotype == 'mutant' and carbon == 'glucose') else (False,)):
                            chg = {'BiomassKT2440_Core2': [0.0, BIOMASS_UB]}
                            if carbon != 'glucose':
                                chg['EX_glc__D_e'] = [0.0, base_bounds['EX_glc__D_e'][1]]
                                chg[ex] = [-up, base_bounds[ex][1]]
                            chg.update(genotype_changes(label, genotype, background))
                            if corrected:
                                for j, (kind, val) in correction_changes(label, genotype, background).items():
                                    lb, ub = chg.get(j, base_bounds[j])
                                    if kind == 'lb':
                                        lb = max(lb, val)
                                    elif kind == 'ub':
                                        ub = min(ub, val)
                                    else:
                                        lb, ub = 0.0, 0.0
                                    chg[j] = [lb, ub]
                            if supplemented:
                                for s in SUPPLEMENTS[label]:
                                    chg[s] = [-1.0, base_bounds[s][1]]
                            m, x, _, env, _ = build(chg, objective='BiomassKT2440_Core2')
                            m.optimize()
                            val = m.ObjVal if m.Status == 2 else None
                            res['rows'].append({'candidate': label, 'background': background, 'carbon': carbon,
                                                'genotype': genotype, 'corrected': corrected,
                                                'supplemented': SUPPLEMENTS[label] if supplemented else [],
                                                'status': status_name(m.Status), 'growth': val})
                            print(label, background, carbon, genotype, 'corr' if corrected else 'orig',
                                  'supp' if supplemented else '', status_name(m.Status),
                                  None if val is None else round(val, 5), flush=True)
                            m.dispose()
                            env.dispose()
    # precursor task with the correction (mutant), ATPM fixed
    for label in CORRECTIONS:
        for met in prep['candidates'][label]['precursors']:
            for background in ('model', 'kt2440'):
                chg = genotype_changes(label, 'mutant', background)
                for j, (kind, val) in correction_changes(label, 'mutant', background).items():
                    lb, ub = chg.get(j, base_bounds[j])
                    lb, ub = (max(lb, val), ub) if kind == 'lb' else ((lb, min(ub, val)) if kind == 'ub' else (0.0, 0.0))
                    chg[j] = [lb, ub]
                m, x, dm, env, _ = build(chg, demand=met, objective='DEMAND')
                m.optimize()
                val = m.ObjVal if m.Status == 2 else None
                res['rows'].append({'candidate': label, 'background': background, 'task': met, 'genotype': 'mutant',
                                    'corrected': True, 'status': status_name(m.Status), 'max_demand': val})
                print('TASK', label, met, background, status_name(m.Status), val, flush=True)
                m.dispose()
                env.dispose()
    write_json(PROBES / 'correction_preview.json', res)


# ------------------------------------------------------------------ (e) single-gene scan vs BarSeq

BARSEQ = OUT / 'nogales2020_tableS7_barseq.json'
BARSEQ_CUT = -2.7       # Nogales et al. 2020 cut-off: fitness <= -2.7 read as "essential"
NO_GROWTH = 1e-6


def gene_reaction_map():
    import libsbml
    doc = libsbml.readSBML(str(SBML))
    model = doc.getModel()
    fbc = model.getPlugin('fbc')
    genes = [fbc.getGeneProduct(i).getLabel() for i in range(fbc.getNumGeneProducts())]
    gpr = {}
    for i in range(model.getNumReactions()):
        r = model.getReaction(i)
        ga = r.getPlugin('fbc').getGeneProductAssociation()
        gpr[r.getId()[2:]] = ga.getAssociation().toInfix() if ga else ''
    by_gene = {}
    for g in genes:
        by_gene[g] = sorted(j for j, rule in gpr.items()
                            if g in rule.replace('(', ' ').replace(')', ' ').split() and not gpr_alive(rule, {g}))
    return by_gene


def scan(corr, carbon):
    """Single-gene deletion growth (Core2, model background) with an optional correction."""
    bundle = json.load(gzip.open(BUNDLE))
    base_bounds = {v['name']: [v['lb'], v['ub']] for v in bundle['original_data']['variables']}
    ex, up = CARBON[carbon]
    chg = {'BiomassKT2440_Core2': [0.0, BIOMASS_UB]}
    if carbon != 'glucose':
        chg['EX_glc__D_e'] = [0.0, base_bounds['EX_glc__D_e'][1]]
        chg[ex] = [-up, base_bounds[ex][1]]
    gpr_edit = {}
    if corr != 'none':
        for j, (kind, val) in CORRECTIONS[corr][0].items():
            lb, ub = chg.get(j, base_bounds[j])
            if kind == 'lb':
                chg[j] = [max(lb, val), ub]
            elif kind == 'ub':
                chg[j] = [lb, min(ub, val)]
            elif kind == 'both':
                chg[j] = [0.0, 0.0]
            elif kind == 'gpr':
                gpr_edit[j] = val      # reaction now depends on this locus only
    m, x, _, env, _ = build(chg, objective='BiomassKT2440_Core2')
    m.setParam('Method', 1)          # dual simplex warm starts between deletions
    by_gene = gene_reaction_map()
    for j, locus in gpr_edit.items():
        for g in by_gene:
            if g == locus and j not in by_gene[g]:
                by_gene[g] = sorted(set(by_gene[g]) | {j})
    m.optimize()
    wt = m.ObjVal
    out = {'probe': 'gene_scan', 'label': 'NUMERICAL', 'correction': corr, 'carbon': carbon,
           'background': 'model', 'wt_growth': wt, 'params': LP_PARAMS, 'growth': {}}
    t0 = time.time()
    # bounds captured once: querying LB/UB while a restore is still pending (lazy update)
    # would read the deleted value and silently accumulate deletions
    start = {j: (v.LB, v.UB) for j, v in x.items()}
    for g, rxns in by_gene.items():
        saved = {j: start[j] for j in rxns}
        for j in rxns:
            x[j].LB = 0.0
            x[j].UB = 0.0
        m.optimize()
        out['growth'][g] = m.ObjVal if m.Status == 2 else None
        for j, (lb, ub) in saved.items():
            x[j].LB = lb
            x[j].UB = ub
        m.update()
    out['sec'] = round(time.time() - t0, 1)
    write_json(PROBES / f'scan_{corr}_{carbon}.json', out)
    print(corr, carbon, 'wt', wt, 'sec', out['sec'], flush=True)
    m.dispose()
    env.dispose()


def scan_all(jobs):
    queue = [(c, cb) for c in ['none'] + list(CORRECTIONS) for cb in CARBON
             if not (PROBES / f'scan_{c}_{cb}.json').exists()]
    logs = OUT / 'logs'
    running = []
    while queue or running:
        while queue and len(running) < jobs:
            c, cb = queue.pop(0)
            log = open(logs / f'scan_{c}_{cb}.log', 'w')
            p = subprocess.Popen([sys.executable, str(Path(__file__).resolve()), 'scan', '--corr', c, '--carbon', cb],
                                 stdout=log, stderr=subprocess.STDOUT, env=os.environ.copy())
            running.append((p, log, (c, cb), time.time()))
        time.sleep(2)
        still = []
        for p, log, key, t0 in running:
            if p.poll() is None:
                if time.time() - t0 > 300:
                    p.kill()
                    p.wait()
                    log.close()
                    print('KILLED (wall)', key, flush=True)
                else:
                    still.append((p, log, key, t0))
            else:
                log.close()
                print('done', key, 'rc', p.returncode, round(time.time() - t0, 1), flush=True)
        running = still


def scan_summary():
    bars = json.loads(BARSEQ.read_text())['genes']
    res = {'cut': BARSEQ_CUT, 'no_growth': NO_GROWTH, 'rows': []}
    for f in sorted(PROBES.glob('scan_*.json')):
        d = json.loads(f.read_text())
        carbon, corr = d['carbon'], d['correction']
        tp = tn = fp = fn = 0
        newly = []
        base = json.loads((PROBES / f'scan_none_{carbon}.json').read_text())['growth']
        for g, b in bars.items():
            if g not in d['growth']:
                continue
            ess_exp = b[carbon]['fitness'] <= BARSEQ_CUT
            v = d['growth'][g]
            grow = v is not None and v > NO_GROWTH
            v0 = base.get(g)
            if corr != 'none' and (v0 is not None and v0 > NO_GROWTH) and not grow:
                newly.append({'gene': g, 'fitness': b[carbon]['fitness'], 'exp_essential': ess_exp})
            if grow and not ess_exp:
                tp += 1
            elif grow and ess_exp:
                fp += 1
            elif not grow and ess_exp:
                tn += 1
            else:
                fn += 1
        import math
        den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)) or 1.0
        res['rows'].append({'correction': corr, 'carbon': carbon, 'wt_growth': d['wt_growth'],
                            'TP_growth_ok': tp, 'FP_growth_but_essential': fp, 'TN': tn,
                            'FN_nogrowth_but_dispensable': fn, 'MCC': (tp * tn - fp * fn) / den,
                            'newly_nongrowing_vs_uncorrected': newly})
        print(corr, carbon, 'TP', tp, 'FP', fp, 'TN', tn, 'FN', fn, 'MCC', round((tp * tn - fp * fn) / den, 4),
              'newly', [(n['gene'], round(n['fitness'], 2)) for n in newly])
    write_json(PROBES / 'scan_summary.json', res)


# ------------------------------------------------------------------ (f) declared pools

S1_JSON = OUT / 'nogales2020_tableS1_reactions.json'
# Biology-only pool declaration (no solver result used): the paper's central anchors, the
# transports of the open medium nutrients, and every reaction of the declared Table S1
# subsystems; the pool is every native counted reaction whose metabolites all lie in the
# metabolite set of those anchor reactions (the paper's closure rule).
MEDIUM_TRANSPORTS = ['NH4tex', 'NH4tpp', 'PItex', 'PIabc', 'PIt2rpp', 'SO4tex', 'SULabc', 'O2tex', 'O2tpp',
                     'H2Otex', 'H2Otpp', 'Htex', 'CO2tex', 'CO2tpp', 'GLCtex', 'GLCabcpp']
POOL_SUBSYSTEMS = {
    'carAB': ['Arginine and Proline Metabolism', 'Pyrimidine Metabolism', 'Glutamate Metabolism',
              'Urea cycleamino group metabolism', 'Alanine and Aspartate Metabolism'],
    'thrB': ['Glycine Serine and threonine metabolism', 'Methionine Metabolism', 'Lysine Biosynthesis',
             'Alanine and Aspartate Metabolism', 'Glutamate Metabolism'],
    'proB': ['Arginine and Proline Metabolism', 'Glutamate Metabolism', 'Urea cycleamino group metabolism',
             'Alanine and Aspartate Metabolism'],
    'ilvE': ['Valine Leucine and Isoleucine Metabolism', 'Valine leucine and isoleucine degradation',
             'Glycine Serine and threonine metabolism', 'Glutamate Metabolism', 'Pyruvate Metabolism'],
}


def pool_members(label):
    bundle = json.load(gzip.open(BUNDLE))
    base = bundle['original_data']
    s1 = json.loads(S1_JSON.read_text())['reactions']
    mets = {}
    for c in base['constraints']:
        for j in c['expression']:
            mets.setdefault(j, set()).add(c['name'][len('stoich_'):])
    anchors = set(core_anchors()) | set(MEDIUM_TRANSPORTS)
    anchors |= {j for j, v in s1.items() if v['subsystem'] in POOL_SUBSYSTEMS[label] and j in mets}
    M = set().union(*(mets.get(j, set()) for j in anchors))
    counted = set(bundle['case']['counted'])
    pool = sorted(j for j in counted if j in mets and mets[j] <= M)
    return pool, sorted(anchors), M


def pool_kstar(label, met, genotype, background, count='all'):
    """k* inside the declared pool: counted reactions outside the pool switched off.

    count='noncore' leaves the paper's central anchors (and the medium transports) active
    but uncounted, so k* counts only the biosynthetic module."""
    import gurobipy as gp
    from gurobipy import GRB
    import math
    pool, anchors, M = pool_members(label)
    bundle = json.load(gzip.open(BUNDLE))
    pset = set(pool)
    chg = genotype_changes(label, genotype, background)
    for j in bundle['case']['counted']:
        if j not in pset:
            chg[j] = [0.0, 0.0]
    m, x, dm, env, _ = build(chg, demand=met)
    for k, v in MILP_PARAMS.items():
        m.setParam(k, v)
    dm.LB = REQUIREMENT
    z = {}
    free = (set(core_anchors()) | set(MEDIUM_TRANSPORTS)) if count == 'noncore' else set()
    for j in pool:
        if j in free:
            continue
        v = x[j]
        lb, ub = v.LB, v.UB
        fj = m.addVar(vtype=GRB.BINARY) if ub > 0 else None
        bj = m.addVar(vtype=GRB.BINARY) if lb < 0 else None
        if fj is None and bj is None:
            continue
        fe = fj if fj is not None else 0.0
        m.addLConstr(v - EPS * fe - (lb * bj if bj is not None else 0.0), GRB.GREATER_EQUAL, 0.0)
        m.addLConstr(v - (ub * fj if fj is not None else 0.0) + (EPS * bj if bj is not None else 0.0),
                     GRB.LESS_EQUAL, 0.0)
        if fj is not None and bj is not None:
            m.addLConstr(fj + bj, GRB.LESS_EQUAL, 1.0)
        z[j] = gp.LinExpr([(1.0, t) for t in (fj, bj) if t is not None])
    m.setObjective(gp.quicksum(z.values()), GRB.MINIMIZE)
    m.optimize()
    st = status_name(m.Status)
    out = {'probe': 'pool_kstar', 'label': 'NUMERICAL', 'candidate': label, 'metabolite': met,
           'genotype': genotype, 'background': background, 'count': count, 'atpm': 'fixed', 'eps': EPS,
           'pool_rule': {'subsystems': POOL_SUBSYSTEMS[label], 'medium_transports': MEDIUM_TRANSPORTS,
                         'core_anchors': 'configs/census/maintenance_application.json (common + putida)'},
           'n_anchor_reactions': len(anchors), 'n_pool_metabolites': len(M), 'pool_size': len(pool),
           'n_switchable_in_pool': len(z), 'status': st, 'sec': round(m.Runtime, 2)}
    if m.SolCount > 0:
        out.update({'incumbent': int(round(m.ObjVal)), 'bound_ceil': int(math.ceil(m.ObjBound - 1e-6)),
                    'active_counted': sorted(j for j in z if z[j].getValue() > 0.5)})
    write_json(PROBES / f'poolk_{label}_{met}_{genotype}_{background}_{count}.json', out)
    print(json.dumps({k: v for k, v in out.items() if k not in ('active_counted', 'pool_rule')}), flush=True)
    m.dispose()
    env.dispose()


# ------------------------------------------------------------------ (g) E. coli panel counting rule

def ecoli_rule_kstar(label, met, genotype, background):
    """k* under the E. coli panel rule (orchestrator follow-up, 2026-10-30).

    Counted = reactions whose metabolites all lie in ONE compartment and that are not
    exchange/demand/sink/biomass; transports and anything spanning two compartments stay
    active but uncounted; no anchor exemption; full model; FVA-zero reactions of the task
    problem are eliminated (fixed to 0) first.  Linear-activity MILP at eps = 1e-3.
    """
    import gurobipy as gp
    from gurobipy import GRB
    import math
    chg = genotype_changes(label, genotype, background)
    m, x, dm, env, bundle = build(chg, demand=met)
    dm.LB = REQUIREMENT
    comp = {}
    for c in bundle['original_data']['constraints']:
        mc = c['name'][len('stoich_'):].rsplit('_', 1)[-1]
        for j in c['expression']:
            comp.setdefault(j, set()).add(mc)
    boundary = lambda j: j.startswith(('EX_', 'DM_', 'sink_')) or j in BIOMASS
    single = sorted(j for j in x if not boundary(j) and len(comp.get(j, set())) == 1)
    # FVA zero elimination with solution harvesting (a reaction seen nonzero is not blocked)
    m.setParam('Method', 1)
    t0 = time.time()
    tol = 1e-9
    seen = set()
    blocked = []
    m.setObjective(0.0)
    m.optimize()
    if m.Status != 2:
        raise RuntimeError(f'task infeasible: {status_name(m.Status)}')
    n_lp = 1
    def harvest():
        for j, v in x.items():
            if abs(v.X) > tol:
                seen.add(j)
    harvest()
    for j, v in x.items():
        if j in seen or (v.LB == 0.0 and v.UB == 0.0):
            if v.LB == 0.0 and v.UB == 0.0:
                blocked.append(j)
            continue
        is_zero = True
        for sense in (GRB.MAXIMIZE, GRB.MINIMIZE):
            if (sense == GRB.MAXIMIZE and v.UB <= 0) or (sense == GRB.MINIMIZE and v.LB >= 0):
                continue
            m.setObjective(v, sense)
            m.optimize()
            n_lp += 1
            if m.Status == 2 and abs(m.ObjVal) > tol:
                harvest()
                is_zero = False
                break
        if is_zero:
            blocked.append(j)
    fva_sec = time.time() - t0
    bset = set(blocked)
    for j in blocked:
        x[j].LB = 0.0
        x[j].UB = 0.0
    counted = [j for j in single if j not in bset]
    for k, val in MILP_PARAMS.items():
        m.setParam(k, val)
    m.setParam('Method', -1)
    z = {}
    for j in counted:
        v = x[j]
        lb, ub = v.LB, v.UB
        fj = m.addVar(vtype=GRB.BINARY) if ub > 0 else None
        bj = m.addVar(vtype=GRB.BINARY) if lb < 0 else None
        if fj is None and bj is None:
            continue
        fe = fj if fj is not None else 0.0
        m.addLConstr(v - EPS * fe - (lb * bj if bj is not None else 0.0), GRB.GREATER_EQUAL, 0.0)
        m.addLConstr(v - (ub * fj if fj is not None else 0.0) + (EPS * bj if bj is not None else 0.0),
                     GRB.LESS_EQUAL, 0.0)
        if fj is not None and bj is not None:
            m.addLConstr(fj + bj, GRB.LESS_EQUAL, 1.0)
        z[j] = gp.LinExpr([(1.0, t) for t in (fj, bj) if t is not None])
    m.setObjective(gp.quicksum(z.values()), GRB.MINIMIZE)
    m.optimize()
    st = status_name(m.Status)
    out = {'probe': 'ecoli_rule_kstar', 'label': 'NUMERICAL', 'candidate': label, 'metabolite': met,
           'genotype': genotype, 'background': background, 'atpm': 'fixed [0.92,0.92]', 'eps': EPS,
           'requirement': REQUIREMENT,
           'rule': 'counted = single-compartment non-exchange/demand/sink/biomass reactions; transports and '
                   'multi-compartment reactions active but uncounted; no anchor exemption; full model; '
                   'FVA-zero reactions of this task eliminated',
           'n_reactions': len(x), 'n_single_compartment': len(single), 'n_fva_blocked': len(blocked),
           'n_eligible_counted': len(counted), 'atpm_counted': 'ATPM' in counted,
           'fva_lps': n_lp, 'fva_sec': round(fva_sec, 1), 'params': MILP_PARAMS,
           'status': st, 'milp_sec': round(m.Runtime, 2)}
    if m.SolCount > 0:
        active = sorted(j for j in z if z[j].getValue() > 0.5)
        out.update({'incumbent': int(round(m.ObjVal)), 'bound_ceil': int(math.ceil(m.ObjBound - 1e-6)),
                    'active_counted': active, 'flux': {j: x[j].X for j in active},
                    'uncounted_active': sorted(j for j in x if j not in z and abs(x[j].X) > 1e-9)})
    write_json(PROBES / f'ecrule_{label}_{met}_{genotype}_{background}.json', out)
    print(json.dumps({k: v for k, v in out.items() if k not in ('active_counted', 'flux', 'uncounted_active', 'params', 'rule')}), flush=True)
    m.dispose()
    env.dispose()


# ------------------------------------------------------------------ summary

def summarize():
    rows = []
    for f in sorted(PROBES.glob('kstar_*.json')):
        d = json.loads(f.read_text())
        rows.append({k: d.get(k) for k in ('candidate', 'metabolite', 'genotype', 'background', 'count',
                                            'atpm', 'status', 'incumbent', 'bound_ceil', 'sec')})
    write_json(PROBES / 'kstar_summary.json', rows)
    for r in rows:
        print(r)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('stage', choices=['prepare', 'growth', 'task', 'kstar', 'kstar-all', 'correction', 'scan', 'scan-all', 'scan-summary', 'poolk', 'ecrule', 'summarize'])
    ap.add_argument('--cand')
    ap.add_argument('--met')
    ap.add_argument('--genotype', choices=['wt', 'mutant'])
    ap.add_argument('--atpm', choices=['fixed', 'free'], default='fixed')
    ap.add_argument('--background', choices=['model', 'kt2440'], default='model')
    ap.add_argument('--count', choices=['all', 'noncore'], default='all')
    ap.add_argument('--jobs', type=int, default=4)
    ap.add_argument('--corr', default='none')
    ap.add_argument('--carbon', default='glucose')
    ap.add_argument('--only', nargs='*')
    ap.add_argument('--atpm-modes', nargs='*', default=['fixed', 'free'])
    a = ap.parse_args()
    if a.stage == 'prepare':
        prepare()
    elif a.stage == 'growth':
        growth()
    elif a.stage == 'task':
        task()
    elif a.stage == 'kstar':
        kstar(a.cand, a.met, a.genotype, a.atpm, a.background, a.count)
    elif a.stage == 'kstar-all':
        kstar_all(a.jobs, a.only, tuple(a.atpm_modes))
    elif a.stage == 'correction':
        correction()
    elif a.stage == 'scan':
        scan(a.corr, a.carbon)
    elif a.stage == 'scan-all':
        scan_all(a.jobs)
    elif a.stage == 'scan-summary':
        scan_summary()
    elif a.stage == 'poolk':
        pool_kstar(a.cand, a.met, a.genotype, a.background, a.count)
    elif a.stage == 'ecrule':
        ecoli_rule_kstar(a.cand, a.met, a.genotype, a.background)
    else:
        summarize()


if __name__ == '__main__':
    main()
