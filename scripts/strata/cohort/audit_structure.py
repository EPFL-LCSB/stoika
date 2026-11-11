#!/usr/bin/env python3
"""Solver-free structural overlap of completely acquired, prespecified cohorts.

Imports only the existing plain-JSON union helper. Incomplete subsets are
reported and skipped in full; no substitutions or partial-size timing claims.
Run only after timing campaigns are quiet (union construction uses CPU).
"""
from collections import Counter,defaultdict
import hashlib
import importlib.util
import itertools
import json
from pathlib import Path
import statistics

ROOT=Path(__file__).resolve().parents[3]
def _in_archive(root, rel):
    """Path of a recorded cohort input. The cohort models, the three cohort model
    lists and the records the cohort policy names come from the data archive,
    unpacked into data/archive/ (data/archive/README.md). Paths recorded in the
    working layout (the folder names they were measured under) are translated
    to this repository's folder names first. Any other path is read as recorded."""
    rel = str(rel)
    for old, new in _RECORDED:
        if rel == old or rel.startswith(old + "/"):
            rel = new + rel[len(old):]
            break
    if rel.startswith(_ARCHIVED) or rel.rstrip("/") + "/" in _ARCHIVED:
        return root / "data/archive" / rel
    return root / rel


_ARCHIVED = ('data/cohort/pilot/', 'data/cohort/original/', 'data/cohort/scale/', 'configs/strata/cohort/pilot/cohort_registry.json', 'configs/strata/cohort/original/cohort_registry.json', 'configs/strata/cohort/scale/cohort_registry.json', 'results/strata/cohort/confirmation/memory_preflight.json', 'results/strata/cohort/query_budget/offline_checks.json', 'results/strata/cohort/query_budget/preflight_attempt_2026-10-19.json', 'results/strata/cohort/scaling/preflight.json')
_RECORDED = (('results/strata/cohort_amortization_v1', 'results/strata/cohort/amortization'), ('results/strata/cohort_query_budget_v1', 'results/strata/cohort/query_budget'), ('results/strata/cohort_confirmation_v1', 'results/strata/cohort/confirmation'), ('configs/strata/cohort_amortization_v1', 'configs/strata/cohort/amortization'), ('configs/strata/cohort_query_budget_v1', 'configs/strata/cohort/query_budget'), ('configs/strata/cohort_confirmation_v1', 'configs/strata/cohort/confirmation'), ('results/strata/cohort_condition_v1', 'results/strata/cohort/conditions'), ('configs/strata/cohort_condition_v1', 'configs/strata/cohort/conditions'), ('results/strata/cohort_original_v1', 'results/strata/cohort/original'), ('configs/strata/cohort_original_v1', 'configs/strata/cohort/original'), ('results/strata/cohort_scaling_v2', 'results/strata/cohort/scaling'), ('configs/strata/cohort_scaling_v2', 'configs/strata/cohort/scaling'), ('results/strata/cohort_pilot_v1', 'results/strata/cohort/pilot'), ('results/strata/cohort_scale_v1', 'results/strata/cohort/scale'), ('configs/strata/cohort_pilot_v1', 'configs/strata/cohort/pilot'), ('configs/strata/cohort_scale_v1', 'configs/strata/cohort/scale'), ('data/strata/cohort_original_v1', 'data/cohort/original'), ('data/strata/cohort_pilot_v1', 'data/cohort/pilot'), ('data/strata/cohort_scale_v1', 'data/cohort/scale'))


HERE=Path(__file__).resolve().parent
CFG=ROOT/'configs/strata/cohort/scale'
OUT=ROOT/'results/strata/cohort/scale/structure'
DOC=ROOT/'docs/strata/evidence/cohort_scale_v1'
HELPER=ROOT/'scripts/strata/cohort/union_model.py'
spec=importlib.util.spec_from_file_location('c3_exact_union',HELPER)
U=importlib.util.module_from_spec(spec);spec.loader.exec_module(U)


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def relative(path):return str(path.relative_to(ROOT))

def write(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value,indent=2,sort_keys=True,allow_nan=False)+'\n')


def describe(values):
    return {'min':min(values),'median':statistics.median(values),'max':max(values),'n':len(values)}


def audit_subset(names,entries,inputs):
    models={}
    for name in names:
        entry=entries[name];path=_in_archive(ROOT, entry['canonical_path']);assert sha(path)==entry['canonical_sha256']
        assert entry['zip_crc32_verified'] and entry['raw_mat_validation']['state']=='passed_exact_numeric_input'
        assert entry['raw_mat_validation']['S_exact'] and entry['raw_mat_validation']['lb_ub_c_exact']
        original=_in_archive(ROOT, entry['original_path']);assert sha(original)==entry['sha256']
        inputs[relative(path)]=sha(path);inputs[relative(original)]=sha(original)
        models[name]=json.loads(path.read_text())
    union=U.build_union(models);d=union['diagnostics']
    occurrence=Counter();member_columns={};objective_columns=set();objective_variants=defaultdict(set)
    totals=Counter();source_reaction_names=defaultdict(set)
    for name,data in models.items():
        normal=U._normalise_member(name,data)
        columns={r['key'] for r in normal['reactions'].values()};member_columns[name]=columns;occurrence.update(columns)
        totals['rows']+=len(normal['metabolites']);totals['columns']+=len(columns)
        totals['nonzeros']+=sum(len(key[1]) for key in columns)
        for rid,reaction in normal['reactions'].items():
            source_reaction_names[rid].add(reaction['key'])
            if reaction['objective']!=0:
                objective_columns.add(reaction['key']);objective_variants[rid].add(reaction['key'])
    assert len(occurrence)==d['union_reactions']
    shared={key for key,count in occurrence.items() if count>=2}
    shared_member_instances=sum(count for key,count in occurrence.items() if key in shared)
    pairwise=[]
    for a,b in itertools.combinations(names,2):
        left,right=member_columns[a],member_columns[b]
        pairwise.append(len(left&right)/len(left|right))
    result={'state':'complete_exact_embedding_audited','member_count':len(names),'member_ids':names,
      'summed_member_rows':totals['rows'],'summed_member_columns':totals['columns'],'summed_member_nonzeros':totals['nonzeros'],
      'union_rows':d['union_metabolites'],'union_columns':d['union_reactions'],'union_nonzeros':d['union_nonzeros'],
      'union_to_summed_rows':d['union_metabolites']/totals['rows'],'union_to_summed_columns':d['union_reactions']/totals['columns'],
      'union_to_summed_nonzeros':d['union_nonzeros']/totals['nonzeros'],
      'union_columns_shared_by_at_least_two_members':len(shared),'shared_union_column_fraction':len(shared)/len(occurrence),
      'member_column_instances_shared_with_another_member':shared_member_instances,'shared_member_instance_fraction':shared_member_instances/totals['columns'],
      'exact_column_deduplication_fraction':1-len(occurrence)/totals['columns'],
      'column_member_frequency_histogram':dict(sorted(Counter(occurrence.values()).items())),
      'pairwise_exact_column_jaccard':describe(pairwise),
      'objective_column_count':len(objective_columns),
      'objective_source_id_variant_counts':{rid:len(keys) for rid,keys in sorted(objective_variants.items())},
      'objective_ids_with_multiple_stoichiometric_variants':{rid:len(keys) for rid,keys in sorted(objective_variants.items()) if len(keys)>1},
      'reaction_ids_with_stoichiometric_variants':d['reaction_ids_with_stoichiometric_variants'],
      'metabolite_metadata_conflict_count':len(d['metabolite_metadata_conflicts']),
      'embedding_audit':d['embedding_audit'],'union_mathematical_coordinates_sha256':U._json_hash({
        'reactions':union['union_model']['reactions'],'metabolites':union['union_model']['metabolites']}),
      'column_definition':'Literal source reaction ID plus complete sorted nonzero (literal metabolite ID, IEEE-float.hex coefficient) stoichiometry; no sign/scaling/alias equivalence.',
      'scope':'Plain net-flux LP matrix structure. Shared union columns are not claimed to define a biological community or equal thermodynamic states.'}
    return result


def main():
    OUT.mkdir(parents=True,exist_ok=True);DOC.mkdir(parents=True,exist_ok=True)
    selection_path=CFG/'selection.json';registry_path=_in_archive(ROOT, (CFG / 'cohort_registry.json').relative_to(ROOT))
    selection=json.loads(selection_path.read_text());registry=json.loads(registry_path.read_text())
    assert registry['selection_sha256']==sha(selection_path)
    entries={e['model_id']:e for e in registry['models']};assert len(entries)==len(registry['models'])==100
    inputs={relative(selection_path):sha(selection_path),relative(registry_path):sha(registry_path),relative(HELPER):sha(HELPER),relative(Path(__file__).resolve()):sha(Path(__file__))}
    subsets={}
    for label,names in selection['subsets'].items():
        assert len(names)==len(set(names)) and set(names)<=set(entries)
        missing=[n for n in names if entries[n]['acquisition_status']!='ready']
        if missing:
            subsets[label]={'state':'skipped_incomplete_frozen_subset','requested_members':len(names),'ready_members':len(names)-len(missing),'missing_members':missing,
              'reason':'No replacement, no partial subset union or timing, and no scaling solves.'}
        else:subsets[label]=audit_subset(names,entries,inputs)
    result={'schema_version':1,'numerical_optimizations_performed':0,'native_solver_models_built':0,
      'selection_sha256':sha(selection_path),'registry_sha256':sha(registry_path),'prefix_caveat':selection['prefix_caveat'],
      'comparison_scope':'The related50 and broad50 sets are frozen name-prefix strata containing the same baseline25. Prefixes are not verified taxonomy; actual matrix overlap is the measured result.',
      'subsets':subsets}
    write(OUT/'summary.json',result)
    lines=['# Prespecified cohort structure: solver-free diagnostic','',
      'This report builds exact plain-LP union coordinates for completely acquired subsets of the frozen prospective selection. It performs no optimization, creates no native solver model and measures no performance. Incomplete subsets are skipped without replacement or partial-size claims.','',
      selection['prefix_caveat'],'',
      'Column identity requires both the literal source reaction ID and every nonzero stoichiometric coefficient on literal metabolite IDs, compared via exact floating representations. Identical columns under different reaction IDs remain separate. Shared rows use literal metabolite IDs; metadata conflicts are counted and do not silently merge different identifiers. Biomass objective columns retain their source stoichiometry.','',
      '| Frozen subset | Members | Union / summed columns | Union / summed rows | Union / summed nonzeros | Shared union columns | Pairwise column Jaccard median [min, max] | Objective column variants |',
      '|---|---:|---:|---:|---:|---:|---:|---:|']
    for label,s in subsets.items():
        if s['state'].startswith('skipped'):
            lines.append(f"| {label} | {s['ready_members']}/{s['requested_members']} ready; skipped | — | — | — | — | — | — |")
        else:
            j=s['pairwise_exact_column_jaccard'];lines.append(f"| {label} | {s['member_count']} | {s['union_columns']} / {s['summed_member_columns']} | {s['union_rows']} / {s['summed_member_rows']} | {s['union_nonzeros']} / {s['summed_member_nonzeros']} | {s['shared_union_column_fraction']:.3f} | {j['median']:.3f} [{j['min']:.3f}, {j['max']:.3f}] | {s['objective_column_count']} |")
    lines+=['','“Shared union columns” is the fraction of unique union columns used by at least two members. It differs from the fraction of all member-column instances that are shareable and from the deduplication fraction; all three are defined separately in JSON. Row/column/nonzero sizes refer to net-flux stoichiometric matrices, not split solver columns or memory allocations. The full exact embedding audit verifies all active coefficients, bounds, objectives and inactive zero masks.', '',
      'These structural measurements can test whether the name-prefix selection produced different overlap. They cannot establish a timing/memory scaling trend or justify extrapolating to unmeasured cohort sizes. Any future timing campaign requires its own frozen numerical protocol and root review.', '',
      'Reproduce with `python scripts/strata/cohort/audit_structure.py` when no timing campaign is active. Source and producer hashes are recorded in `results/strata/cohort/scale/structure/manifest.json`.','']
    report=DOC/'STRUCTURE.md';report.write_text('\n'.join(lines))
    write(OUT/'manifest.json',{'state':'completed','solver_calls':0,'native_models':0,'inputs':inputs,
      'outputs':{relative(OUT/'summary.json'):sha(OUT/'summary.json'),relative(report):sha(report)}})
    print(json.dumps({name:{k:v for k,v in value.items() if k in ['state','member_count','requested_members','ready_members','union_columns','union_rows','union_nonzeros','shared_union_column_fraction','pairwise_exact_column_jaccard']} for name,value in subsets.items()},indent=2))

if __name__=='__main__':main()
