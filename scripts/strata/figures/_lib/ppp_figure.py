#!/usr/bin/env python3
"""Keep the earlier PPP example, using neutral condition colours in S14."""
from datetime import datetime, timezone
import copy
import hashlib
import importlib.util
import json
from pathlib import Path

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

OUT = ROOT / 'figures/strata/cohort'
RES = ROOT / 'results/strata/cohort'


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    producer = ROOT / 'scripts/strata/figures/_lib/physiology_primitives.py'
    spec = importlib.util.spec_from_file_location('v9_PPP_primitives_read_only',producer)
    old = importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
    old.GREY, old.GREEN, old.SKY = '#88959e','#183047','#61717d'
    old.COLORS = {'baseline':old.GREY,'published_PPP_interval':old.GREEN}
    old.configure_style()
    source = json.loads(old.SOURCE.read_text());report=json.loads(old.REPORT.read_text())
    old.validate_report(source,report)
    fig,ax = old.figure();old.source_map(ax,source);old.legend(ax)
    old.growth(fig,ax,report);old.ranges(fig,ax,report)
    qa=old.check_text(fig);formats={}
    for ext in ['pdf','svg','png']:
        p=OUT/('figS14_PPP_projection.'+ext)
        meta={'Creator':'STRATA preserved PPP example','CreationDate':None,'ModDate':None} if ext=='pdf' else {'Creator':'STRATA preserved PPP example','Date':None} if ext=='svg' else {'Software':'STRATA preserved PPP example'}
        fig.savefig(p,dpi=450,bbox_inches=None,metadata=meta)
        formats[ext]={'path':recorded_name(str(p.relative_to(ROOT))),'sha256':sha(p)}
    previous=ROOT/'results/strata/edit_routes/figure_manifest_complete.json'
    record=copy.deepcopy(json.loads(previous.read_text())['figures']['fig7_physiology'])
    record['latex_labels']=['fig:supp_PPP_projection'];record['formats']=formats
    record['pdf']=formats['pdf']['path'];record['output_sha256']=formats['pdf']['sha256'];record['qa']=qa
    record['caption_facts']['mapping_arrows']='The dark path denotes positive oxidative PPP entry; source reversibility and all numerical results remain unchanged.'
    record['caption_facts']['treatment_palette']='Neutral grey/dark ink distinguish constraint sets; operation colours are not software or treatment identities.'
    record['previous_main_figure']='Figure7 in the reviewed v9 edition; numerical inputs and outputs unchanged.'
    record['numerical_data_unchanged']=True
    manifest={'created_utc':datetime.now(timezone.utc).isoformat(),
              'producer':recorded_name(str(Path(__file__).relative_to(ROOT))),'producer_sha256':sha(__file__),
              'new_solver_calls':0,'input_sha256':{recorded_name(str(p.relative_to(ROOT))):sha(p) for p in [producer,previous,old.SOURCE,old.REPORT]},
              'figures':{'figS14_PPP_projection':record}}
    (RES/'manifest_PPP_supplement.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Preserved PPP results as Supplementary FigureS14; neutral treatment palette; zero solves.')


if __name__=='__main__':main()
