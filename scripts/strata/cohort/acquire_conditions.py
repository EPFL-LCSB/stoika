#!/usr/bin/env python3
"""Download the author-maintained AGORA2 diet definitions; never run an optimizer.

The diet files are not bundled. With ``manifest.json`` present (as in a release),
each missing source is downloaded from its pinned URL and every file is checked
against its pinned SHA-256; without it, the sources are downloaded and the
manifest is written.
"""
from pathlib import Path
import hashlib
import json
import subprocess

ROOT = Path(__file__).resolve().parents[3]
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


DATA = ROOT / 'data/media/diets'
PAPERS = '66cd3db69759b231d1878ec73a71b4e558e9fe82'
TOOLBOX = '67c790dbac809d9d891fdbafc33e18c21fc9bddc'
BASE = f'https://raw.githubusercontent.com/opencobra/COBRA.papers/{PAPERS}'
URLS = {
    'WesternDietAGORA2.txt': f'{BASE}/2018_microbiomeModelingToolbox/input/WesternDietAGORA2.txt',
    'HighFiberDietAGORA2.txt': f'{BASE}/2018_microbiomeModelingToolbox/input/HighFiberDietAGORA2.txt',
    'WesternDietAGORA_2017.txt': f'{BASE}/2017_AGORA/WesternDietAGORA.txt',
    'HighFiberDietAGORA_2017.txt': f'{BASE}/2017_AGORA/HighFiberDietAGORA.txt',
    'input_README.txt': f'{BASE}/2018_microbiomeModelingToolbox/input/README.txt',
    'useDiet.m': f'https://raw.githubusercontent.com/opencobra/cobratoolbox/{TOOLBOX}/src/analysis/multiSpecies/microbiomeModelingToolbox/pairwiseInteractionModeling/useDiet.m',
    'AGORA2017_supplement.pdf': 'https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnbt.3703/MediaObjects/41587_2017_BFnbt3703_MOESM2_ESM.pdf',
    'individual_diet_tutorial.html': f'https://raw.githubusercontent.com/opencobra/cobratoolbox/{TOOLBOX}/documentation/source/_static/tutorials/analysis/simulateAGORAGrowthInDiets/tutorial_simulateAGORAGrowthInDiets.html',
}


def parse_diet(path):
    result = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip():
            continue
        name, value = line.split()
        assert name.startswith('EX_')
        if name in result:
            assert result[name] == float(value), 'Conflicting duplicate medium constraint'
        result[name] = float(value)
        assert result[name] <= 0
    return result


def main():
    DATA.mkdir(parents=True, exist_ok=True)
    manifest = DATA / 'manifest.json'
    if manifest.exists():
        old = json.loads(manifest.read_text())
        for item in old['sources']:
            path = _in_archive(ROOT, item['path'])
            if not path.exists():
                path.parent.mkdir(parents=True, exist_ok=True)
                subprocess.run(['curl', '-L', '--fail', '--silent', '--show-error', item['url'],
                                '-o', str(path)], check=True)
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            if digest != item['sha256']:
                raise SystemExit(f"{item['path']}: SHA-256 {digest} is not the pinned {item['sha256']}")
        print('Condition sources present and verified against the pinned manifest.')
        return
    sources = []
    for name, url in URLS.items():
        path = DATA / name
        if not path.exists():
            subprocess.run(['curl', '-L', '--fail', '--silent', '--show-error', url, '-o', str(path)], check=True)
        sources.append({'path': str(path.relative_to(ROOT)), 'url': url,
                        'sha256': hashlib.sha256(path.read_bytes()).hexdigest(), 'bytes': path.stat().st_size})
    differences = {}
    for stem in ('WesternDiet', 'HighFiberDiet'):
        old, new = parse_diet(DATA / f'{stem}AGORA_2017.txt'), parse_diet(DATA / f'{stem}AGORA2.txt')
        differences[stem] = {'added': {k:v for k,v in new.items() if k not in old},
                             'removed': {k:v for k,v in old.items() if k not in new},
                             'changed': {k:[old[k],v] for k,v in new.items() if k in old and old[k] != v},
                             'n_constraints': len(new)}
    record = {'schema_version': 1, 'papers_commit': PAPERS, 'toolbox_commit': TOOLBOX,
              'sources': sources, 'agora2_vs_2017_resources': differences,
              'conditions': ['western_anoxic', 'high_fiber_anoxic'],
              'units': 'mmol gDW^-1 h^-1',
              'unit_basis': 'Magnusdottir et al. 2017 Supplementary Table 12 (PDF page 29) explicitly defines individual-model diet uptake units; retain the author-maintained AGORA2 adaptations without numerical rescaling.',
              'unit_caveat': 'The 2018 folder README describes generic VMH Diet Designer human/day inputs. This study uses the separately named AGORA2 adaptations of the individual-model AGORA diets, not those generic community diet files.',
              'application': 'Implements the diet rule of the COBRA Toolbox function useDiet (Heirendt et al. 2019) for an individual model: set all EX_ lower bounds to zero, then apply the diet lower bounds of the exchanges present by exact ID; retain upper and nonexchange bounds. No added oxygen, no aliases, no source objective changes.',
              'primary_paper': 'https://doi.org/10.1038/nbt.3703',
              'agora2_paper': 'https://doi.org/10.1038/s41587-022-01628-0',
              'scope': 'Published computational nutrient conditions, not an experimental validation or a human dietary dose model.'}
    manifest.write_text(json.dumps(record, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'sources': len(sources), 'differences': differences}))


if __name__ == '__main__':
    import argparse as _argparse
    _p = _argparse.ArgumentParser(description=__doc__, formatter_class=_argparse.RawDescriptionHelpFormatter)
    _p.parse_args()
    main()
