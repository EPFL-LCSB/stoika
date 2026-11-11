"""An analytical truth oracle checks open-set difference evidence."""
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/census'))
from census_participation_bounds import lost_participants


def subsets():
    return [set(j for j, present in zip(['a', 'b', 'c'], mask) if present)
            for mask in product([False, True], repeat=3)]


def test_every_small_truth_and_sound_partial_enclosure():
    sets = subsets()
    for nt in sets:
        for rt in sets:
            if not rt <= nt: continue
            for ni in sets:
                if not ni <= nt: continue
                for no in sets:
                    if not nt <= no: continue
                    for ri in sets:
                        if not ri <= rt: continue
                        for ro in sets:
                            if not rt <= ro: continue
                            bounds = lost_participants(ni, no, ri, ro)
                            assert set(bounds['inner']) <= nt - rt <= set(bounds['outer'])


def test_subtracting_incomplete_inner_sets_cannot_prove_loss():
    bounds = lost_participants({'a', 'c'}, {'a', 'b', 'c'}, {'a'}, {'a', 'b', 'c'})
    assert bounds['inner'] == []
    assert bounds['outer'] == ['b', 'c']
