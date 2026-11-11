"""Exhaust all small support assignments against the cardinality predicate."""
import itertools
import sys
from pathlib import Path
from fractions import Fraction
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'scripts/census'))
sys.path.insert(0,str(Path(__file__).resolve().parent))
from census_boolean_cardinality import prepare
from test_mixed_exact_validation import evaluate


def test_all_small_supports_and_ceilings_match_integer_counts():
    for n in range(1,6):
        names=['r'+str(i) for i in range(n)]
        data={'name':'counter','variables':[{'name':j,'lb':0.,'ub':1.,'type':'continuous'} for j in names],
              'constraints':[],'indicators':[]}
        for ceiling in range(n+1):
            spec=prepare(data,names,1.,ceiling=ceiling)
            for values in itertools.product([False,True],repeat=n):
                active=dict(zip(names,values));point={j:Fraction(int(v)) for j,v in active.items()}
                for t in spec['assertions']:
                    if t[0]=='iff' and t[1][0]=='boolvar' and t[1][1].startswith('__census_counter_'):
                        active[t[1][1]]=bool(evaluate(t[2],point,active))
                permitted=all(evaluate(t,point,active) for t in spec['assertions'])
                assert permitted==(sum(values)<=ceiling)
