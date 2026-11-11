"""Equivalent Boolean unary counters for exact cardinality qualification.

The counter is established SAT machinery, not a new CENSUS algorithm. Its
helper Booleans express whether each prefix contains at least j active bits.
"""
from copy import deepcopy
from census_mixed_exact import prepare as arithmetic_prepare
from census_rational_smt_reduced import fold
from census_rational_smt import digest


def prepare(data, counted, epsilon, *, ceiling=None, unseen=None, fixed_support=None):
    spec=arithmetic_prepare(data,counted,epsilon,ceiling=None,unseen=unseen,fixed_support=fixed_support)
    spec.pop('sha256');spec['query']['ceiling']=ceiling
    names=list(spec['active_names'])
    if any(j.startswith('__census_counter_') for j in names):raise ValueError('Counter namespace collision')
    definitions=[]
    if ceiling is not None:
        if not isinstance(ceiling,int) or ceiling<0:raise ValueError('Invalid ceiling')
        if ceiling==0:
            spec['assertions'] += [['not',['boolvar',j]] for j in names]
        elif ceiling<len(names):
            previous={0:['truth',True]}
            for i,j in enumerate(names):
                current={0:['truth',True]}
                for k in range(1,min(ceiling+1,i+1)+1):
                    take=['not',['or',['not',['boolvar',j]],['not',previous.get(k-1,['truth',False])]]]
                    value=fold(['or',previous.get(k,['truth',False]),take])
                    helper='__census_counter_'+str(i)+'_'+str(k)
                    spec['active_names'].append(helper)
                    definitions.append(['iff',['boolvar',helper],value])
                    current[k]=['boolvar',helper]
                previous=current
            spec['assertions'] += definitions + [['not',previous[ceiling+1]]]
    spec['cardinality_encoding']={'kind':'equivalent prefix unary Boolean counter',
                                 'counted_activity_bits':names,'helper_definitions':len(definitions)}
    spec['sha256']=digest(spec)
    return spec
