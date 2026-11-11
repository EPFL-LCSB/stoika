"""Equivalent exact constant folding before the qualified rational SMT backend."""
from fractions import Fraction
from census_rational_smt import audit_point, check_proof, commands, digest, negative_qualified, num, rat, solve
from census_rational_smt import prepare as original_prepare


def fold(term):
    op = term[0]
    if op in {'num', 'var', 'boolvar', 'truth'}:
        return term
    args = [fold(t) for t in term[1:]]
    def number(t):
        return Fraction(t[1], t[2])
    if op == 'add':
        constant = sum((number(t) for t in args if t[0] == 'num'), Fraction(0))
        args = [t for t in args if t[0] != 'num']
        if constant: args.append(num(constant))
        return num(0) if not args else args[0] if len(args) == 1 else ['add', *args]
    if op == 'mul':
        if any(t[0] == 'num' and number(t) == 0 for t in args): return num(0)
        if all(t[0] == 'num' for t in args): return num(number(args[0]) * number(args[1]))
        if args[0] == num(1): return args[1]
        if args[1] == num(1): return args[0]
    if op in {'eq', 'iff', 'le', 'ge'} and all(t[0] == 'num' for t in args):
        a, b = [number(t) for t in args]
        return ['truth', {'eq': a == b, 'iff': a == b, 'le': a <= b, 'ge': a >= b}[op]]
    if op in {'eq', 'iff'} and args[0] == args[1]: return ['truth', True]
    if op == 'or':
        if ['truth', True] in args: return ['truth', True]
        args = [t for t in args if t != ['truth', False]]
        return ['truth', False] if not args else args[0] if len(args) == 1 else ['or', *args]
    if op == 'not' and args[0][0] == 'truth': return ['truth', not args[0][1]]
    if op == 'ite' and args[0][0] == 'truth': return args[1] if args[0][1] else args[2]
    return [op, *args]


def prepare(data, counted, epsilon, **query):
    original = original_prepare(data, counted, epsilon, **query)
    assertions = [fold(t) for t in original['assertions']]
    spec = {k: v for k, v in original.items() if k != 'sha256'}
    spec['assertions'] = [t for t in assertions if t != ['truth', True]]
    spec['equivalent_constant_folding'] = {'source_spec_sha256': original['sha256'],
        'original_assertions': len(assertions), 'retained_assertions': len(spec['assertions']),
        'policy': 'Exact rational ground evaluation, neutral-element rewrites and Boolean constant folding only'}
    spec['sha256'] = digest(spec)
    return spec
