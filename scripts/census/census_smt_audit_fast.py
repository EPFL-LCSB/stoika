"""Indexed, independent, solver-free audit of the actual exported SMT-LIB assertions.

Parse each engine's text, resolve simultaneous let bindings, normalize exact
scalars and commutative syntax, and compare the multiset with the neutral
query. This audit does not rely on a solver's pretty-printer or parser.
"""
from collections import Counter
from fractions import Fraction
import json
import re
from census_rational_smt_reduced import fold


def parse(text):
    text = re.sub(r';[^\n]*', '', text)
    tokens = re.findall(r'\(|\)|[^\s()]+', text)
    stack, result = [], []
    for token in tokens:
        if token == '(':
            stack.append([])
        elif token == ')':
            if not stack: raise ValueError('Unbalanced SMT text')
            expression = stack.pop()
            (stack[-1] if stack else result).append(expression)
        else:
            if not stack: raise ValueError('Token outside a command')
            stack[-1].append(token)
    if stack: raise ValueError('Unclosed SMT text')
    return result


def decode(term, symbols, bindings=None):
    bindings = {} if bindings is None else bindings
    if isinstance(term, str):
        if term in bindings: return bindings[term]
        if term in symbols: return symbols[term]
        if term in {'true', 'false'}: return ['truth', term == 'true']
        try:
            value = Fraction(term)
            return ['num', value.numerator, value.denominator]
        except ValueError as exc:
            raise ValueError('Unknown SMT atom: ' + term) from exc
    op, *args = term
    if op == 'let':
        inner = dict(bindings)
        for name, value in args[0]: inner[name] = decode(value, symbols, bindings)
        return decode(args[1], symbols, inner)
    values = [decode(t, symbols, bindings) for t in args]
    if op in {'/', '-'}:
        if op == '/' and len(values) == 2 and all(t[0] == 'num' for t in values):
            a, b = [Fraction(t[1], t[2]) for t in values]
            value = a / b
            return ['num', value.numerator, value.denominator]
        if op == '-' and len(values) == 1:
            return fold(['mul', ['num', -1, 1], values[0]])
        raise ValueError('Unsupported arithmetic form')
    operators = {'+': 'add', '*': 'mul', '=': 'eq', '<=': 'le', '>=': 'ge',
                 'or': 'or', 'not': 'not', 'ite': 'ite'}
    if op not in operators: raise ValueError('Unexpected SMT operator: ' + op)
    return [operators[op], *values]


def canonical(term):
    term = fold(term)
    op = term[0]
    if op in {'num', 'truth', 'var', 'boolvar'}: return tuple(term)
    args = [canonical(t) for t in term[1:]]
    if op == 'iff': op = 'eq'
    if op == 'ge': op, args = 'le', list(reversed(args))
    if op in {'add', 'mul', 'or'}:
        args = [part for a in args for part in (a[1:] if a[0] == op else [a])]
    if op in {'add', 'mul', 'or', 'eq'}:
        args.sort(key=repr)
    return (op, *args)


def audit(spec, text):
    symbols = {'v_' + str(i): ['var', j] for i, j in enumerate(spec['real_names'])}
    symbols.update({'a_' + str(i): ['boolvar', j] for i, j in enumerate(spec['active_names'])})
    declared, assertions = {}, []
    for command in parse(text):
        op, *args = command
        if op in {'declare-const', 'declare-fun'}:
            name, sort = args[0], args[-1]
            if op == 'declare-fun' and args[1] != []: raise ValueError('Nonconstant declaration')
            if name not in symbols or name in declared: raise ValueError('Unknown or duplicate declaration')
            expected = 'Real' if symbols[name][0] == 'var' else 'Bool'
            if sort != expected: raise ValueError('Changed variable sort')
            declared[name] = sort
        elif op == 'assert':
            assertions.append(canonical(decode(args[0], symbols)))
        elif op not in {'set-info', 'set-logic', 'check-sat'}:
            raise ValueError('Unexpected SMT command: ' + op)
    expected = Counter(canonical(t) for t in spec['assertions'])
    actual = Counter(assertions)
    if actual != expected:
        raise ValueError('Exported assertions differ: missing=' + str(sum((expected - actual).values())) +
                         ', added=' + str(sum((actual - expected).values())))
    reverse_symbols = {tuple(value): name for name, value in symbols.items()}
    used = set()
    def visit(t):
        if t[0] in {'var', 'boolvar'}:
            used.add(reverse_symbols[t])
        elif t[0] not in {'num', 'truth'}:
            for a in t[1:]: visit(a)
    for t in assertions: visit(t)
    if not used <= set(declared): raise ValueError('Used symbol has no declaration')
    return {'valid': True, 'assertions_checked': len(assertions), 'declarations_checked': len(declared),
            'query_sha256': spec['sha256'], 'scope': 'Independent SMT-LIB parsing and exact assertion-multiset comparison'}
