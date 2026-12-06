#!/usr/bin/env python
"""One bounded child operation; the parent owns the persistent call ledger."""
from fractions import Fraction
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import time

from census_toolchain import exact_deps, lpx_deps  # docs/census/TOOLCHAIN.md

for dependency in [str(exact_deps()), str(lpx_deps())]:
    sys.path.insert(0, dependency)

from census_mixed_exact import audit_point
from census_rational_smt import _z3_compile, _cvc5_compile, commands
from census_lpx_union import program
from census_smt_translation_audit import audit as audit_smt


def load(path):
    with gzip.open(path, 'rt') as stream: return json.load(stream)


def save(path, value):
    path = Path(path)
    temp = path.with_name(path.name + '.tmp')
    raw = (json.dumps(value, sort_keys=True) + '\n').encode()
    with temp.open('wb') as stream, gzip.GzipFile(filename='', fileobj=stream, mode='wb', mtime=0) as gz:
        gz.write(raw)
    temp.replace(path)


def marker(request):
    Path(request['marker']).write_text(json.dumps({'pid': os.getpid(), 'utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}) + '\n')


def smt(request):
    spec, data, engine = request['spec'], request['data'], request['engine']
    folder, key = Path(request['folder']), request['key']
    artifacts = folder / 'artifacts'
    artifacts.mkdir(exist_ok=True)
    t0 = time.perf_counter()
    proof_binding = proof_file = proof_error = point = reason = None
    if engine == 'z3':
        import z3
        ctx = z3.Context()
        solver = z3.SolverFor('QF_LRA', ctx=ctx)
        settings = {'timeout': int(request['limit_sec'] * 1000), 'random_seed': request['seed'], 'threads': 1}
        solver.set(**settings)
        x, a, assertions = _z3_compile(spec, ctx)
        solver.add(*assertions)
        text = solver.to_smt2()
        version = z3.get_version_string()
    else:
        import cvc5
        tm = cvc5.TermManager()
        solver = cvc5.Solver(tm)
        settings = {'produce-models': 'true', 'produce-proofs': 'true', 'incremental': 'false',
                    'check-proofs': 'true', 'check-proofs-complete': 'true',
                    'proof-mode': 'full-proof-strict', 'proof-granularity': 'dsl-rewrite',
                    'proof-allow-trust': 'false', 'tlimit-per': str(int(request['limit_sec'] * 1000)),
                    'seed': str(request['seed'])}
        for name, value in settings.items(): solver.setOption(name, value)
        solver.setLogic('QF_LRA')
        x, a, assertions = _cvc5_compile(spec, tm)
        for assertion in assertions: solver.assertFormula(assertion)
        text = '\n'.join(['(set-logic QF_LRA)',
                         *[f'(declare-const {v} Real)' for v in x.values()],
                         *[f'(declare-const {v} Bool)' for v in a.values()],
                         *['(assert ' + str(t) + ')' for t in assertions], '(check-sat)']) + '\n'
        version = cvc5.__version__
    smt_path = artifacts / (key + '_' + engine + '.smt2')
    smt_path.write_text(text)
    translation = audit_smt(spec, text)
    marker(request)
    native_t0 = time.perf_counter()
    answer = solver.check() if engine == 'z3' else solver.checkSat()
    native_sec = time.perf_counter() - native_t0
    status = str(answer)
    if status == 'sat':
        if engine == 'z3':
            model = solver.model()
            point = {j: str(model.eval(v, model_completion=True).as_fraction()) for j, v in x.items()}
        else:
            point = {j: str(solver.getValue(v).getRealValue()) for j, v in x.items()}
        point.update(spec['fixed'])
    elif status == 'unknown':
        reason = solver.reason_unknown() if engine == 'z3' else str(answer.getUnknownExplanation())
    elif engine == 'cvc5':
        try:
            proofs = solver.getProof(cvc5.ProofComponent.FULL)
            if len(proofs) != 1: raise ValueError('Exactly one full refutation required')
            node = proofs[0]
            actual = set(solver.getAssertions())
            proof_binding = {'root_rule': str(node.getRule()),
                             'arguments_are_input_assertions': set(node.getArguments()) <= actual,
                             'input_assertions': len(actual), 'root_arguments': len(node.getArguments())}
            proof = solver.proofToString(node, cvc5.ProofFormat.CPC)
            if isinstance(proof, bytes): proof = proof.decode('utf-8')
            (artifacts / (key + '_cvc5.raw.cpc')).write_text(proof)
            declared = {str(v) for v in [*x.values(), *a.values()]}
            kept = []
            for command in commands(proof):
                declaration = re.match(r'\(declare-(?:const|fun)\s+(\S+)', command)
                if not declaration or declaration.group(1) not in declared: kept.append(command)
            path = artifacts / (key + '_cvc5.proof.cpc')
            path.write_text('(include "../proof_tools/cpc/Cpc.eo")\n'
                            '(include "../proof_tools/cpc/expert/CpcExpert.eo")\n'
                            '(include "../proof_tools/reference_mixed.eo")\n'
                            '(reference "' + smt_path.name + '" census_ref_normalize)\n' + '\n'.join(kept) + '\n')
            proof_file = str(path.relative_to(folder))
        except (ValueError, RuntimeError) as exc:
            proof_error = str(exc)
    q = spec['query']
    checked = None if point is None else audit_point(data, point, q['counted'], Fraction(q['epsilon']),
                   ceiling=q['ceiling'], unseen=q['unseen'], fixed_support=q['fixed_support'])
    return {'engine': engine, 'version': version, 'status': status, 'query_sha256': spec['sha256'],
            'point': point, 'audit': checked, 'proof_file': proof_file, 'proof_binding': proof_binding,
            'proof_export_error': proof_error, 'smt_file': str(smt_path.relative_to(folder)),
            'smt_sha256': hashlib.sha256(text.encode()).hexdigest(), 'translation_audit': translation,
            'settings': settings, 'reason_unknown': reason, 'native_sec': native_sec,
            'worker_wall_sec': time.perf_counter() - t0}


def brave(request):
    import clingo
    from clingo import ast
    from clingolpx import ClingoLPXTheory
    t0 = time.perf_counter()
    data, counted = request['data'], request['counted']
    encoding, mapping = program(data, counted, request['epsilon'], request['ceiling'])
    if 'program_override' in request: encoding = request['program_override']
    artifacts = Path(request['folder']) / 'artifacts'
    artifacts.mkdir(exist_ok=True)
    program_path = artifacts / (request['key'] + '.lp')
    program_path.write_text(encoding)
    theory = ClingoLPXTheory()
    for option, setting in request.get('lpx_configuration', {}).items(): theory.configure(option, setting)
    control = clingo.Control(['--enum-mode=' + request.get('enum_mode', 'brave'), '--models=0', '--parallel-mode=1', f"--seed={request['seed']}"])
    theory.register(control)
    with ast.ProgramBuilder(control) as builder:
        ast.parse_string(encoding, lambda statement: theory.rewrite_ast(statement, builder.add))
    control.ground([('base', [])])
    theory.prepare(control)
    known, consequences, errors, updates = set(), set(), [], []
    checkpoint = Path(request['checkpoint'])
    def on_model(model):
        theory.on_model(model)
        atoms = {mapping['active_names'][symbol.arguments[0].number] for symbol in model.symbols(shown=True)}
        point = dict(mapping['fixed'])
        for symbol in model.symbols(theory=True):
            if symbol.match('__lpx', 2):
                variable, value = symbol.arguments
                if variable.match('v', 1): point[mapping['real_names'][variable.arguments[0].number]] = str(Fraction(value.string))
        for j in mapping['real_names']: point.setdefault(j, '0')
        audit = audit_point(data, point, counted, request['epsilon'], ceiling=request['ceiling'])
        new_atoms = atoms - consequences
        if not audit['valid'] or not new_atoms <= set(audit['support']):
            errors.append({'failures': audit['failures'], 'unwitnessed_new_atoms': sorted(new_atoms - set(audit.get('support', [])))})
        if audit['valid']: known.update(audit['support'])
        consequences.update(atoms)
        update = {'elapsed_sec': time.perf_counter() - t0, 'type': str(model.type),
                  'atoms': sorted(atoms), 'point': point, 'audit': audit}
        updates.append(update)
        with checkpoint.open('a') as stream:
            stream.write(json.dumps(update, sort_keys=True) + '\n'); stream.flush(); os.fsync(stream.fileno())
        return not errors
    marker(request)
    native_t0 = time.perf_counter()
    result = control.solve(on_model=on_model, on_statistics=theory.on_statistics)
    return {'engine': 'clingo_lpx_brave', 'version': {'clingo': clingo.__version__, 'lpx': list(theory.version())},
            'status': 'exhausted' if result.exhausted else 'interrupted',
            'satisfiable': result.satisfiable, 'interrupted': result.interrupted,
            'proposed_closed': bool(result.exhausted and not errors and known == consequences),
            'a_minus': sorted(known), 'brave_atoms': sorted(consequences), 'errors': errors, 'updates': updates,
            'statistics': control.statistics, 'mapping': mapping,
            'program_file': str(program_path.relative_to(Path(request['folder']))),
            'program_sha256': hashlib.sha256(encoding.encode()).hexdigest(),
            'native_sec': time.perf_counter() - native_t0, 'worker_wall_sec': time.perf_counter() - t0}


def main():
    request = load(Path(sys.argv[1]))
    try:
        result = smt(request) if request['kind'] == 'smt' else brave(request)
    except Exception as exc:
        import traceback
        result = {'status': 'error', 'error': repr(exc), 'traceback': traceback.format_exc(),
                  'point': None, 'audit': None, 'proof_file': None, 'engine': request.get('engine', 'clingo_lpx_brave')}
    save(request['output'], result)


if __name__ == '__main__': main()
