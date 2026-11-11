# Version 3 adds independently qualified exact scalar normalization for query-reference binding.
"""Exact rational FBA participation queries and reference-bound CPC checking.

The metabolic input is a frozen continuous linear FBA model. Every floating
coefficient is interpreted as its exact binary rational value. Activity is a
Boolean signed-net-flux predicate. No supports are enumerated. Positive points
are checked with Fraction; negative promotion requires an external refutation
of the saved query, in addition to agreeing exact-arithmetic solver decisions.
"""
from __future__ import annotations

from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re
import subprocess
import time


def rat(value):
    return Fraction.from_float(value) if isinstance(value, float) else Fraction(value)


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def audit_point(data, point, counted, epsilon, *, ceiling=None, unseen=None, fixed_support=None):
    names = {v["name"] for v in data["variables"]}
    if set(point) != names:
        return {"valid": False, "failures": ["incomplete point"]}
    x = {j: Fraction(value) for j, value in point.items()}
    failures = []
    for variable in data["variables"]:
        value = x[variable["name"]]
        if variable["lb"] is not None and value < rat(variable["lb"]):
            failures.append("lower bound: " + variable["name"])
        if variable["ub"] is not None and value > rat(variable["ub"]):
            failures.append("upper bound: " + variable["name"])
    if data.get("indicators") or any(v["type"] != "continuous" for v in data["variables"]):
        raise ValueError("This exact backend supports continuous FBA base rows only")
    for row in data["constraints"]:
        value = sum((rat(c) * x[j] for j, c in row["expression"].items()), Fraction(0))
        if row["lb"] is not None and value < rat(row["lb"]):
            failures.append("row lower: " + row["name"])
        if row["ub"] is not None and value > rat(row["ub"]):
            failures.append("row upper: " + row["name"])
    support = sorted(j for j in counted if x[j])
    if any(abs(x[j]) < rat(epsilon) for j in support):
        failures.append("active flux below floor")
    if ceiling is not None and len(support) > ceiling:
        failures.append("cardinality ceiling")
    if unseen is not None and not set(support).intersection(unseen):
        failures.append("no unseen participant")
    if fixed_support is not None and not set(support) <= set(fixed_support):
        failures.append("fixed support violation")
    return {"valid": not failures, "failures": failures, "support": support,
            "rows_checked": len(data["constraints"]), "variables_checked": len(names),
            "tolerance": 0, "coefficient_scope": "exact binary-rational frozen base"}


def num(value):
    value = rat(value)
    return ["num", value.numerator, value.denominator]


def prepare(data, counted, epsilon, *, ceiling=None, unseen=None, fixed_support=None):
    if data.get("indicators") or any(v["type"] != "continuous" for v in data["variables"]):
        raise ValueError("Continuous FBA base required")
    names = {v["name"] for v in data["variables"]}
    if not set(counted) <= names or rat(epsilon) <= 0:
        raise ValueError("Invalid counted universe or floor")
    if ceiling is not None and (not isinstance(ceiling, int) or ceiling < 0):
        raise ValueError("Invalid absolute ceiling")
    if unseen is not None and not set(unseen) <= set(counted):
        raise ValueError("Unknown unseen reaction")
    fixed = {v["name"]: rat(v["lb"]) for v in data["variables"]
             if v["lb"] is not None and v["lb"] == v["ub"]}
    real_names = sorted(names - set(fixed))
    active_names = sorted(j for j in counted if j not in fixed or fixed[j])
    def flux(j):
        return num(fixed[j]) if j in fixed else ["var", j]
    def active(j):
        return ["boolvar", j] if j in active_names else ["truth", False]
    assertions = []
    for v in data["variables"]:
        for relation, bound in [("ge", v["lb"]), ("le", v["ub"])]:
            if bound is not None:
                assertions.append([relation, flux(v["name"]), num(bound)])
    for row in data["constraints"]:
        terms = [["mul", num(c), flux(j)] for j, c in sorted(row["expression"].items()) if c]
        expression = ["add", *terms] if terms else num(0)
        if row["lb"] is not None and row["lb"] == row["ub"]:
            assertions.append(["eq", expression, num(row["lb"])])
        else:
            if row["lb"] is not None:
                assertions.append(["ge", expression, num(row["lb"])])
            if row["ub"] is not None:
                assertions.append(["le", expression, num(row["ub"])])
    for j in active_names:
        away = ["or", ["ge", flux(j), num(epsilon)], ["le", flux(j), num(-rat(epsilon))]]
        assertions.append(["iff", active(j), away])
        assertions.append(["or", active(j), ["eq", flux(j), num(0)]])
    if ceiling is not None:
        count = ["add", *[["ite", active(j), num(1), num(0)] for j in active_names]] if active_names else num(0)
        assertions.append(["le", count, num(ceiling)])
    if unseen is not None:
        assertions.append(["or", *[active(j) for j in sorted(unseen)]])
    if fixed_support is not None:
        if not set(fixed_support) <= set(counted):
            raise ValueError("Unknown fixed-support reaction")
        assertions += [["not", active(j)] for j in active_names if j not in fixed_support]
    spec = {"real_names": real_names, "active_names": active_names,
            "fixed": {j: str(value) for j, value in sorted(fixed.items())},
            "assertions": assertions,
            "query": {"base_sha256": digest(data), "counted": sorted(counted), "epsilon": str(rat(epsilon)),
                      "ceiling": ceiling, "unseen": None if unseen is None else sorted(unseen),
                      "fixed_support": None if fixed_support is None else sorted(fixed_support)}}
    spec["sha256"] = digest(spec)
    return spec


def _z3_compile(spec, ctx):
    import z3
    x = {j: z3.Real("v_" + str(i), ctx=ctx) for i, j in enumerate(spec["real_names"])}
    a = {j: z3.Bool("a_" + str(i), ctx=ctx) for i, j in enumerate(spec["active_names"])}
    def visit(term):
        op = term[0]
        if op == "num": return z3.RealVal(str(term[1]) + "/" + str(term[2]), ctx=ctx)
        if op == "var": return x[term[1]]
        if op == "boolvar": return a[term[1]]
        if op == "truth": return z3.BoolVal(term[1], ctx=ctx)
        args = [visit(t) for t in term[1:]]
        if op == "add": return z3.Sum(*args)
        if op == "mul": return args[0] * args[1]
        if op in {"eq", "iff"}: return args[0] == args[1]
        if op == "le": return args[0] <= args[1]
        if op == "ge": return args[0] >= args[1]
        if op == "or": return z3.Or(*args) if args else z3.BoolVal(False, ctx=ctx)
        if op == "not": return z3.Not(args[0])
        if op == "ite": return z3.If(*args)
        raise ValueError(op)
    return x, a, [visit(t) for t in spec["assertions"]]


def _cvc5_compile(spec, tm):
    import cvc5
    K = cvc5.Kind
    x = {j: tm.mkConst(tm.getRealSort(), "v_" + str(i)) for i, j in enumerate(spec["real_names"])}
    a = {j: tm.mkConst(tm.getBooleanSort(), "a_" + str(i)) for i, j in enumerate(spec["active_names"])}
    ops = {"add": K.ADD, "mul": K.MULT, "eq": K.EQUAL, "iff": K.EQUAL,
           "le": K.LEQ, "ge": K.GEQ, "or": K.OR, "not": K.NOT, "ite": K.ITE}
    def visit(term):
        op = term[0]
        if op == "num": return tm.mkReal(str(term[1]) + "/" + str(term[2]))
        if op == "var": return x[term[1]]
        if op == "boolvar": return a[term[1]]
        if op == "truth": return tm.mkBoolean(term[1])
        args = [visit(t) for t in term[1:]]
        if op == "add" and len(args) == 1: return args[0]
        if op == "or" and not args: return tm.mkBoolean(False)
        if op == "or" and len(args) == 1: return args[0]
        return tm.mkTerm(ops[op], *args)
    return x, a, [visit(t) for t in spec["assertions"]]


def commands(text):
    """Split top-level SMT/Eunoia commands, respecting strings and comments."""
    result, depth, start, quoted, comment = [], 0, None, False, False
    for i, char in enumerate(text):
        if comment:
            if char == "\n": comment = False
            continue
        if char == '"': quoted = not quoted
        if quoted: continue
        if char == ";": comment = True; continue
        if char == "(":
            if depth == 0: start = i
            depth += 1
        elif char == ")":
            depth -= 1
            if depth < 0: raise ValueError("unbalanced commands")
            if depth == 0: result.append(text[start:i + 1])
    if depth or quoted: raise ValueError("incomplete commands")
    if len(result) == 1 and result[0][1:].lstrip().startswith("("):
        return commands(result[0][1:-1])
    return result


def solve(spec, data, ledger, *, engine, limit_sec, key, folder, seed=0):
    folder = Path(folder)
    artifacts = folder / "artifacts"
    artifacts.mkdir(exist_ok=True)
    query = spec["query"]
    t0 = time.perf_counter()
    point, proof, proof_binding, proof_error, reason = None, None, None, None, None
    if engine == "z3":
        import z3
        ctx = z3.Context()
        solver = z3.SolverFor("QF_LRA", ctx=ctx)
        solver.set(timeout=int(limit_sec * 1000), random_seed=seed, threads=1)
        x, a, assertions = _z3_compile(spec, ctx)
        solver.add(*assertions)
        smt = solver.to_smt2()
        settings = {"logic": "QF_LRA", "timeout_ms": int(limit_sec * 1000), "threads": 1,
                    "random_seed": seed, "proof_production": False}
        version = z3.get_version_string()
    elif engine == "cvc5":
        import cvc5
        tm = cvc5.TermManager()
        solver = cvc5.Solver(tm)
        settings = {"produce-models": "true", "produce-proofs": "true", "incremental": "false",
                    "check-proofs": "true", "check-proofs-complete": "true",
                    "proof-mode": "full-proof-strict", "proof-granularity": "dsl-rewrite",
                    "proof-allow-trust": "false", "tlimit-per": str(int(limit_sec * 1000)), "seed": str(seed)}
        for name, value in settings.items(): solver.setOption(name, value)
        solver.setLogic("QF_LRA")
        x, a, assertions = _cvc5_compile(spec, tm)
        for assertion in assertions: solver.assertFormula(assertion)
        declarations = [f"(declare-const {v} Real)" for v in x.values()]
        declarations += [f"(declare-const {v} Bool)" for v in a.values()]
        smt = "\n".join(["(set-logic QF_LRA)", *declarations,
                         *["(assert " + str(t) + ")" for t in assertions], "(check-sat)"]) + "\n"
        settings = {name: solver.getOption(name) for name in settings}
        settings.update(logic="QF_LRA", threads="single-thread API; no portfolio")
        version = cvc5.__version__
    else:
        raise ValueError(engine)
    smt_path = artifacts / (key + "_" + engine + ".smt2")
    smt_path.write_text(smt)
    native_t0 = time.perf_counter()
    with ledger.call(stage="rational_" + engine, kind="smt",
                     detail={"key": key, "query_sha256": spec["sha256"], "ceiling": query["ceiling"],
                             "unseen_size": None if query["unseen"] is None else len(query["unseen"]),
                             "api_calls": 1, "internal_searches_not_separate_api_calls": True}) as record:
        answer = solver.check() if engine == "z3" else solver.checkSat()
        status = str(answer)
        native_sec = time.perf_counter() - native_t0
        record.done(status=status, runtime_sec=native_sec, solver=engine, version=version, settings=settings)
    if status == "sat":
        if engine == "z3":
            model = solver.model()
            point = {j: str(model.eval(v, model_completion=True).as_fraction()) for j, v in x.items()}
        else:
            point = {j: str(solver.getValue(v).getRealValue()) for j, v in x.items()}
        point.update(spec["fixed"])
    elif status == "unsat" and engine == "cvc5":
        try:
            proofs = solver.getProof(cvc5.ProofComponent.FULL)
            if len(proofs) != 1: raise ValueError("one full refutation required")
            proof_node = proofs[0]
            actual = set(solver.getAssertions())
            proof_binding = {"root_rule": str(proof_node.getRule()),
                             "arguments_are_input_assertions": set(proof_node.getArguments()) <= actual,
                             "input_assertions": len(actual), "root_arguments": len(proof_node.getArguments())}
            proof = solver.proofToString(proof_node, cvc5.ProofFormat.CPC)
            if isinstance(proof, bytes):
                proof = proof.decode("utf-8")
            (artifacts / (key + "_cvc5.raw.cpc")).write_text(proof)
            all_commands = commands(proof)
            declared = {str(v) for v in [*x.values(), *a.values()]}
            kept = []
            for command in all_commands:
                declaration = re.match(r"\(declare-(?:const|fun)\s+(\S+)", command)
                if not declaration or declaration.group(1) not in declared:
                    kept.append(command)
            proof_path = artifacts / (key + "_cvc5.proof.cpc")
            # Reference parsing binds every global proof assumption to the
            # unchanged saved query. Duplicate input declarations are omitted.
            proof_path.write_text('(include "../proof_tools/cpc/Cpc.eo")\n'
                                  '(include "../proof_tools/cpc/expert/CpcExpert.eo")\n'
                                  '(include "../proof_tools/reference_mixed.eo")\n'
                                  '(reference "' + smt_path.name + '" census_ref_normalize)\n' + "\n".join(kept) + "\n")
            proof = str(proof_path.relative_to(folder))
        except (RuntimeError, ValueError) as exc:
            proof_error = str(exc)
            proof = None
    elif status == "unknown":
        reason = solver.reason_unknown() if engine == "z3" else str(answer.getUnknownExplanation())
    audit = None if point is None else audit_point(data, point, query["counted"], Fraction(query["epsilon"]),
                     ceiling=query["ceiling"], unseen=query["unseen"], fixed_support=query["fixed_support"])
    return {"engine": engine, "version": version, "status": status, "native_sec": native_sec,
            "wall_sec": time.perf_counter() - t0, "reason_unknown": reason, "query_sha256": spec["sha256"],
            "point": point, "audit": audit, "proof_file": proof, "proof_binding": proof_binding,
            "proof_export_error": proof_error, "smt_file": str(smt_path.relative_to(folder)),
            "smt_sha256": hashlib.sha256(smt_path.read_bytes()).hexdigest(), "settings": settings}


def check_proof(result, ledger, *, folder, key, limit_sec=60):
    if result["status"] != "unsat" or result["engine"] != "cvc5" or not result["proof_file"]:
        return {"qualified": False, "reason": "no full CPC refutation"}
    folder = Path(folder)
    command = [str(folder / "proof_tools/ethos"), "--require-proof-of-false", result["proof_file"]]
    t0 = time.perf_counter()
    with ledger.call(stage="external_cpc_check", kind="proof_check",
                     detail={"key": key, "query_sha256": result["query_sha256"],
                             "reference_input_required": True}) as record:
        try:
            checked = subprocess.run(command, cwd=folder, text=True, capture_output=True, timeout=limit_sec)
            output = checked.stdout + checked.stderr
            qualified = checked.returncode == 0 and checked.stdout.strip().endswith("correct")
            qualified &= "incomplete" not in output and bool(result["proof_binding"]["arguments_are_input_assertions"])
            status = "correct" if qualified else "rejected"
            code = checked.returncode
        except subprocess.TimeoutExpired:
            output, qualified, status, code = "external checker timeout", False, "timeout", None
        record.done(status=status, runtime_sec=time.perf_counter() - t0, returncode=code,
                    query_sha256=result["query_sha256"])
    log = folder / "artifacts" / (key + "_ethos.log")
    log.write_text(output)
    return {"qualified": qualified, "status": status, "returncode": code,
            "wall_sec": time.perf_counter() - t0, "log_file": str(log.relative_to(folder)),
            "proof_sha256": hashlib.sha256((folder / result["proof_file"]).read_bytes()).hexdigest(),
            "reference_input_required": True, "scope": "External refutation check relative to the pinned CPC calculus; no trusted proof steps"}


def negative_qualified(first, second, proof):
    return bool(first["status"] == second["status"] == "unsat" and
                first["engine"] != second["engine"] and first["query_sha256"] == second["query_sha256"] and
                not first.get("point") and not second.get("point") and proof.get("qualified"))
