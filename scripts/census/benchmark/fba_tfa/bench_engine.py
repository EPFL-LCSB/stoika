"""Discovery engine and the negative-qualification pipeline shared by every arm.

Discovery (all arms): one incremental z3 4.15.8 QF_LRA solver per family and run,
threads=1, random_seed = run seed, built from the CENSUS spec of the frozen family
by the archived compiler (``census_rational_smt._z3_compile``). Cuts are added as
permanent clauses; patterns and unseen disjunctions are passed as assumptions or
guarded clauses. Every check gets the remaining arm deadline as its timeout. A z3
model is an exact rational point; it is still re-validated (level W).

Qualification of a negative (level Q, the existing CENSUS policy): the saved query
spec is solved by a fresh z3 worker and a fresh cvc5 worker (the archived
``census_validation_worker.py``, run as children in the arm's own process
group, killed at the remaining deadline), and the cvc5 CPC proof is checked by
Ethos through the archived ``census_rational_smt.check_proof``.
``census_rational_smt.negative_qualified`` decides. Anything else is unresolved.
"""
from __future__ import annotations

from fractions import Fraction
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import bench_common as bc
from census_rational_smt import _z3_compile, check_proof, negative_qualified

MIN_QUERY_SEC = 0.5  # below this remaining time a query is not started (recorded as deadline)


def _children_cpu() -> float:
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def _self_cpu() -> float:
    r = resource.getrusage(resource.RUSAGE_SELF)
    return r.ru_utime + r.ru_stime


class Z3Session:
    """Incremental exact discovery solver over one frozen family and ceiling."""

    def __init__(self, spec: dict, *, seed: int):
        import z3
        self.z3 = z3
        t0 = time.perf_counter()
        self.spec = spec
        self.ctx = z3.Context()
        self.solver = z3.SolverFor("QF_LRA", ctx=self.ctx)
        self.solver.set(random_seed=int(seed), threads=1)
        self.x, self.a, assertions = _z3_compile(spec, self.ctx)
        self.solver.add(*assertions)
        self.n_guards = 0
        self.version = z3.get_version_string()
        self.compile_sec = time.perf_counter() - t0

    def compile(self, term):
        stub = {"real_names": self.spec["real_names"], "active_names": self.spec["active_names"],
                "assertions": [term]}
        return _z3_compile(stub, self.ctx)[2][0]

    def add(self, term) -> None:
        self.solver.add(self.compile(term))

    def guard(self, term):
        """A fresh Boolean g with g => term asserted; check([g]) asks term without keeping it."""
        self.n_guards += 1
        g = self.z3.Bool("census_bench_guard_" + str(self.n_guards), ctx=self.ctx)
        self.solver.add(self.z3.Implies(g, self.compile(term)))
        return g

    def check(self, assumptions=(), *, timeout_sec: float) -> dict:
        lits = [self.compile(t) if isinstance(t, list) else t for t in assumptions]
        self.solver.set(timeout=max(1, int(timeout_sec * 1000)))
        t0 = time.perf_counter()
        c0 = _self_cpu()
        answer = self.solver.check(*lits)
        native = time.perf_counter() - t0
        status = str(answer)
        point = reason = None
        if status == "sat":
            model = self.solver.model()
            point = {j: str(model.eval(v, model_completion=True).as_fraction()) for j, v in self.x.items()}
            point.update(self.spec["fixed"])
        elif status == "unknown":
            reason = self.solver.reason_unknown()
        return {"engine": "z3_incremental", "version": self.version, "status": status, "point": point,
                "reason_unknown": reason, "native_sec": native, "cpu_sec": _self_cpu() - c0,
                "wall_sec": time.perf_counter() - t0,  # incl. model extraction, the same window as cpu_sec
                "timeout_sec": timeout_sec}


def run_worker(spec: dict, data: dict, *, engine: str, seed: int, folder: Path, key: str,
               limit_sec: float, ledger) -> dict:
    """One archived exact worker in this process group, killed at ``limit_sec``."""
    folder = Path(folder)
    inp = folder / "requests" / (key + ".json.gz")
    output = folder / "raw" / (key + "_worker.json.gz")
    marker = folder / "requests" / (key + "_started.json")
    request = {"kind": "smt", "spec": spec, "data": data, "engine": engine, "seed": int(seed),
               "folder": str(folder), "key": key, "limit_sec": float(limit_sec), "marker": str(marker),
               "output": str(output), "checkpoint": str(folder / "raw" / (key + "_points.jsonl"))}
    bc.save(inp, request, indent=None)
    output.parent.mkdir(parents=True, exist_ok=True)
    (folder / "logs").mkdir(exist_ok=True)
    t0 = time.perf_counter()
    c0 = _children_cpu()
    killed = False
    with ledger.call(stage="worker_" + engine, kind="smt",
                     detail={"key": key, "query_sha256": spec["sha256"], "limit_sec": limit_sec}) as record:
        with (folder / "logs" / (key + ".log")).open("w") as stream:
            # No new session: the worker stays in the arm's process group, so the driver's
            # group deadline covers it; on its own limit it is killed by PID (our child).
            child = subprocess.Popen([sys.executable, str(bc.WORKER), str(inp)], cwd=bc.REPO,
                                     stdout=stream, stderr=subprocess.STDOUT)
            try:
                child.wait(timeout=limit_sec)
            except subprocess.TimeoutExpired:
                child.kill()
                child.wait()
                killed = True
        if output.exists() and not killed:
            result = bc.load(output)
        else:
            result = {"engine": engine, "status": "process_timeout" if killed else "worker_error",
                      "point": None, "audit": None, "proof_file": None, "query_sha256": spec["sha256"]}
        result.update(process_wall_sec=time.perf_counter() - t0, process_cpu_sec=_children_cpu() - c0,
                      killed_at_deadline=killed, returncode=child.returncode,
                      worker_input=str(inp.relative_to(folder)), worker_log=str(Path("logs") / (key + ".log")))
        record.done(status=result.get("status"), runtime_sec=result["process_wall_sec"],
                    cpu_sec=result["process_cpu_sec"], killed=killed, returncode=child.returncode)
    bc.save(output, result, indent=None)
    return result


def qualify(spec: dict, family, *, seed: int, folder: Path, key: str, remaining, ledger,
            validate, z3_result=None) -> dict:
    """Decide one saved query at level Q / W / unresolved, inside the remaining arm deadline.

    ``remaining()`` returns the seconds left; ``validate(point)`` returns the W-level report.
    ``z3_result``: an archived-worker z3 result on this very spec (same sha256), already paid
    for by the caller; it is then used as the z3 leg instead of a second identical run.
    """
    folder = Path(folder)
    bc.save(folder / "queries" / (key + "_spec.json.gz"), spec, indent=None)
    out = {"key": key, "query_sha256": spec["sha256"], "label": "unresolved", "z3": None, "cvc5": None,
           "proof_check": None, "positive": None, "cost": {}}
    cost = out["cost"]

    def brief(r):
        keep = ("engine", "version", "status", "native_sec", "process_wall_sec", "process_cpu_sec",
                "killed_at_deadline", "returncode", "reason_unknown", "query_sha256", "smt_file",
                "smt_sha256", "proof_file", "proof_binding", "proof_export_error", "translation_audit", "error")
        return {k: r.get(k) for k in keep if k in r}

    if z3_result is not None and z3_result.get("query_sha256") == spec["sha256"] and z3_result.get("engine") == "z3":
        z = z3_result
        out["z3_reused_from_caller"] = True
        cost.update(solver_processes=0)
    else:
        if remaining() < MIN_QUERY_SEC:
            out["reason"] = "deadline before qualification"
            return out
        z = run_worker(spec, family.data, engine="z3", seed=seed, folder=folder, key=key + "_z3",
                       limit_sec=remaining(), ledger=ledger)
        cost.update(qualification_z3_wall_sec=z["process_wall_sec"], qualification_z3_cpu_sec=z["process_cpu_sec"],
                    solver_processes=1)
    out["z3"] = brief(z)
    if z.get("status") == "sat" and z.get("point"):
        out["positive"] = validate(z["point"])
        out["positive_point_file"] = str(Path("raw") / (key + "_z3_worker.json.gz"))
        out["label"] = "exact_point" if out["positive"]["valid"] else "rejected_witness"
        return out
    if z.get("status") != "unsat":
        out["reason"] = "z3 did not return unsat: " + str(z.get("status"))
        return out
    if remaining() < MIN_QUERY_SEC:
        out["reason"] = "deadline before cvc5"
        return out
    c = run_worker(spec, family.data, engine="cvc5", seed=seed, folder=folder, key=key + "_cvc5",
                   limit_sec=remaining(), ledger=ledger)
    out["cvc5"] = brief(c)
    cost.update(proof_production_wall_sec=c["process_wall_sec"], proof_production_cpu_sec=c["process_cpu_sec"],
                solver_processes=cost.get("solver_processes", 0) + 1)
    if c.get("proof_file"):
        cost["proof_bytes"] = (folder / c["proof_file"]).stat().st_size
    if c.get("status") == "sat" and c.get("point"):
        out["positive"] = validate(c["point"])
        out["label"] = "contradiction" if out["positive"]["valid"] else "rejected_witness"
        out["reason"] = "z3 unsat but cvc5 returned a point"
        return out
    if c.get("status") != "unsat" or not c.get("proof_file"):
        out["reason"] = "no complete cvc5 refutation: " + str(c.get("status")) + \
                        ("" if not c.get("proof_export_error") else "; export error " + c["proof_export_error"])
        return out
    if remaining() < MIN_QUERY_SEC:
        out["reason"] = "deadline before the external proof check"
        return out
    c0 = _children_cpu()
    proof = check_proof(c, ledger, folder=folder, key=key, limit_sec=remaining())
    cost.update(checking_wall_sec=proof.get("wall_sec"), checking_cpu_sec=_children_cpu() - c0, checker_processes=1)
    out["proof_check"] = proof
    if negative_qualified(z, c, proof):
        out["label"] = "qualified_negative"
    else:
        out["reason"] = "proof check " + str(proof.get("status"))
    return out


ETHOS_SHA256 = "4b229782327b26b6343762b8406cbc1f3625194aedbe5220c3d300caf90d566c"  # manifest.json: tools.ethos


def ensure_proof_tools() -> dict:
    """One copy of the pinned CPC signatures and Ethos in the experiment folder, hash-checked."""
    import shutil
    target = bc.EXPERIMENT / "proof_tools"
    if not target.exists():
        shutil.copytree(bc.PROOF_TOOLS_SOURCE, target, symlinks=False)
    digest = bc.sha256_file(target / "ethos")
    if digest != ETHOS_SHA256:
        raise RuntimeError("Ethos binary hash differs from the manifest: " + digest)
    return {"proof_tools": str(target.relative_to(bc.REPO)), "ethos_sha256": digest,
            "source": str(bc.PROOF_TOOLS_SOURCE.relative_to(bc.REPO))}


def link_proof_tools(folder: Path) -> None:
    """Each run folder sees the experiment's single copy of the pinned proof tools."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    target = bc.EXPERIMENT / "proof_tools"
    if not target.exists():
        ensure_proof_tools()
    link = folder / "proof_tools"
    if not link.exists():
        os.symlink(os.path.relpath(target, folder), link)


def fraction_point(point: dict) -> dict:
    return {k: Fraction(v) for k, v in point.items()}
