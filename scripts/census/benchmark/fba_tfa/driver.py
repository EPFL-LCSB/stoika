#!/usr/bin/env python
"""Driver of the controlled FBA/TFA benchmark: plan, process groups, deadlines, ledger, resume.

Each planned run (arm x ceiling x seed) is one process group (``arm_runner.py`` started
with a new session). The driver enforces, for the whole group:
  * a hard wall deadline (``--budget-s``) that covers every child (z3/cvc5 workers, Ethos);
  * a memory limit: RLIMIT_AS = ``--memory-gib`` on every process of the group, plus a
    monitor on the summed RSS of the group (exceeding it is ``memory_failure``).
It terminates only the group it started, by recorded process-group id, with
``run_ownership.terminate_process_group`` (SIGTERM, then SIGKILL). Machine load, group
RSS and group CPU are sampled once per second.

Runs execute sequentially. Blocks are seed-major over ``--ceilings`` and ``--seeds``;
within a block the arms are sorted by sha256('<order-seed>|C|seed|arm'). A run starts
only if the remaining global budget is at least its full per-run budget; otherwise it
is recorded as not started. Re-running the same command resumes: runs with a final
record are skipped, an interrupted attempt (no final record) is renamed, kept, and the
run is repeated from scratch under the same limits. The global limit is cumulative over
invocations (global_clock.json); a resume refuses to run when the benchmark code, the
frozen family bundles or the manifest differ from the fingerprint recorded in plan.json.

Usage:
  python scripts/census/benchmark/fba_tfa/driver.py --arms A,B,C,D,E --ceilings 36 --seeds 0 \
      --budget-s 300 --memory-gib 8 --global-limit-s 21600 \
      --order-seed fba_tfa_benchmark_20261126 --out results/census/fba_tfa_benchmark/pilot
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import shlex
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bench_common as bc  # noqa: E402
from bench_engine import ensure_proof_tools  # noqa: E402

RUNNER = Path(__file__).resolve().parent / "arm_runner.py"
SAMPLE_SEC = 1.0
GRACE_SEC = 2.0
CLOCK_CHECKPOINT_SEC = 10.0  # the cumulative global clock is persisted at least this often


def campaign_fingerprint(family: str) -> dict:
    """What a final record is bound to: the benchmark code, and for the core the frozen
    family bundles and the experiment manifest. A resume refuses to skip (or extend) a
    campaign whose fingerprint differs from the one recorded in its plan."""
    fp = {"family": family,
          "code_sha256": {p.name: bc.sha256_file(p) for p in sorted(RUNNER.parent.glob("*.py"))}}
    if family == "core":
        fp["bundles_sha256"] = {a: bc.sha256_file(bc.FROZEN / f"core_{a}.json.gz") for a in ("fba", "tfa")}
        fp["manifest_sha256"] = bc.sha256_file(bc.EXPERIMENT / "manifest.json")
    fp["digest"] = bc.sha256_bytes(json.dumps(fp, sort_keys=True).encode())
    return fp


def arm_order(arms, ceiling, seed, order_seed):
    return sorted(arms, key=lambda a: hashlib.sha256(f"{order_seed}|{ceiling}|{seed}|{a}".encode()).hexdigest())


def build_plan(args) -> list[dict]:
    plan = []
    for seed in args.seeds:
        for ceiling in args.ceilings:
            for arm in arm_order(args.arms, ceiling, seed, args.order_seed):
                plan.append({"run_id": f"C{ceiling}_s{seed}_{arm}", "arm": arm, "ceiling": ceiling, "seed": seed,
                             "budget_s": args.budget_s, "memory_gib": args.memory_gib, "family": args.family})
    return plan


def environment() -> dict:
    def git(*cmd):
        try:
            return subprocess.run(["git", *cmd], cwd=bc.REPO, capture_output=True, text=True, timeout=30).stdout.strip()
        except Exception as exc:  # pragma: no cover
            return "unavailable: " + repr(exc)
    mem = {}
    try:
        for line in Path("/proc/meminfo").read_text().splitlines()[:3]:
            k, v = line.split(":", 1)
            mem[k] = v.strip()
    except OSError:
        pass
    cpu_model = next((ln.split(":", 1)[1].strip() for ln in Path("/proc/cpuinfo").read_text().splitlines()
                      if ln.startswith("model name")), None) if Path("/proc/cpuinfo").exists() else None
    return {"utc": bc.utc(), "git_head": git("rev-parse", "HEAD"), "git_branch": git("rev-parse", "--abbrev-ref", "HEAD"),
            "git_status_porcelain": git("status", "--porcelain"), "python": sys.version, "executable": sys.executable,
            "platform": platform.platform(), "cpu_count": os.cpu_count(), "cpu_model": cpu_model, "meminfo": mem,
            "loadavg_at_start": os.getloadavg(), "exact_deps": str(bc.EXACT_DEPS)}


def _limit_memory(limit_bytes):
    def apply():
        resource.setrlimit(resource.RLIMIT_AS, (limit_bytes, limit_bytes))
    return apply


def _group_sample(pid):
    import psutil
    try:
        root = psutil.Process(pid)
        procs = [root] + root.children(recursive=True)
    except psutil.Error:
        return None
    rss = cpu = vms_max = 0.0
    n = 0
    for p in procs:
        try:
            info = p.memory_info()
            m = info.rss
            vms_max = max(vms_max, info.vms)   # virtual size, the quantity RLIMIT_AS limits
            t = p.cpu_times()
            rss += m
            cpu += t.user + t.system + (t.children_user + t.children_system if p.pid == pid else 0.0)
            n += 1
        except psutil.Error:
            continue
    return {"rss_bytes": rss, "cpu_sec": cpu, "n_processes": n, "vms_max_bytes": vms_max}


def execute(run: dict, out: Path, ledger: Path, *, fingerprint_digest: str, tick=None) -> dict:
    from stoika.utils.run_ownership import terminate_process_group
    folder = out / "runs" / run["run_id"]
    folder.mkdir(parents=True, exist_ok=True)
    spawn_epoch = time.time()
    request = {**run, "folder": str(folder), "spawn_epoch": spawn_epoch}
    bc.save(folder / "request.json", request)
    limit = int(run["memory_gib"] * 2**30)
    # BLAS threading is left at its default ON PURPOSE. Measured 2026-11-26: with
    # OPENBLAS/OMP/MKL_NUM_THREADS=1 the canonical builder produces a core TFA family
    # that differs from the frozen one in the last bits of 84 bounds and 58 rows
    # (component-contribution products), so the rebuild check fails. BLAS runs only
    # during construction; z3 and cvc5 run single-threaded by their own settings.
    env = {**os.environ, "PYTHONHASHSEED": "0"}
    cmd = [sys.executable, str(RUNNER), "--request", str(folder / "request.json")]
    t0 = time.monotonic()
    with (folder / "runner.log").open("w") as log:
        proc = subprocess.Popen(cmd, cwd=bc.REPO, stdout=log, stderr=subprocess.STDOUT, env=env,
                                start_new_session=True, preexec_fn=_limit_memory(limit))
    pgid = proc.pid
    bc.append_jsonl(ledger, {"utc": bc.utc(), "event": "run_started", "run_id": run["run_id"], "pid": proc.pid,
                             "pgid": pgid, "command": shlex.join(cmd), "budget_s": run["budget_s"],
                             "memory_limit": {"rlimit_as_bytes": limit, "group_rss_monitor_bytes": limit,
                                              "mechanism": "RLIMIT_AS per process + summed group RSS monitor"}})
    samples, peak, kill_reason, kill_info = [], {"rss_bytes": 0.0}, None, None
    wstatus = rusage = None
    last_tick = t0
    while True:
        done, wstatus, rusage = os.wait4(proc.pid, os.WNOHANG)
        if done:
            break
        elapsed = time.monotonic() - t0
        if tick is not None and time.monotonic() - last_tick >= CLOCK_CHECKPOINT_SEC:
            tick()
            last_tick = time.monotonic()
        s = _group_sample(proc.pid)
        load = os.getloadavg()
        if s:
            samples.append([round(elapsed, 2), round(s["rss_bytes"] / 2**20, 1), s["n_processes"],
                            round(s["cpu_sec"], 2), round(load[0], 2), round(s["vms_max_bytes"] / 2**20, 1)])
            if s["rss_bytes"] > peak["rss_bytes"]:
                peak = s
            if s["rss_bytes"] > limit:
                kill_reason = "memory_failure"
        if elapsed >= run["budget_s"]:
            kill_reason = kill_reason or "timeout"
        if kill_reason:
            kill_info = terminate_process_group(pgid, grace_sec=GRACE_SEC)
            _, wstatus, rusage = os.wait4(proc.pid, 0)
            break
        time.sleep(min(SAMPLE_SEC, max(0.05, run["budget_s"] - elapsed)))
    wall = time.monotonic() - t0
    proc.returncode = os.waitstatus_to_exitcode(wstatus)
    leftover = None
    try:
        os.killpg(pgid, 0)
        leftover = terminate_process_group(pgid, grace_sec=GRACE_SEC)
    except ProcessLookupError:
        pass
    result = bc.load(folder / "result.json") if (folder / "result.json").exists() else None
    if result is None:
        sys.path.insert(0, str(RUNNER.parent))
        from bench_arms import summarize
        result = summarize(folder)
    if kill_reason:
        status = kill_reason
    elif proc.returncode == 0 and result.get("runner_finished"):
        # "timeout" also when the runner stopped itself at the group deadline (censored run).
        status = "timeout" if result.get("deadline_reached") else "completed"
    else:
        status = "runner_error"
    loads = [x[4] for x in samples]
    final = {"run_id": run["run_id"], "arm": run["arm"], "ceiling": run["ceiling"], "seed": run["seed"],
             "budget_s": run["budget_s"], "memory_gib": run["memory_gib"], "family": run["family"],
             "fingerprint_digest": fingerprint_digest, "status": status, "returncode": proc.returncode, "kill": kill_info, "leftover_group_terminated": leftover,
             "prior_interrupted_attempts": sorted(p.name for p in folder.parent.glob(run["run_id"] + ".interrupted_*")),
             "automatic_retries": 0,
             "driver": {"wall_sec": wall, "cpu_sec_rusage_incl_children": rusage.ru_utime + rusage.ru_stime,
                        "cpu_sec_last_group_sample": samples[-1][3] if samples else None,
                        "ru_maxrss_mib_max_single_process": rusage.ru_maxrss / 1024.0,
                        "peak_group_rss_mib_sampled": peak["rss_bytes"] / 2**20,
                        "max_group_processes_sampled": max((x[2] for x in samples), default=0),
                        "max_single_process_vms_mib_sampled": max((x[5] for x in samples), default=None),
                        "load1_mean": sum(loads) / len(loads) if loads else None,
                        "load1_max": max(loads) if loads else None, "n_samples": len(samples),
                        "cpu_count": os.cpu_count()},
             "summary": result}
    bc.save(folder / "samples.json", {"columns": ["t_sec", "group_rss_mib", "n_processes", "group_cpu_sec", "load1",
                                                  "max_process_vms_mib"],
                                      "rows": samples})
    bc.save(folder / "final.json", final)
    bc.append_jsonl(ledger, {"utc": bc.utc(), "event": "run_finished", "run_id": run["run_id"], "status": status,
                             "wall_sec": wall, "union_complete": result.get("union", {}).get("complete"),
                             "returncode": proc.returncode})
    return final


def status_table(plan, out: Path, state: dict) -> list:
    rows = []
    for run in plan:
        f = out / "runs" / run["run_id"] / "final.json"
        if f.exists():
            fin = bc.load(f)
            s = fin["summary"]
            rows.append({"run_id": run["run_id"], "state": fin["status"],
                         "union_complete": s.get("union", {}).get("complete"),
                         "union_evidence": s.get("union", {}).get("evidence"),
                         "wall_sec": fin["driver"]["wall_sec"]})
        else:
            rows.append({"run_id": run["run_id"], "state": state.get(run["run_id"], "planned")})
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--arms", default="A,B,C,D,E")
    ap.add_argument("--ceilings", required=True)
    ap.add_argument("--seeds", default="0")
    ap.add_argument("--budget-s", type=float, required=True)
    ap.add_argument("--memory-gib", type=float, default=8.0)
    ap.add_argument("--global-limit-s", type=float, default=21600.0)
    ap.add_argument("--order-seed", default=bc.EXPERIMENT_TAG)
    ap.add_argument("--family", default="core", help="core (the frozen E. coli core family) or a toy name")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.arms = [a.strip() for a in args.arms.split(",") if a.strip()]
    args.ceilings = [int(c) for c in args.ceilings.split(",")]
    args.seeds = [int(s) for s in args.seeds.split(",")]
    out = args.out if args.out.is_absolute() else (bc.REPO / args.out)
    out = out.resolve()
    if bc.EXPERIMENT.resolve() not in [out, *out.parents]:
        raise SystemExit("--out must lie inside " + str(bc.EXPERIMENT))
    out.mkdir(parents=True, exist_ok=True)
    plan = build_plan(args)
    fp = campaign_fingerprint(args.family)
    if (out / "plan.json").exists():
        old = bc.load(out / "plan.json")
        if old["runs"] != plan:
            raise SystemExit("plan.json differs from this command; use a new --out for a different plan")
        if (old.get("fingerprint") or {}).get("digest") != fp["digest"]:
            raise SystemExit("campaign fingerprint (benchmark code, frozen bundles, manifest) differs from plan.json; "
                             "final records of this --out cannot be reused: use a new --out")
    else:
        bc.save(out / "plan.json", {"runs": plan, "fingerprint": fp,
                                    "args": {k: (str(v) if isinstance(v, Path) else v) for k, v in vars(args).items()}})
    ledger = out / "attempt_ledger.jsonl"
    command = "python " + shlex.join([str(Path(sys.argv[0]).resolve().relative_to(bc.REPO))] + sys.argv[1:])
    env = environment()
    env["proof_tools"] = ensure_proof_tools()
    n_env = len(list(out.glob("environment_*.json")))
    bc.save(out / f"environment_{n_env}.json", env)
    bc.append_jsonl(ledger, {"utc": bc.utc(), "event": "driver_started", "pid": os.getpid(), "command": command,
                             "git_head": env["git_head"], "environment_file": f"environment_{n_env}.json"})
    (out / "RESUME.md").write_text("Resume (skips runs with a final record, repeats interrupted ones):\n\n    "
                                   + command + "\n")
    # Cumulative global clock: driver wall time summed over every invocation of this --out
    # (persisted in global_clock.json), so a resume never restarts the global limit.
    clock_path = out / "global_clock.json"
    clock = bc.load(clock_path) if clock_path.exists() else {"used_s": 0.0, "limit_history": []}
    prior_used = float(clock["used_s"])
    if clock["limit_history"] and clock["limit_history"][-1]["limit_s"] != args.global_limit_s:
        bc.append_jsonl(ledger, {"utc": bc.utc(), "event": "global_limit_changed",
                                 "from_s": clock["limit_history"][-1]["limit_s"], "to_s": args.global_limit_s,
                                 "used_s": prior_used})
    clock["limit_history"].append({"utc": bc.utc(), "limit_s": args.global_limit_s, "used_s_at_start": prior_used})
    t_global = time.monotonic()

    def used() -> float:
        return prior_used + (time.monotonic() - t_global)

    def tick() -> None:
        clock.update(used_s=used(), limit_s=args.global_limit_s, updated_utc=bc.utc())
        bc.save(clock_path, clock)

    tick()
    bc.append_jsonl(ledger, {"utc": bc.utc(), "event": "global_clock", "used_s_at_start": prior_used,
                             "limit_s": args.global_limit_s})
    state: dict = {}
    for run in plan:
        folder = out / "runs" / run["run_id"]
        if (folder / "final.json").exists():
            if bc.load(folder / "final.json").get("fingerprint_digest") != fp["digest"]:
                raise SystemExit(f"{run['run_id']}: final.json is not bound to this campaign fingerprint")
            state[run["run_id"]] = "final_exists"
            continue
        if folder.exists():
            k = len(list(folder.parent.glob(run["run_id"] + ".interrupted_*")))
            folder.rename(folder.parent / f"{run['run_id']}.interrupted_{k}")
            bc.append_jsonl(ledger, {"utc": bc.utc(), "event": "interrupted_attempt_kept", "run_id": run["run_id"],
                                     "renamed_to": f"{run['run_id']}.interrupted_{k}"})
        tick()
        remaining = args.global_limit_s - used()
        if remaining < run["budget_s"]:
            state[run["run_id"]] = "not_started"
            bc.append_jsonl(ledger, {"utc": bc.utc(), "event": "run_not_started", "run_id": run["run_id"],
                                     "reason": "remaining global budget below the full per-run limit",
                                     "remaining_global_s": remaining})
            continue
        state[run["run_id"]] = "running"
        bc.save(out / "status.json", {"utc": bc.utc(), "runs": status_table(plan, out, state)})
        fin = execute(run, out, ledger, fingerprint_digest=fp["digest"], tick=tick)
        tick()
        state[run["run_id"]] = fin["status"]
        print(run["run_id"], fin["status"], round(fin["driver"]["wall_sec"], 1),
              "union_complete", fin["summary"].get("union", {}).get("complete"), flush=True)
    tick()
    bc.save(out / "status.json", {"utc": bc.utc(), "runs": status_table(plan, out, state),
                                  "resume_command": command, "global_used_s": clock["used_s"],
                                  "global_limit_s": args.global_limit_s})
    bc.append_jsonl(ledger, {"utc": bc.utc(), "event": "driver_finished", "global_wall_sec": time.monotonic() - t_global,
                             "global_used_s_cumulative": clock["used_s"]})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
