#!/usr/bin/env python
"""The construction re-run with garbage collection held out of
the timed region (arch_bench.py gc_control), launched only into a quiet machine.

A copy of arch_campaign_v3.py with the SAME quiet-window and contamination
rule; what differs is the harness (gc.freeze after load and warm-up, a full
collection before every timed build, per-build collection counts), 11 timed
builds instead of 5, and one 6 h give-up deadline for the whole campaign
(v3: 10 h per window).

v3 docstring follows.


The solve-and-extraction benchmark's construction numbers carried a harness artefact (STRATA's
imports timed inside repetition 0, fixed by the warm-up in arch_bench.py) and
were measured while other sessions shared the machine. This driver re-runs the
construction section alone, for all six problems, under a stated rule:

  QUIET WINDOW  the 5-min load average is below ``--load5-max`` (1.5) AND no
                process outside this driver uses more than ``--proc-max``
                (50 %) of a core over a 10 s sample -- sustained for ``--sustain-s``
                (600 s). Waiting gives up after ``--give-up-h`` (6 h, whole campaign).
  CONTAMINATED  during a problem's run the 1-min load exceeded
                ``--run-load1-max`` (2.0) in more than 10 % of the 10 s
                samples. That problem waits for a new quiet window and is
                re-run ONCE; the contaminated file is kept, renamed.

A problem is also not started into a machine that is busy at that moment; it
waits for a quiet window first. Every sample is written to
``<ARCH_OUT>/campaign_v4/samples.jsonl``; the outcome to ``campaign.json``.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "scripts" / "strata" / "benchmark"))

from arch_bench import _proc_cpu_ticks, machine_interval  # noqa: E402

PROBLEMS = [("PUB_EC", "lp"), ("PUB_EC", "milp"), ("PUB_SC", "lp"),
            ("PUB_SC", "milp"), ("PUB_HS", "lp"), ("PUB_HS", "milp")]
SAMPLE_S = 10.0


def utc() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


class Sampler:
    """10 s samples of load and of every other process's CPU over the sample."""

    def __init__(self, log: Path, exclude: set[int]):
        self.log, self.exclude = log, exclude
        self.prev = self._snap()

    def _snap(self) -> dict:
        ticks = _proc_cpu_ticks()
        return {"t": time.monotonic(), "load": list(os.getloadavg()),
                "ticks": ticks}

    def sample(self, phase: str, **extra) -> dict:
        cur = self._snap()
        m = machine_interval(self.prev, cur, top=10, own_pid=-1)
        busiest = [p for p in m["busiest_others"]
                   if p["pid"] not in self.exclude][:3]
        self.prev = cur
        rec = {"utc": utc(), "phase": phase,
               "load1": round(cur["load"][0], 2),
               "load5": round(cur["load"][1], 2),
               "load15": round(cur["load"][2], 2),
               "max_other_cpu_pct": busiest[0]["cpu_pct"] if busiest else 0.0,
               "busiest_others": busiest, **extra}
        with self.log.open("a") as fh:
            fh.write(json.dumps(rec) + "\n")
        return rec


def wait_quiet(s: Sampler, a, label: str, deadline: float) -> dict:
    """Block until the quiet rule has held for ``sustain_s``; None on give-up."""
    t_wait0, good_since, window = time.monotonic(), None, []
    while True:
        if time.monotonic() > deadline:
            return {"label": label, "found": False, "gave_up_utc": utc(),
                    "waited_s": time.monotonic() - t_wait0}
        time.sleep(SAMPLE_S)
        r = s.sample(f"wait:{label}")
        ok = r["load5"] < a.load5_max and r["max_other_cpu_pct"] <= a.proc_max
        if not ok:
            good_since, window = None, []
            continue
        if good_since is None:
            good_since = time.monotonic()
        window.append(r)
        if time.monotonic() - good_since >= a.sustain_s:
            return {"label": label, "found": True,
                    "start_utc": window[0]["utc"], "end_utc": window[-1]["utc"],
                    "waited_s": round(time.monotonic() - t_wait0, 1),
                    "n_samples": len(window),
                    "load1_min_max": [min(x["load1"] for x in window),
                                      max(x["load1"] for x in window)],
                    "load5_min_max": [min(x["load5"] for x in window),
                                      max(x["load5"] for x in window)],
                    "max_other_cpu_pct": max(x["max_other_cpu_pct"]
                                             for x in window)}


def busy_now(s: Sampler, a) -> bool:
    time.sleep(SAMPLE_S)
    r = s.sample("pre-launch check")
    return r["load1"] > a.run_load1_max or r["max_other_cpu_pct"] > a.proc_max


def run_problem(s: Sampler, a, case: str, pclass: str, attempt: int) -> dict:
    out = ROOT / a.arch_out
    dest = out / f"bench_{case}_{pclass}_construction.json"
    log = out / "campaign_v4" / f"{case}_{pclass}_attempt{attempt}.log"
    env = {**os.environ, "ARCH_OUT": a.arch_out, "ARCH_PHASE_ID": a.phase_id,
           "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
           "MKL_NUM_THREADS": "1"}
    cmd = [sys.executable, str(ROOT / "scripts/strata/benchmark/arch_bench.py"),
           "--case", case, "--problem-class", pclass,
           "--sections", "construction", "--routes", "G,M,S,P",
           "--builds", "11", "--run-id", "arch_bench_v4"]
    phase = f"run:{case}/{pclass}#{attempt}"
    t0, start = time.monotonic(), utc()
    with log.open("w") as fh:
        proc = subprocess.Popen(cmd, cwd=ROOT, env=env, stdout=fh,
                                stderr=subprocess.STDOUT)
    s.exclude.add(proc.pid)
    samples = [s.sample(phase)]
    while True:
        try:
            proc.wait(timeout=SAMPLE_S)
            break
        except subprocess.TimeoutExpired:
            samples.append(s.sample(phase))
    samples.append(s.sample(phase))
    s.exclude.discard(proc.pid)
    high = sum(1 for x in samples if x["load1"] > a.run_load1_max)
    frac = high / len(samples)
    res = {"case": case, "problem_class": pclass, "attempt": attempt,
           "rc": proc.returncode, "start_utc": start, "end_utc": utc(),
           "wall_s": round(time.monotonic() - t0, 1),
           "n_samples": len(samples), "n_load1_above": high,
           "frac_load1_above": round(frac, 3),
           "load1_min_max": [min(x["load1"] for x in samples),
                             max(x["load1"] for x in samples)],
           "max_other_cpu_pct": max(x["max_other_cpu_pct"] for x in samples),
           "contaminated": frac > a.contaminated_frac,
           "file": str(dest.relative_to(ROOT))}
    if res["contaminated"] and dest.exists():
        kept = dest.with_name(dest.stem + f".contaminated_attempt{attempt}.json")
        dest.rename(kept)
        res["file"] = str(kept.relative_to(ROOT))
    return res


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arch-out", default="results/strata/benchmark/construction")
    ap.add_argument("--phase-id", default="arch_iso_v4_gc")
    ap.add_argument("--load5-max", type=float, default=1.5)
    ap.add_argument("--proc-max", type=float, default=50.0)
    ap.add_argument("--sustain-s", type=float, default=600.0)
    ap.add_argument("--give-up-h", type=float, default=6.0)
    ap.add_argument("--run-load1-max", type=float, default=2.0)
    ap.add_argument("--contaminated-frac", type=float, default=0.10)
    a = ap.parse_args()
    out = ROOT / a.arch_out / "campaign_v4"
    out.mkdir(parents=True, exist_ok=True)
    s = Sampler(out / "samples.jsonl", exclude={os.getpid()})
    camp = {"rule": vars(a), "started_utc": utc(), "windows": [], "runs": []}
    deadline = time.monotonic() + a.give_up_h * 3600
    dump = lambda: (out / "campaign.json").write_text(  # noqa: E731
        json.dumps(camp, indent=1) + "\n")

    def window(label: str) -> bool:
        w = wait_quiet(s, a, label, deadline)
        camp["windows"].append(w)
        dump()
        return w["found"]

    if not window("initial"):
        camp["outcome"] = "gave up: no quiet window"
        dump()
        return 3
    prov = subprocess.run([sys.executable,
                           str(ROOT / "scripts/strata/benchmark/arch_provenance.py"),
                           "--snapshot"], cwd=ROOT, capture_output=True,
                          env={**os.environ, "ARCH_OUT": a.arch_out,
                               "ARCH_PHASE_ID": a.phase_id})
    camp["provenance_snapshot_rc"] = prov.returncode
    for case, pclass in PROBLEMS:
        if busy_now(s, a) and not window(f"before {case}/{pclass}"):
            camp["outcome"] = f"gave up before {case}/{pclass}"
            dump()
            return 3
        r = run_problem(s, a, case, pclass, 1)
        camp["runs"].append(r)
        dump()
        if r["contaminated"] or r["rc"] != 0:
            if not window(f"re-run {case}/{pclass}"):
                camp["outcome"] = f"gave up before re-running {case}/{pclass}"
                dump()
                return 3
            camp["runs"].append(run_problem(s, a, case, pclass, 2))
            dump()
    camp["outcome"] = "done"
    camp["finished_utc"] = utc()
    dump()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
