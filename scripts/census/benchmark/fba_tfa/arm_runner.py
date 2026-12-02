#!/usr/bin/env python
"""One arm x ceiling x seed run (the leader of its own process group).

Started only by ``driver.py``, which owns the group deadline and the memory limit.
Usage: python scripts/census/benchmark/fba_tfa/arm_runner.py --request <run>/request.json
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import sys
import time
import traceback

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bench_common as bc  # noqa: E402
from bench_arms import RunContext, run_arm, summarize  # noqa: E402
from bench_engine import _children_cpu, _self_cpu  # noqa: E402


def construct_check(out: Path) -> None:
    """Child process: the canonical rebuild (model construction) and its identity check."""
    from bench_family import load_core
    fba, tfa, info = load_core(rebuild=True)
    bc.save(out, {"info": info, "fba_source": fba.source, "tfa_source": tfa.source,
                  "fba_family_sha256": fba.family_sha256, "tfa_family_sha256": tfa.family_sha256})


def load_families(name: str, folder: Path):
    if name == "core":
        # Model construction runs in a child of this process group, so this runner never
        # loads numpy/BLAS: the 72-thread BLAS pool reserves ~5.4 GiB of address space,
        # which would otherwise count against RLIMIT_AS (measured 2026-11-26).
        import subprocess
        from bench_family import load_core
        out = folder / "construction_check.json"
        with (folder / "construction.log").open("w") as log:
            subprocess.run([sys.executable, str(Path(__file__).resolve()), "--construct-check", str(out)],
                           cwd=bc.REPO, stdout=log, stderr=subprocess.STDOUT, check=True)
        check = bc.load(out)
        fba, tfa, info = load_core(rebuild=False)
        if (fba.family_sha256, tfa.family_sha256) != (check["fba_family_sha256"], check["tfa_family_sha256"]):
            raise ValueError("frozen family differs from the canonically rebuilt one")
        fba.source, tfa.source = check["fba_source"], check["tfa_source"]
        info["timings"].update(check["info"]["timings"])
        return fba, tfa, info
    from toys import build_families
    fba, tfa = build_families(name)
    from bench_family import assert_nesting
    return fba, tfa, {"nesting": assert_nesting(fba, tfa), "timings": {}}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--request", type=Path)
    ap.add_argument("--construct-check", type=Path)
    a = ap.parse_args()
    if a.construct_check:
        construct_check(a.construct_check)
        return 0
    req = bc.load(a.request)
    folder = Path(req["folder"])
    ctx = RunContext(folder, arm=req["arm"], ceiling=req["ceiling"], seed=req["seed"],
                     budget_s=req["budget_s"], start_epoch=req["spawn_epoch"])
    code = 0
    try:
        t0, c0, k0 = time.perf_counter(), _self_cpu(), _children_cpu()
        fba, tfa, info = load_families(req["family"], folder)
        ctx.charge("construction", time.perf_counter() - t0, _self_cpu() - c0 + _children_cpu() - k0)
        ctx.event("family_loaded", family=req["family"], wall_sec=time.perf_counter() - t0,
                  fba_family_sha256=fba.family_sha256, tfa_family_sha256=tfa.family_sha256,
                  fba_source=fba.source, tfa_source=tfa.source, info=info, counted=fba.counted,
                  epsilon=repr(fba.epsilon), pid=os.getpid(), pgid=os.getpgid(0))
        run_arm(ctx, req["arm"], fba, tfa)
    except Exception as exc:  # recorded, never hidden
        ctx.event("runner_error", error=repr(exc), traceback=traceback.format_exc())
        code = 2
    bc.save(folder / "result.json", summarize(folder))
    return code


if __name__ == "__main__":
    raise SystemExit(main())
