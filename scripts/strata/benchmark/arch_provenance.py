#!/usr/bin/env python
"""What code, on what machine, produced a timing.

A timing taken on a dirty working tree is reproducible only if the dirt is
recorded. This collects the git HEAD, a SHA-256 of ``git diff HEAD -- src``,
the untracked files under ``src/``, the package and dependency versions, and
the host (CPU model, cores, RAM, kernel, hostname, load). ``snapshot`` also
saves the diff and the untracked files themselves, so the exact timed source
survives a later commit or reset.

    python scripts/strata/benchmark/arch_provenance.py [--snapshot]

writes ``$ARCH_OUT/PROVENANCE.json`` (and ``$ARCH_OUT/source_snapshot/``).
"""

from __future__ import annotations

import functools
import hashlib
import json
import os
import platform
import shutil
import socket
import subprocess
import sys
import time
from pathlib import Path

from stoika.repo_root import repository_root, source_revision  # noqa: E402
ROOT = repository_root(__file__)
OUT = ROOT / os.environ.get("ARCH_OUT", "results/strata/benchmark/run")


def _run(*cmd: str) -> str:
    try:
        return subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT,
                              check=False).stdout
    except OSError as exc:                                        # noqa: BLE001
        return f"<unavailable: {exc}>"


def _diff(paths: tuple[str, ...]) -> bytes | None:
    """Uncommitted changes under ``paths``; None in a copy without .git
    (a release archive or ZIP download), where no change can be measured."""
    if source_revision(ROOT) is None:
        return None
    return subprocess.run(["git", "diff", "HEAD", "--", *paths],
                          capture_output=True, cwd=ROOT, check=True).stdout


def _sha(data: bytes | None) -> str | None:
    return None if data is None else hashlib.sha256(data).hexdigest()


def _untracked(path: str) -> list[str]:
    return [p for p in _run("git", "ls-files", "--others", "--exclude-standard",
                            "--", path).splitlines() if p]


def _versions() -> dict:
    out = {"python": sys.version, "executable": sys.executable}
    for mod in ("stoika", "gurobipy", "optlang", "numpy", "scipy"):
        try:
            m = __import__(mod)
            out[mod] = getattr(m, "__version__", None)
            if mod == "stoika":
                out["stoika_file"] = m.__file__
            if mod == "gurobipy":
                out["gurobi_library"] = ".".join(map(str, m.gurobi.version()))
        except Exception as exc:                                  # noqa: BLE001
            out[mod] = f"<import failed: {type(exc).__name__}: {exc}>"
    return out


def _host() -> dict:
    lscpu = _run("lscpu")
    cpu = {}
    for line in lscpu.splitlines():
        if ":" in line:
            k, v = line.split(":", 1)
            if k.strip() in ("Model name", "CPU(s)", "Thread(s) per core",
                             "Core(s) per socket", "Socket(s)", "CPU max MHz",
                             "CPU min MHz", "Architecture"):
                cpu[k.strip()] = v.strip()
    return {"hostname": socket.gethostname(), "kernel": platform.release(),
            "uname": " ".join(platform.uname()),
            "cpu_model": cpu.get("Model name"), "lscpu": cpu,
            "os_cpu_count": os.cpu_count(),
            "free_g": _run("free", "-g").strip(),
            "uptime_load": _run("uptime").strip(),
            "loadavg": os.getloadavg()}


@functools.lru_cache(maxsize=1)
def collect() -> dict:
    src_diff = _diff(("src",))
    untracked = _untracked("src") if src_diff is not None else []
    return {
        "collected_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "git_head": source_revision(ROOT),
        "git_branch": _run("git", "rev-parse", "--abbrev-ref", "HEAD").strip(),
        "src_dirty_diff_sha256": _sha(src_diff),
        "src_dirty_diff_bytes": None if src_diff is None else len(src_diff),
        "src_dirty_files": _run("git", "diff", "HEAD", "--name-only", "--",
                                "src").split(),
        "src_untracked_files": {
            p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest()
            for p in untracked},
        "arch_scripts_diff_sha256": _sha(_diff(("scripts/strata/benchmark",))),
        "arch_scripts_untracked": _untracked("scripts/strata/benchmark"),
        "versions": _versions(),
        "host": _host(),
        "env": {k: os.environ.get(k) for k in ("ARCH_OUT", "ARCH_PHASE_ID",
                                               "ARCH_FIG", "OMP_NUM_THREADS")},
    }


def snapshot(dest: Path | None = None) -> Path:
    """Save the dirty diff and every untracked file under src/ (and the arch
    scripts, which are what drove the timing) next to the results."""
    dest = dest or OUT / "source_snapshot"
    dest.mkdir(parents=True, exist_ok=True)
    for name, paths in (("src_dirty.diff", ("src",)),
                        ("arch_scripts.diff", ("scripts/strata/benchmark", "tests/unit/strata"))):
        diff = _diff(paths)
        if diff is not None:          # a copy without .git has no diff to save
            (dest / name).write_bytes(diff)
    for p in _untracked("src") + _untracked("scripts/strata/benchmark"):
        target = dest / "untracked" / p
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / p, target)
    arch = dest / "scripts_strata_arch"
    arch.mkdir(exist_ok=True)
    for f in (ROOT / "scripts/strata/benchmark").glob("*"):
        if f.is_file():
            shutil.copy2(f, arch / f.name)
    manifest = {str(f.relative_to(dest)): hashlib.sha256(f.read_bytes()).hexdigest()
                for f in sorted(dest.rglob("*")) if f.is_file()
                and f.name != "MANIFEST.json"}
    (dest / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return dest


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    prov = collect()
    if "--snapshot" in sys.argv:
        prov["source_snapshot"] = str(snapshot().relative_to(ROOT))
    (OUT / "PROVENANCE.json").write_text(json.dumps(prov, indent=2) + "\n")
    print(json.dumps(prov, indent=2))
    return 0


if __name__ == "__main__":
    import argparse as _argparse
    _p = _argparse.ArgumentParser(description=__doc__, formatter_class=_argparse.RawDescriptionHelpFormatter)
    _p.add_argument("--snapshot", action="store_true", help="also copy the source snapshot next to the results")
    _p.parse_args()
    raise SystemExit(main())
