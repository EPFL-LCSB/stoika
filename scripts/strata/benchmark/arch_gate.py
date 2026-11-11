#!/usr/bin/env python
"""Build all three routes from the frozen registry and gate on equality."""
from __future__ import annotations
import json, os, subprocess, sys, time
from pathlib import Path

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts" / "strata" / "benchmark"))
#: ARCH_OUT redirects a whole campaign (registries read, artefacts written) to
#: another directory; unset, every path is the published v1 one.
OUT = ROOT / os.environ.get("ARCH_OUT", "results/strata/benchmark/run")

import arch_registry as REG
import arch_routes as RT
import arch_equality as EQ
import arch_provenance as PROV


def main() -> int:
    case = sys.argv[1] if len(sys.argv) > 1 else "PUB_EC"
    pclass = sys.argv[2] if len(sys.argv) > 2 else "milp"
    reg = REG.load(REG.registry_path(case, pclass))
    declared = reg.get("problem_class", "milp")
    if declared != pclass:
        raise SystemExit(f"registry declares {declared!r}, asked for {pclass!r}")
    print(f"registry {case} [{pclass}]: {reg['counts']}", flush=True)

    snaps, builds = {}, {}
    routes = tuple((sys.argv[3] if len(sys.argv) > 3 else "G,S,O,P").split(","))
    for route in routes:
        t0 = time.monotonic()
        handle, t = RT.BUILDERS[route](reg)
        wall = time.monotonic() - t0
        gm = RT.native_model(route, handle)
        snaps[route] = EQ.snapshot(gm)
        builds[route] = {**t, "wall_s": wall,
                         "state": EQ.state_attributes(gm),
                         "label": RT.ROUTE_LABELS[route]}
        print(f"  built {route} ({RT.ROUTE_LABELS[route]}): "
              f"{wall:8.2f}s  counts={snaps[route]['counts']}", flush=True)

    reports = {}
    for route in [r for r in routes if r != "G"]:
        rep = EQ.compare(snaps["G"], snaps[route], "G", route)
        reports[route] = rep
        print(f"  {route} vs G: {rep['verdict']}  "
              f"({rep['n_differences']} differences)", flush=True)
        for d in rep["differences"][:5]:
            print(f"      {d}", flush=True)

    payload = {"case": case, "problem_class": pclass,
               "registry_hashes": reg["hashes"],
               "builds": builds, "equality": reports,
               "provenance": PROV.collect(),
               "checked_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    name = f"gate_{case}.json" if pclass == "milp" else f"gate_{case}_{pclass}.json"
    (OUT / name).write_text(json.dumps(payload, indent=2) + "\n")
    ok = all(r["content_match"] for r in reports.values())
    print(f"GATE: {'PASS' if ok else 'FAIL'}", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    import argparse as _argparse
    _p = _argparse.ArgumentParser(description=__doc__, formatter_class=_argparse.RawDescriptionHelpFormatter)
    _p.add_argument("case", nargs="?", default="PUB_EC")
    _p.add_argument("pclass", nargs="?", default="milp")
    _p.add_argument("routes", nargs="?", default="G,S,O,P", help="comma-separated route letters")
    _p.parse_args()
    raise SystemExit(main())
