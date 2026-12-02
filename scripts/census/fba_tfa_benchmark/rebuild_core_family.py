"""Rebuild the core glucose FBA/TFA families with the canonical CENSUS builder and
compare them with the archived frozen problems (provenance/compatibility check).

No solver is called: build_metabolic_problem only assembles and freezes rows.
Usage: python scripts/census/fba_tfa_benchmark/rebuild_core_family.py --archived-tfa A --archived-fba B --out OUT
"""
import argparse, gzip, json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from census_union_thermo import build_metabolic_problem  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--archived-tfa", type=Path, required=True)
ap.add_argument("--archived-fba", type=Path, required=True)
ap.add_argument("--out", type=Path, required=True)
a = ap.parse_args()
rep = {}
for arm, path in (("tfa", a.archived_tfa), ("fba", a.archived_fba)):
    t0 = time.perf_counter()
    frozen, reactions, req, ann, info = build_metabolic_problem("core", "glucose", arm=arm)
    archived = json.load(gzip.open(path))["problem"]
    same = {k: frozen.get(k) == archived.get(k) for k in ("variables", "constraints", "indicators")}
    rep[arm] = {"rebuilt_sha256": frozen.get("sha256"), "archived_sha256": archived.get("sha256"),
                "identical_sha": frozen.get("sha256") == archived.get("sha256"), "identical_parts": same,
                "build_sec": round(time.perf_counter() - t0, 3),
                "sizes": [len(frozen["variables"]), len(frozen["constraints"]), len(frozen["indicators"])],
                "info": {k: v for k, v in info.items() if not isinstance(v, (dict, list))}}
    if not all(same.values()):
        av = {v["name"]: v for v in archived["variables"]}; fv = {v["name"]: v for v in frozen["variables"]}
        rep[arm]["variable_diffs_sample"] = [(n, av.get(n), fv.get(n)) for n in sorted(set(av) | set(fv)) if av.get(n) != fv.get(n)][:5]
a.out.parent.mkdir(parents=True, exist_ok=True)
a.out.write_text(json.dumps(rep, indent=1, sort_keys=True, default=str) + "\n")
print(json.dumps({k: {kk: v[kk] for kk in ("identical_sha", "identical_parts", "build_sec", "sizes")} for k, v in rep.items()}))
