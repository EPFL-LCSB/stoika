#!/usr/bin/env python
"""Driver of a declared sensitivity family: the frozen primary ``fba_tfa/driver.py``, unchanged, with
two module attributes replaced before its ``main`` runs:

* ``RUNNER`` -> ``sens_runner.py`` (the frozen ``arm_runner.py`` whose family loader also builds the
  variant, with its change-set and nesting checks, after the canonical rebuild check of the primary);
* ``campaign_fingerprint`` -> :func:`variant_campaign_fingerprint`: the primary fingerprint content
  (primary benchmark code, frozen bundles, primary manifest) plus the variant name, the sensitivity
  code and the variant declaration (``manifest_<variant>.json``). A resume refuses a changed fingerprint.

Everything else (plan, process groups, deadlines, memory limit, ledger, cumulative global clock,
resume) is the primary driver's code. ``--family-variant debris0`` selects the family; it is recorded
as ``--family core_debris0`` (both forms are accepted, so the recorded resume command works).

Usage (from the repository root):
  python scripts/census/benchmark/fba_tfa_sensitivity/sens_driver.py --family-variant debris0 --arms B,C,D \
      --ceilings 36 --seeds 0 --budget-s 300 --memory-gib 8 --global-limit-s 1200 \
      --order-seed fba_tfa_benchmark_20261126_debris0 \
      --out results/census/fba_tfa_benchmark/sensitivity_debris0/smoke
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sens_family as sf  # noqa: E402  (puts the primary benchmark folder on sys.path)
import bench_common as bc  # noqa: E402
import driver as primary_driver  # noqa: E402

PRIMARY_CAMPAIGN_FINGERPRINT = primary_driver.campaign_fingerprint
PRIMARY_DIR = Path(primary_driver.__file__).resolve().parent
RUNNER = HERE / "sens_runner.py"


def primary_fingerprint() -> dict:
    """The primary campaign fingerprint, always over the primary benchmark folder.

    The primary ``campaign_fingerprint`` hashes ``RUNNER.parent``; after :func:`install` that is this
    folder, so calling it there would hash the sensitivity code twice and omit the primary modules
    (the defect found by smoke run_1). This restates its content explicitly; the tests require it to
    equal the frozen primary fingerprint, digest included."""
    fp = {"family": "core",
          "code_sha256": {p.name: bc.sha256_file(p) for p in sorted(PRIMARY_DIR.glob("*.py"))},
          "bundles_sha256": {a: bc.sha256_file(bc.FROZEN / f"core_{a}.json.gz") for a in ("fba", "tfa")},
          "manifest_sha256": bc.sha256_file(bc.EXPERIMENT / "manifest.json")}
    fp["digest"] = bc.sha256_bytes(json.dumps(fp, sort_keys=True).encode())
    return fp


def variant_campaign_fingerprint(family: str) -> dict:
    variant = sf.parse_family_name(family)
    fp = {k: v for k, v in primary_fingerprint().items() if k != "digest"}
    fp.update(family=family, variant=variant, variant_label=sf.VARIANTS[variant]["label"],
              variant_code_sha256={p.name: bc.sha256_file(p) for p in sorted(HERE.glob("*.py"))},
              variant_manifest_sha256=bc.sha256_file(sf.manifest_path(variant)))
    fp["digest"] = bc.sha256_bytes(json.dumps(fp, sort_keys=True).encode())
    return fp


def install() -> None:
    """Point the frozen primary driver at the sensitivity runner and fingerprint."""
    primary_driver.RUNNER = RUNNER
    primary_driver.campaign_fingerprint = variant_campaign_fingerprint


def translate(argv: list[str]) -> list[str]:
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument("--family-variant", choices=sorted(sf.VARIANTS))
    ap.add_argument("--family")
    known, rest = ap.parse_known_args(argv)
    if known.family_variant is None and known.family is None:
        raise SystemExit("--family-variant (or --family core_<variant>) is required")
    family = sf.family_name(known.family_variant) if known.family_variant else known.family
    if known.family is not None and known.family != family:
        raise SystemExit(f"--family {known.family} contradicts --family-variant {known.family_variant}")
    sf.parse_family_name(family)
    return [*rest, "--family", family]


def main(argv: list[str] | None = None) -> int:
    args = translate(list(sys.argv[1:] if argv is None else argv))
    install()
    sys.argv = [sys.argv[0], *args]
    return primary_driver.main()


if __name__ == "__main__":
    raise SystemExit(main())
