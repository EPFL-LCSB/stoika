#!/usr/bin/env python
"""Check the supplied rational certificate using only the Python standard library."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

from census_exact_point import verify_exact_point

REPO = Path(__file__).resolve().parents[2]
ROOT = REPO / "results/census/exact_counterexample"


def read(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, default=ROOT / "native_model.json.gz")
    parser.add_argument("--point", type=Path, default=ROOT / "refined/rational_point.json.gz")
    args = parser.parse_args()
    native = read(args.model)
    point = read(args.point)["point"]
    result = verify_exact_point(native["rows"], native["variables"], point)
    result.update(model_sha256=hashlib.sha256(args.model.read_bytes()).hexdigest(),
                  point_sha256=hashlib.sha256(args.point.read_bytes()).hexdigest(),
                  native_optimization_started=False, solver_library_required=False)
    print(json.dumps(result, indent=2))
    return 0 if result["valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
