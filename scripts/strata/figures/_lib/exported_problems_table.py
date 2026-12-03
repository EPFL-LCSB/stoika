#!/usr/bin/env python3
"""Generate Supplementary Table S2 (dimensions of the six exported problems used by
all four construction routes) from the exported problem files themselves.

Reads results/strata/benchmark/construction/registry_{PUB_EC,PUB_SC,PUB_HS}{_lp,}.json, checks
each file against results/strata/benchmark/construction/registry_copies.sha256.v1 when that
list is present, and writes TableS2_exported_problems.tsv (the printed rows) and
TableS2_exported_problems.json (the counts with each file's SHA-256) into --out-dir
(default results/strata/paper_tables, relative to the repository root). No solver
is called; the counts are the ``counts`` block each export stored when it was
written.
"""
import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
SRC = ROOT / "results/strata/benchmark/construction"
CASES = (("PUB_EC", "iJO1366"), ("PUB_SC", "Yeast8.3.4"), ("PUB_HS", "Recon3D"))
PROBLEMS = (("_lp", "LP"), ("", "TFA MILP"))
COLUMNS = ("Model", "Problem", "Variables", "Rows", "Binaries", "Nonzeros")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def recorded_digests() -> dict[str, str]:
    listing = SRC / "registry_copies.sha256.v1"
    if not listing.is_file():
        return {}
    pairs = (line.split() for line in listing.read_text().splitlines() if line.strip())
    return {name: digest for digest, name in pairs}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out-dir", type=Path, default=Path("results/strata/paper_tables"),
                    help="folder for the table files (relative paths are taken from the "
                         "repository root)")
    dst = ROOT / ap.parse_args().out_dir
    dst.mkdir(parents=True, exist_ok=True)
    recorded = recorded_digests()
    rows, record = [], {}
    for case, model in CASES:
        for suffix, problem in PROBLEMS:
            path = SRC / f"registry_{case}{suffix}.json"
            if not path.is_file():
                raise SystemExit(f"exported_problems_table.py: {path.relative_to(ROOT)} "
                                 "missing under --data-root")
            digest = sha256(path)
            if path.name in recorded and recorded[path.name] != digest:
                raise SystemExit(f"exported_problems_table.py: {path.name} does not match "
                                 "registry_copies.sha256.v1")
            counts = json.loads(path.read_text())["counts"]
            # Every integer variable is binary (Gurobi counts binaries among integers).
            if counts.get("integers", 0) != counts["binaries"] or counts.get("quadratic_rows") \
                    or counts.get("sos") or counts.get("gen_constrs"):
                raise SystemExit(f"exported_problems_table.py: {path.name} holds problem "
                                 "parts that Table S2 does not list")
            rows.append((model, problem, *(f"{counts[k]:,}" for k in
                                           ("variables", "rows", "binaries", "nonzeros"))))
            record[f"{case}{suffix or '_milp'}"] = {"file": path.name, "sha256": digest,
                                                    "checked_against_list": path.name in recorded,
                                                    "counts": counts}
    tsv = "\t".join(COLUMNS) + "\n" + "".join("\t".join(r) + "\n" for r in rows)
    (dst / "TableS2_exported_problems.tsv").write_text(tsv, encoding="utf-8")
    (dst / "TableS2_exported_problems.json").write_text(
        json.dumps({"_doc": "Supplementary Table S2: the counts block of each exported "
                            "problem, with the file's SHA-256.", "problems": record},
                   indent=1) + "\n", encoding="utf-8")
    print(tsv, end="")


if __name__ == "__main__":
    main()
