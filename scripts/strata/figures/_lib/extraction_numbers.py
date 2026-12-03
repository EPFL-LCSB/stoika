#!/usr/bin/env python3
"""Generate the extraction ratio quoted in the supplementary text (retrieving all
variable values is 1.72-2.06 times faster through STRATA than optlang) from
results/strata/benchmark/solve_and_extraction (no hand-typed numbers).

The construction numbers of the paper (Fig. 2, Tables S10 and S15) come from the v4
construction re-run and are produced by tableS10_S15_construction.py, not here.
extraction_ratio.json is written into --out-dir (default
results/strata/paper_tables, relative to the repository root); nothing is
written under thesis/."""
import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
SRC = ROOT / "results/strata/benchmark/solve_and_extraction"
_ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
_ap.add_argument("--out-dir", type=Path, default=Path("results/strata/paper_tables"),
                 help="folder for extraction_ratio.json "
                      "(relative paths are taken from the repository root)")
DST = ROOT / _ap.parse_args().out_dir
if DST.resolve() == (ROOT / "thesis").resolve() or (ROOT / "thesis").resolve() in DST.resolve().parents:
    raise SystemExit("extraction_numbers.py: --out-dir must not be under thesis/")
DST.mkdir(parents=True, exist_ok=True)
S = json.loads((SRC / "construction_summary.json").read_text())
CASES = ["PUB_EC", "PUB_SC", "PUB_HS"]


def med(case, cls, route, key):
    return S["cases"][f"{case}_{cls}"]["routes"][route][key]


ratios = [med(c, k, "P", "extraction_only_s_median") / med(c, k, "S", "extraction_only_s_median")
          for c in CASES for k in ("lp", "milp")]
out = {"_doc": "Median optlang/STRATA ratio of retrieving all variable values, "
               "range over the six benchmark problems (generated from "
               "results/strata/benchmark/solve_and_extraction/construction_summary.json).",
       "extraction_ratio_range": f"{min(ratios):.2f}--{max(ratios):.2f}",
       "per_problem": {f"{c}_{k}": round(r, 4)
                       for (c, k), r in zip([(c, k) for c in CASES for k in ("lp", "milp")], ratios)}}
(DST / "extraction_ratio.json").write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps(out, indent=1))
