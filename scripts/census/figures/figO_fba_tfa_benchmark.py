"""S1 Appendix, Fig O: the controlled FBA/TFA benchmark, frozen (primary) family.

Four panels, each one image of the Word master: (a) completion status of every planned run,
(b) union sizes, (c) cost decomposition, (d) support counts. Drawn by
``scripts/census/benchmark/analysis/make_figures.py`` (see ``scripts/census/benchmark/README.md``)
from the benchmark's recorded analysis tables under ``results/census/``:
``fba_tfa_benchmark/analysis/{run_table,identity_comparisons,review_round1_checks}.json`` and, for
panels b and d, ``fba_tfa_benchmark/final/october_exact_exclusions.json`` (erratum of 2026-12-04:
FRD7 and SUCDi certified excluded at C = 36 and 37 by earlier direct exact queries).

    python scripts/census/figures/figO_fba_tfa_benchmark.py [--data-root DIR] [--out-dir DIR]

Writes ``report/figures/fig{a,b,c,d}_*.{png,pdf}`` under --out-dir.
"""

import argparse
import os
from pathlib import Path
import runpy
import sys

CODE_ROOT = Path(__file__).resolve().parents[3]
PRODUCER = CODE_ROOT / "scripts" / "census" / "benchmark" / "analysis" / "make_figures.py"

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-root", type=Path, default=Path(os.environ.get("CENSUS_DATA_ROOT") or CODE_ROOT),
                    help="folder holding results/census/ (default: this checkout; or the unpacked data archive)")
    ap.add_argument("--out-dir", type=Path, default=CODE_ROOT / "figures" / "census" / "paper" / "FigO",
                    help="where the panels are written (default: figures/census/paper/FigO)")
    a = ap.parse_args()
    sys.path.insert(0, str(PRODUCER.parent))
    sys.argv = [str(PRODUCER), "--data-root", str(a.data_root), "--out-dir", str(a.out_dir)]
    runpy.run_path(str(PRODUCER), run_name="__main__")
