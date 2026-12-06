"""S1 Appendix, Fig P: the controlled FBA/TFA benchmark, declared sensitivity family (debris0).

Four panels, each one image of the Word master: (a) run status with witness and reaction counts,
(b) confirmed reactions, (c) time and cost, (d) water and oxygen transport in the witnesses. Drawn by
``scripts/census/benchmark/analysis/make_figures_debris0.py`` (see ``scripts/census/benchmark/README.md``)
from the benchmark's recorded analysis tables under ``results/census/``:
``fba_tfa_benchmark/sensitivity_debris0/analysis/*_debris0.json``, the primary ``analysis/`` tables and,
for the certified exclusions in panel b, ``fba_tfa_benchmark/final/{october_exact_exclusions,final_checks}.json``
(erratum of 2026-12-04).

    python scripts/census/figures/figP_fba_tfa_sensitivity.py [--data-root DIR] [--out-dir DIR]

Writes ``sensitivity_debris0/report/figures/fig{a,b,c,d}_debris0_*.{png,pdf}`` under --out-dir.
"""

import argparse
import os
from pathlib import Path
import runpy
import sys

CODE_ROOT = Path(__file__).resolve().parents[3]
PRODUCER = CODE_ROOT / "scripts" / "census" / "benchmark" / "analysis" / "make_figures_debris0.py"

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-root", type=Path, default=Path(os.environ.get("CENSUS_DATA_ROOT") or CODE_ROOT),
                    help="folder holding results/census/ (default: this checkout; or the unpacked data archive)")
    ap.add_argument("--out-dir", type=Path, default=CODE_ROOT / "figures" / "census" / "paper" / "FigP",
                    help="where the panels are written (default: figures/census/paper/FigP)")
    a = ap.parse_args()
    sys.path.insert(0, str(PRODUCER.parent))
    sys.argv = [str(PRODUCER), "--data-root", str(a.data_root), "--out-dir", str(a.out_dir)]
    runpy.run_path(str(PRODUCER), run_name="__main__")
