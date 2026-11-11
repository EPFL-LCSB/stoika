"""Figure E of Additional file 1: A larger counted pool need not be harder to condition or classify.

Registry key ``fig6`` in ``_lib/figures.yaml``; drawing code ``_lib/scale_results.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``organisms/`` <- t11_organism_calibration.py; ``scale_series/`` <- t15_scale_ladder.py
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/figE_scale_results.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig6", "FigE")
