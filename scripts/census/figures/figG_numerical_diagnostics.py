"""Figure G of Additional file 1: Feasibility and numerical soundness precede biological interpretation.

Registry key ``fig8`` in ``_lib/figures.yaml``; drawing code ``_lib/numerical_diagnostics.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``organisms/`` <- t11_organism_calibration.py
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/figG_numerical_diagnostics.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig8", "FigG")
