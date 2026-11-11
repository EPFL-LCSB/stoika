"""Figure C of Additional file 1: The requested object determines which computation is paid for.

Registry key ``fig4`` in ``_lib/figures.yaml``; drawing code ``_lib/cost_object.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``method_pilot/`` <- t3_calibration.py, t8_certified_pilot.py; ``probe_transport/`` <- run_method_pilot.py (replay)
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/figC_cost_object.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig4", "FigC")
