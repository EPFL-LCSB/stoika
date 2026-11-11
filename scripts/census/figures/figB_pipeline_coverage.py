"""Figure B of Additional file 1: Coverage depends on the pipeline and certification pass.

Registry key ``fig3`` in ``_lib/figures.yaml``; drawing code ``_lib/pipeline_coverage.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``method_pilot/`` <- t3_calibration.py, t8_certified_pilot.py; ``probe_transport/`` <- run_method_pilot.py (replay)
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/figB_pipeline_coverage.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig3", "FigB")
