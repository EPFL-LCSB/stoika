"""Figure A of Additional file 1: Exact references expose classification errors and incomplete coverage.

Registry key ``fig2`` in ``_lib/figures.yaml``; drawing code ``_lib/exact_closure.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``first_figures/`` <- run_method_pilot.py, run_exact_controls.py; ``probe_transport/`` <- run_method_pilot.py (replay); ``soundness_replay/`` <- run_method_pilot.py (replay)
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/figA_exact_closure.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig2", "FigA")
