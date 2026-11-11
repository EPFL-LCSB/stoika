"""Figure L of Additional file 1: Task qualification reports what the computation establishes.

Registry key ``fig13`` in ``_lib/figures.yaml``; drawing code ``_lib/participation_study.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``participation_study/`` <- run_publication_study.py, continue_publication_study.py, analyze_publication_study.py
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/figL_whole_network_tasks.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig13", "FigL")
