"""Figure F of Additional file 1: Near-minimal slack and organism identity test different limits.

Registry key ``fig7`` in ``_lib/figures.yaml``; drawing code ``_lib/slack_organism.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``organism_prediction/`` <- t17_organism_prediction.py; ``slack_sweep/`` <- t16_slack_sweep.py
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/figF_slack_organism.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig7", "FigF")
