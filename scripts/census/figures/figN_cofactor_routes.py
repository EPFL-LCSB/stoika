"""Figure N of Additional file 1: Cofactor-sensitive witnesses do not establish a minimum or closed union.

Registry key ``fig15`` in ``_lib/figures.yaml``; drawing code ``_lib/followup_checks.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``participation_followup/`` <- analyze_publication_followup.py, verify_rational_counterexample.py
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/figN_cofactor_routes.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig15", "FigN")
