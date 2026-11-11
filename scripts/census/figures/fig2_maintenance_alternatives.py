"""Figure 2 of the article: Direct identification resolves reactions across large subnetwork families.

Registry key ``fig20`` in ``_lib/figures.yaml``; drawing code ``_lib/maintenance_alternatives.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``ceiling_series/`` <- run_ceiling_series.py; ``membership_baseline/`` <- run_membership_baseline.py; ``support_count/`` <- run_support_count.py
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/fig2_maintenance_alternatives.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig20", "Fig2")
