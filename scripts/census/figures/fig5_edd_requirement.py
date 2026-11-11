"""Figure 5 of the article: The metabolic task and permitted subnetwork size determine whether EDD is required, optional or absent in Pseudomonas putida.

Registry key ``fig19`` in ``_lib/figures.yaml``; drawing code ``_lib/edd_requirement.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``ceiling_series/`` <- run_ceiling_series.py; ``maintenance_summary/`` <- run_maintenance_application.py, analyze_maintenance_summary.py; ``soundness_followup/`` <- run_soundness_followup.py
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/fig5_edd_requirement.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig19", "Fig5")
