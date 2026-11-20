"""Figure 4 of the article: Loopless and thermodynamic constraints retain the ED participation pattern; a positive driving-force margin shifts it to larger subnetworks.

Registry key ``fig18`` in ``_lib/figures.yaml``; drawing code ``_lib/search_verification.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``exact_biology_reduced/`` <- run_exact_biology_reduced.py; ``exact_summary/`` <- analyze_exact_publication.py; ``genome_closure/`` <- run_genome_closure.py; ``glcd_minimum/`` <- run_glcd_minimum.py; ``soundness_followup/`` <- run_soundness_followup.py; ``validation_campaign/`` <- run_validation_campaign.py; ``validation_summary/`` <- analyze_validation_publication.py
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/fig4_thermo_sensitivity.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig18", "Fig4")
