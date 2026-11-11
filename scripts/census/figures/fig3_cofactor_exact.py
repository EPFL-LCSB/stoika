"""Figure 3 of the article: Without glucose dehydrogenase, the minimum subnetwork size rises to 15 and 36 reactions lose participation at size limit 15.

Registry key ``fig16`` in ``_lib/figures.yaml``; drawing code ``_lib/cofactor_exact.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``exact_biology/`` <- run_exact_biology.py; ``exact_biology_reduced/`` <- run_exact_biology_reduced.py; ``exact_proof_extension/`` <- extend_exact_proof_checks.py; ``exact_summary/`` <- analyze_exact_publication.py; ``glcd_minimum/`` <- run_glcd_minimum.py; ``support_count/`` <- run_support_count.py
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/fig3_cofactor_exact.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig16", "Fig3")
