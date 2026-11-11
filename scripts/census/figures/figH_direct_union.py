"""Figure H of Additional file 1: Direct union queries separate reaction coverage from network enumeration.

Registry key ``fig9`` in ``_lib/figures.yaml``; drawing code ``_lib/direct_union.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``union_direct/`` <- run_union_qualification.py
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/figH_direct_union.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig9", "FigH")
