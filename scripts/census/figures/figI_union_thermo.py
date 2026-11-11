"""Figure I of Additional file 1: Direct queries transfer to frozen thermodynamic families.

Registry key ``fig10`` in ``_lib/figures.yaml``; drawing code ``_lib/union_thermo.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``union_thermo/`` <- run_union_thermo_qualification.py, run_union_thermo_followup.py
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/figI_union_thermo.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig10", "FigI")
