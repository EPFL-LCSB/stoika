"""Where the benchmark analysis scripts of this folder read and write.

Every script here accepts two options, parsed when this module is imported (so
that a script's module-level code can use them; any other argument is left to
the script):

  --data-root DIR  the folder holding ``results/census/`` (default:
                   ``$CENSUS_DATA_ROOT``, else this checkout), as for the CENSUS
                   figure scripts (``--data-root data/archive`` for the
                   unpacked data archive). The benchmark records are read from
                   ``DIR/results/census/fba_tfa_benchmark/`` and the
                   frozen core families from
                   ``DIR/results/census/validation_campaign/frozen/``.
  --out-dir DIR    where the products are written, in the records' own layout
                   (``analysis/``, ``report/figures/``,
                   ``sensitivity_debris0/analysis/``,
                   ``sensitivity_debris0/report/figures/``, ``final/``).
                   Default: the records folder itself, which is where the
                   original copies of these scripts wrote.

Recorded intermediate tables (for example ``analysis/run_table.json``, which a
figure script draws from) are always read from the records under
``--data-root``. ``use_records()`` points the frozen benchmark modules
(``scripts/census/benchmark/fba_tfa/bench_common.py``) at the same records.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import sys

#: the code checkout (holds ``scripts/`` and ``src/``)
CODE_ROOT = Path(__file__).resolve().parents[4]
BENCH = CODE_ROOT / "scripts" / "census" / "benchmark" / "fba_tfa"
SENS = CODE_ROOT / "scripts" / "census" / "benchmark" / "fba_tfa_sensitivity"
PREP = CODE_ROOT / "scripts" / "census" / "fba_tfa_benchmark"

_parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
_parser.add_argument("--data-root", type=Path,
                     default=Path(os.environ.get("CENSUS_DATA_ROOT") or CODE_ROOT))
_parser.add_argument("--out-dir", type=Path, default=None)
_args, _ = _parser.parse_known_args(sys.argv[1:])

#: the folder holding ``results/census/``
DATA_ROOT = Path(os.path.abspath(_args.data_root))
#: the benchmark records (inputs)
EXP = DATA_ROOT / "results" / "census" / "fba_tfa_benchmark"
#: the frozen E. coli core families the benchmark read
FROZEN = DATA_ROOT / "results" / "census" / "validation_campaign" / "frozen"
#: where products are written (records layout)
OUT = Path(os.path.abspath(_args.out_dir)) if _args.out_dir is not None else EXP

if not EXP.is_dir():
    raise SystemExit(f"benchmark records missing under --data-root {DATA_ROOT}:\n"
                     "  results/census/fba_tfa_benchmark/\n"
                     "Unpack the CENSUS benchmark data archive and pass its folder as --data-root.")


def use_records():
    """Put the benchmark modules on ``sys.path`` and point ``bench_common`` at the records."""
    for folder in (PREP, BENCH, SENS):
        if str(folder) not in sys.path:
            sys.path.insert(0, str(folder))
    import bench_common as bc
    bc.REPO, bc.EXPERIMENT, bc.FROZEN = DATA_ROOT, EXP, FROZEN
    return bc
