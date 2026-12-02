#!/usr/bin/env python
"""Supervisor of a frozen sensitivity campaign: the primary ``fba_tfa/campaign.py``, unchanged, with its
``DRIVER`` pointed at ``sens_driver.py``. CAMPAIGN JSON ``family`` is ``core_<variant>``; the campaign
folder (the folder of the CAMPAIGN JSON) is the driver's ``--out``, as for the primary campaign.

Usage (from the repository root; normally started detached by ``launch_sensitivity.sh``):
  python scripts/census/benchmark/fba_tfa_sensitivity/sens_campaign.py --campaign <dir>/CAMPAIGN_<variant>.json
"""
from __future__ import annotations

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sens_family as sf  # noqa: E402,F401  (puts the primary benchmark folder on sys.path)
import campaign as primary_campaign  # noqa: E402

primary_campaign.DRIVER = HERE / "sens_driver.py"

if __name__ == "__main__":
    raise SystemExit(primary_campaign.main())
