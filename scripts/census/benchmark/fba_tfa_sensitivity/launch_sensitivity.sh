#!/usr/bin/env bash
# Start, or resume, a frozen SENSITIVITY campaign of the FBA/TFA benchmark DETACHED (as the primary
# launch_campaign.sh does): `setsid -f` gives the supervisor (sens_campaign.py) its own session and
# process group (pid = pgid, both recorded in RUNNING.json next to the CAMPAIGN JSON). stdout/stderr go
# to <campaign dir>/logs/supervisor_<utc>.log; the driver writes logs/driver_<utc>.log.
# Resume is the same command: runs with a final record are skipped, interrupted ones repeated.
#
# Usage (from the repository root):
#   bash scripts/census/benchmark/fba_tfa_sensitivity/launch_sensitivity.sh \
#       results/census/fba_tfa_benchmark/sensitivity_debris0/CAMPAIGN_debris0.json
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../../../.." && pwd)"
campaign="$(realpath "$1")"
dir="$(dirname "$campaign")"
mkdir -p "$dir/logs"
log="$dir/logs/supervisor_$(date -u +%Y%m%dT%H%M%SZ).log"
cd "$repo"
setsid -f "${PYTHON:-python}" "$here/sens_campaign.py" --campaign "$campaign" > "$log" 2>&1 < /dev/null
echo "launched: supervisor log $log; pid/pgid in $dir/RUNNING.json"
