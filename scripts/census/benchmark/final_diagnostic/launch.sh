#!/usr/bin/env bash
# Start the final targeted diagnostic batch DETACHED: `setsid -f` gives fd_driver.py its own session and
# process group (pid/pgid in RUNNING.json); each support then runs in its own process group under the
# primary driver.execute. Not a resume tool: the batch runs once (no retries).
# Usage (from the repository root):
#   bash results/census/fba_tfa_benchmark/final_diagnostic_debris0/code/launch.sh
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
batch="$(dirname "$here")"
repo="$(cd "$batch/../../../.." && pwd)"
if [ -e "$batch/RUNNING.json" ] || [ -e "$batch/DONE.json" ] || [ -e "$batch/FAILED.json" ]; then
  echo "refusing: the batch has already been started" >&2; exit 1
fi
mkdir -p "$batch/logs"
log="$batch/logs/driver_$(date -u +%Y%m%dT%H%M%SZ).log"
cd "$repo"
PYTHONHASHSEED=0 setsid -f "${PYTHON:-python}" "$here/fd_driver.py" --manifest "$batch/MANIFEST.json" > "$log" 2>&1 < /dev/null
echo "launched: driver log $log; pid/pgid in $batch/RUNNING.json"
