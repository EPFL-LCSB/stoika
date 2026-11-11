#!/usr/bin/env bash
# CENSUS curation pilot (phase census_curation_pilot_20261103): the declared stage order for ONE case.
# Every stage is its own OS process (the driver takes a compute slot, the stage lock and a per-process
# ledger). Amendment A2 item 5 of the stage-2 instructions: the chain STOPS on any unexpected exit code;
# exit 0 = stage completed (its records may hold documented unresolved items); exit 75 = pilot wall
# limit reached (documented unresolved). After wildtype the marker A2_ITEMS_1_3_DONE is written; the
# comparator follows, then the single extended minimum retry (A2 item 4), which itself waits until every
# primary case chain has reached its marker or stopped.
# Usage: run_curation_pilot_pipeline.sh <case_id>
set -u
case="$1"
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
D="$root/scripts/census/run_curation_pilot.py"
out="$root/results/census/curation_pilot/pipeline/$case"
mkdir -p "$out"
printf '%s\tpipeline\t%s\t%s\n' "$$" "$case" "$(date -Iseconds)" >> "$out/pids.txt"
echo "$(date -Iseconds) CHAIN START (driver sha256 $(sha256sum "$D" | cut -c1-16))" >> "$out/pipeline.log"
stop_chain() {
  local name="$1" rc="$2"
  if [ "$rc" -eq 75 ]; then
    echo "$(date -Iseconds) UNRESOLVED at $name: pilot wall limit (rc=75); chain ends" >> "$out/pipeline.log"
  else
    echo "$(date -Iseconds) CHAIN STOPPED at $name rc=$rc (see $name.log)" >> "$out/pipeline.log"
  fi
  printf '{"case": "%s", "stage": "%s", "rc": %s, "utc": "%s", "log": "pipeline/%s/%s.log"}\n' \
    "$case" "$name" "$rc" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$case" "$name" > "$out/CHAIN_STOPPED.json"
  exit 0
}
run() {
  local name="$1"; shift
  local start; start=$(date +%s)
  echo "$(date -Iseconds) START $name" >> "$out/pipeline.log"
  "${PYTHON:-python}" "$D" "$@" --case "$case" > "$out/$name.log" 2>&1
  local rc=$?
  echo "$(date -Iseconds) END $name rc=$rc wall=$(( $(date +%s) - start ))s" >> "$out/pipeline.log"
  [ "$rc" -eq 0 ] || stop_chain "$name" "$rc"
}
run build --stage build
run certify --stage certify-elimination
run minimum --stage minimum
run union --stage union
run corrected --stage corrected
run cf_define --stage counterfactual --define-only
run cf_certify --stage certify-elimination --family mutant+counterfactual
run counterfactual --stage counterfactual
run wildtype --stage wildtype
echo "$(date -Iseconds) A2_ITEMS_1_3_DONE" >> "$out/pipeline.log"
run comparator --stage comparator
run retry --stage minimum-retry
echo "$(date -Iseconds) PIPELINE DONE" >> "$out/pipeline.log"
