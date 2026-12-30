#!/usr/bin/env bash
set -euo pipefail
mkdir -p logs data/states
for kind in twin vac perfect blank; do
  pids=()
  for k in 0 1 2 3; do
    for s in p m; do
      python3 code/grow.py "$k" "$s" "$kind" >"logs/p${k}${s}_${kind}.log" 2>&1 &
      pids+=("$!")
    done
  done
  failed=0
  for task in "${pids[@]}"; do
    wait "$task" || failed=1
  done
  if ((failed)); then echo "Failed G1 batch $kind. See logs/." >&2; exit 1; fi
done
