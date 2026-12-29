#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
d="${1:-out}"
mkdir -p "$d"
pids=()
for law in F Y V X S G; do
 (python3 -B induct.py "$d" "$law" > "$d/$law.log" && python3 -B validate.py "$d" "$law") &
 pids+=("$!")
done
for pid in "${pids[@]}";do wait "$pid";done
python3 -B summary.py "$d"
