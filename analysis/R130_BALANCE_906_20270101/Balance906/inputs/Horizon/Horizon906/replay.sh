#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
export PYTHONUTF8=1
python3 -B check_manifest.py verify .
tmp="$(mktemp -d)"
trap 'rm -rf -- "$tmp"' EXIT
for item in clocks proof delays geometry; do
    python3 -B "src/$item.py" > "$tmp/$item.json"
    cmp "$tmp/$item.json" "results/$item.json"
    printf '%s verified\n' "$item"
done
python3 -B factors/check.py > "$tmp/factors.json"
cmp "$tmp/factors.json" factors/results.json
python3 -B validate_clock/verify.py > "$tmp/independent.txt"
cmp "$tmp/independent.txt" validate_clock/verified.txt
cat "$tmp/independent.txt"
python3 -B report.py > "$tmp/report.html"
cmp "$tmp/report.html" Horizon906.html
printf '%s\n' 'All data and report reproduced.'
