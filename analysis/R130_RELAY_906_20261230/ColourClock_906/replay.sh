#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [[ -f SHA256SUMS.json ]]; then python3 -B check_manifest.py verify .; fi
mkdir -p "$tmp/results"
python3 -B inverse/demo.py
python3 -B code/measure.py "$tmp/results"
python3 -B code/minimal.py "$tmp/results"
python3 -B code/single.py "$tmp/results"
python3 -B code/order.py "$tmp/results"
cp -r blind "$tmp/"
python3 -B "$tmp/blind/blind.py"
cmp blind/blind.csv "$tmp/blind/blind.csv"
python3 -B "$tmp/blind/check.py"
python3 -B bits/verify.py "$tmp/bits_data"
diff -ru bits/data "$tmp/bits_data"
if [[ "${1:-}" == --quick ]]; then
  for f in "$tmp"/results/*.csv; do cmp "results/$(basename "$f")" "$f"; done
else
  python3 -B code/orient.py "$tmp/results"
  g++ -O3 -std=c++17 code/sweep.cpp -o "$tmp/sweep"
  "$tmp/sweep" 13 96 "$tmp/results"
  python3 -B code/tail.py "$tmp/results"
  python3 -B code/audit.py "$tmp/results"
  diff -ru results "$tmp/results"
  python3 -B inverse/test.py "$tmp/inverse_data"
  diff -ru inverse/data "$tmp/inverse_data"
fi
echo "Verified."
