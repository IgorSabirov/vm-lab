#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [ -f SHA256SUMS.json ]; then python3 check_manifest.py verify .; fi
python3 code/return_test.py "$tmp"
python3 code/forced.py "$tmp"
python3 code/recheck.py "$tmp"
python3 code/orders.py "$tmp"
python3 code/mirror.py "$tmp"
python3 code/channels.py "$tmp"
cp -r minus "$tmp/minus"
(cd "$tmp/minus"
  python3 blind.py
  python3 check.py >recheck.txt
  cmp results.txt recheck.txt
)
cmp minus/blind.csv "$tmp/minus/blind.csv"
if [[ "${1:-}" == "--full" ]]; then
  python3 code/check.py "$tmp" &
  cpid=$!
  (g++ -O3 -std=c++17 code/wave.cpp -o "$tmp/wave"; "$tmp/wave" 15 10 "$tmp") &
  wpid=$!
  (cd arrow; python3 test.py "$tmp/arrow"; diff -ru data "$tmp/arrow")
  bash periodic/run.sh
  bash shield/run.sh
  wait "$wpid"
  wait "$cpid"
  for f in results/*.csv; do cmp "$f" "$tmp/$(basename "$f")";done
else
  for f in "$tmp"/*.csv;do cmp "$f" "results/$(basename "$f")";done
fi
echo "Exact replay OK"
