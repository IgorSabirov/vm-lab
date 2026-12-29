#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
if [[ -e SHA256SUMS.json ]]; then python3 -B check_manifest.py verify .;fi
python3 -B check_manifest.py verify split_release
mkdir "$work/new"
bash auditlong/run.sh > "$work/long.log" 2>&1 & a=$!
bash auditdiv/run.sh > "$work/div.log" 2>&1 & b=$!
python3 -B auditorder/order.py "$work/orders" > "$work/order.log" & c=$!
python3 -B discover.py "$work/new/blindblocks.csv" > "$work/disc.log"
python3 -B sync.py "$work/new/sync.csv" > "$work/sync.log"
python3 -B syncback.py "$work/new/syncback.csv"
python3 -B survey.py "$work/new"
python3 -B clocks.py "$work/new"
diff -qr result "$work/new"
wait "$b" || { tail -10 "$work/div.log";exit 1; }
wait "$c" || { tail -10 "$work/order.log";exit 1; }
diff -qr auditorder/result "$work/orders"
wait "$a" || { tail -10 "$work/long.log";exit 1; }
tail -3 "$work/long.log"
tail -1 "$work/div.log"
echo 'All tables matched.'
