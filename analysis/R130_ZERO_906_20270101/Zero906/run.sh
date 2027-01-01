#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp -r src build.sh check.py "$tmp"/
(cd "$tmp" && bash build.sh && PYTHONPATH=src python3 -B check.py .)
if [[ ${1:-} == record ]]; then cp "$tmp"/{words.csv,summary.json} results/; fi
cmp "$tmp/words.csv" results/words.csv
cmp "$tmp/summary.json" results/summary.json
python3 -B classes.py "$tmp"
echo OK
