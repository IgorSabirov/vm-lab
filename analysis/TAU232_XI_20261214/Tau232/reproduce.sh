#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
sha256sum -c plan.sha256 extra.sha256 binary.sha256
tmp="$(mktemp -d)"
trap 'rm -rf -- "$tmp"' EXIT
python3 -m zipfile -e inputs/Check666.zip "$tmp"
(cd "$tmp/Lines666" && python3 check_manifest.py verify . && bash reproduce.sh)
mkdir -p "$tmp/new"
python3 code/direct.py "$tmp/new" "$tmp/Lines666/runs/data/rule232.csv"
python3 code/counts.py "$tmp/new"
g++ -O3 -std=c++17 -Wall -Wextra code/control.cpp -o "$tmp/control"
"$tmp/control" "$tmp/new/cpp.csv"
python3 code/compare.py "$tmp/new"
python3 code/histogram.py "$tmp/new"
diff -qr "$tmp/new" runs/primary
node code/page_check.js
echo 'PASS. Tables match the frozen outputs byte for byte.'
