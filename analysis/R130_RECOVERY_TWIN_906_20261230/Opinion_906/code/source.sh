#!/bin/bash
set -eu
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp -r raw "$tmp"
sh "$tmp/raw/confirm/run.sh"
for f in cycles counts periodic_examples ties;do cmp raw/confirm/$f.csv "$tmp/raw/confirm/$f.csv"; echo "$f OK";done
for f in independent independent10;do g++ -fopenmp -O3 -std=c++17 "$tmp/raw/audit/$f.cpp" -o "$tmp/$f"; "$tmp/$f" > "$tmp/$f.csv"; cmp raw/audit/$f.csv "$tmp/$f.csv"; echo "$f OK";done
(cd "$tmp/raw/audit" && python3 -B periods.py > "$tmp/periods.csv")
cmp raw/audit/periods.csv "$tmp/periods.csv"
echo 'periods OK'
