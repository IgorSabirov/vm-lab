#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-5}
unset PYTHONOPTIMIZE
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
g++ -std=c++17 -O3 -fopenmp extend.cpp -o "$work/long"
g++ -std=c++17 -O3 dense_verify.cpp -o "$work/verify"
"$work/long" 18 G "$work/G.csv"
"$work/long" 16 S "$work/S.csv"
for l in G S; do gzip -dc "data/$l.csv.gz" | cmp - "$work/$l.csv";done
python3 -B calc.py "$work/out" "$work/G.csv" "$work/S.csv"
"$work/verify" "$work/out/returns.csv"
for path in "$work/out"/*.csv;do cmp "data/$(basename "$path")" "$path";done
echo "All numerical outputs matched."
