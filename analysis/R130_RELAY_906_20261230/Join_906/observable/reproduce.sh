#!/usr/bin/env bash
set -euo pipefail
dest=$(realpath -m "${1:?output directory required}")
cd "$(dirname "$0")"
mkdir -p "$dest"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
g++ -O3 -std=c++17 -fopenmp test.cpp -o "$tmp/test"
g++ -O3 -std=c++17 -fopenmp cycles.cpp -o "$tmp/cycles"
"$tmp/test" wide.csv "$dest/windows.csv" $(cat settings.txt)
"$tmp/cycles" wide.csv "$dest/cycles.csv"
python3 -B process.py "$dest"
python3 -B verify.py "$dest"
python3 -B positive.py "$dest"
for name in windows.csv cycles.csv optima.csv aggregate.csv positive.csv; do cmp "$dest/$name" "$name"; done
