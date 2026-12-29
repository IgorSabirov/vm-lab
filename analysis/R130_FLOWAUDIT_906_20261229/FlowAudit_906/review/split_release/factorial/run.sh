#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
out="$work/out"
mkdir "$out"
echo "Output $out"
g++ -std=c++17 -fopenmp -O3 -Wall compare.cpp -o "$work/test"
g++ -std=c++17 -O3 -Wall phaseY.cpp -o "$work/ty"
"$work/ty" "$out" &
pid=$!
OMP_NUM_THREADS=${OMP_NUM_THREADS:-6} "$work/test" "$out"
wait "$pid"
python3 -B rollup.py "$out"
for name in per_start.csv geo.csv first.csv phaseY.csv; do
 gzip -dc "data/$name.gz" | cmp - "$out/$name"
done
for name in summary.csv paired.csv; do
 cmp "data/$name" "$out/$name"
done
echo OK
