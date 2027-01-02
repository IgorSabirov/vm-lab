#!/bin/bash
set -euo pipefail
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
base=$(dirname "$0")
src="$1/JointWrites_906/allcol"
g++ -O3 -march=native -std=c++17 -I "$src" "$base/early.cpp" -o "$tmp/early"
n=${THREADS:-6}
pids=()
for ((i=0;i<n;i++)); do
 (awk -F, -v i="$i" -v n="$n" '$3=="-1"{if(k++ % n == i)print $1}' "$2/return.csv" | "$tmp/early" "$src/actual_paths.csv" > "$tmp/$i.csv") &
 pids+=("$!")
done
for p in "${pids[@]}"; do wait "$p"; done
(head -1 "$tmp/0.csv"; cat "$tmp"/*.csv | grep -v '^row,' | LC_ALL=C sort -t, -k1,1n) > "$2/early.csv"
