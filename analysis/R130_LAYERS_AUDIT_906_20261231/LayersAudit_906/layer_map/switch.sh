#!/bin/bash
set -euo pipefail
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
base=$(dirname "$0")
src="$1/JointWrites_906/allcol"
sed '/^int main(/,$d' "$src/path.cpp" > "$tmp/parts.hpp"
sed '/^struct Node/,$d' "$base/mitm.cpp" > "$tmp/state.hpp"
g++ -O3 -march=native -std=c++17 -I "$src" -I "$tmp" "$base/switch.cpp" -o "$tmp/switch"
n=${THREADS:-4}
pids=()
for ((i=0;i<n;i++)); do
 (awk -F, -v i="$i" -v n="$n" '$3=="-1"{if(int((k++) / 10) % n == i)print $1}' "$2/return.csv" | "$tmp/switch" "$src/actual_paths.csv" > "$tmp/$i.csv") &
 pids+=("$!")
done
for p in "${pids[@]}"; do wait "$p"; done
(head -1 "$tmp/0.csv"; cat "$tmp"/*.csv | grep -v '^row,' | LC_ALL=C sort -t, -k1,1n) > "$2/switch.csv"
