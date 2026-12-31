#!/bin/bash
set -euo pipefail
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
base=$(dirname "$0")
src="$1/JointWrites_906/allcol"
if [[ -n ${BINARY:-} ]]; then bin=$BINARY; else
 sed '/^int main(/,$d' "$src/path.cpp" > "$tmp/parts.hpp"
 g++ -O3 -march=native -std=c++17 -I "$src" -I "$tmp" "$base/mitm.cpp" -o "$tmp/go"
 bin=$tmp/go
fi
n=${THREADS:-5}
function batch {
 local inp=$1 T=$2 h=$3 cap=$4
 local pids=()
 for ((i=0;i<n;i++)); do
 (awk -F, -v i="$i" -v n="$n" 'NR>1 && $7!="1"{if(k++ % n == i)print $1}' "$inp" | "$bin" "$src/actual_paths.csv" "$T" "$h" "$cap" > "$tmp/$i.csv") &
 pids+=("$!")
 done
 for p in "${pids[@]}"; do wait "$p"; done
 (head -1 "$tmp/0.csv"; cat "$tmp"/*.csv | grep -v '^row,' | LC_ALL=C sort -t, -k1,1n) > "$out/meet$T.csv"
 cut -d, -f7 "$out/meet$T.csv" | sort | uniq -c
}
out=$2
batch "$out/relax.csv" 20 10 80000
batch "$out/meet20.csv" 26 13 140000
batch "$out/meet26.csv" 30 15 240000
if grep -qE ',(-[12]|0),0,$' "$out/meet30.csv";then batch "$out/meet30.csv" 34 17 450000; fi
