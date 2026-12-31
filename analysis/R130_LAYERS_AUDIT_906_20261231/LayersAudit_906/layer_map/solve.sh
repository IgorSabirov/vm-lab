#!/bin/bash
set -euo pipefail
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
base=$(dirname "$0")
src="$1/JointWrites_906/allcol"
sed '/^int main(/,$d' "$src/path.cpp" > "$tmp/parts.hpp"
g++ -O3 -march=native -std=c++17 -I "$src" -I "$tmp" "$base/${3:-return}.cpp" -o "$tmp/solver"
if [ "${3:-return}" = extend ]; then "$tmp/solver" "$src/actual_paths.csv" "$2/return.csv" > "$2/extend.csv"; else "$tmp/solver" "$src/actual_paths.csv" > "$2/return.csv"; fi
