#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=$(realpath "$1")
python3 -B code/local.py "$out"
g++ -std=c++17 -O3 -Icode "$out/local.cpp" -o "$out/local"
"$out/local" "$out" > "$out/local.csv"
