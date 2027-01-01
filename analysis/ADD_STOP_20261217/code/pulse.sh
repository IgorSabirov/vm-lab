#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=$(realpath "$1")
python3 -B code/pulse.py "$out"
g++ -std=c++17 -O3 -Icode "$out/pulse.cpp" -o "$out/pulse"
"$out/pulse" "$out" > "$out/pulse.csv"
