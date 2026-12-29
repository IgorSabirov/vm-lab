#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
out="${1:?supply a fresh path}"
mkdir "$out"
g++ -std=c++17 -Wall -Wextra -O3 rays.cc -o "$out/scan"
"$out/scan" "$out"
rm "$out/scan"
python3 -B formula.py "$out"
