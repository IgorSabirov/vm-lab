#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
d=$1; mkdir -p "$d";d=$(cd "$d" && pwd)
work=$(mktemp -d); trap 'rm -rf "$work"' EXIT
cd "$work"
for name in ADD_Nash ADD_Common M1_R130;do unzip -q "$root/inputs/$name.zip";done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -B M1_R130/check.py --sources "$root/ghphase" >"$d/sources.log"
python3 -B ADD_Nash/compare.py "$root/ghphase/m1_symmetry/active.cpp" >"$d/active.log"
cp ADD_Nash/rk*.csv "$d/"
for f in "$d"/rk*.csv;do unzip -p "$root/inputs/ADD_Nash.zip" "ADD_Nash/${f##*/}" | cmp - "$f";done
python3 -B ADD_Nash/validate_source.py ADD_Common >"$d/nash.log"
