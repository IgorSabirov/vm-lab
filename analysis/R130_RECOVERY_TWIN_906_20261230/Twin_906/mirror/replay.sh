#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
base=$PWD
unset PYTHONOPTIMIZE
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
g++ -std=c++17 -O3 -fopenmp "$base/mirror.cpp" -o mirror
g++ -std=c++17 -O3 -fopenmp "$base/radii.cpp" -o radii
./mirror
./radii
./radii image
python3 -B "$base/check.py"
for name in conjugacy radii reflected_radii witnesses reflected_witnesses;do
 cmp "$base/$name.csv" "$name.csv"
done
echo 'Mirror checks reproduced.'
