#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
base="$PWD"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp *.py *.cpp "$tmp"
cd "$tmp"
python3 -B blind.py
python3 -B check.py
python3 -B branch.py > branch.log
python3 -B certify.py
g++ -std=c++17 -O3 tri.cpp -o tri
./tri 10 2048 > tri.log 2>words.csv
python3 -B census.py words.csv
for f in "$base"/*.csv "$base"/tri.log; do cmp "$f" "$(basename "$f")"; done
echo "All tables verified."
