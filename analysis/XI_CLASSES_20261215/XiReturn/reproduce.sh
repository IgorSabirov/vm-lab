#!/usr/bin/env bash
set -euo pipefail
test "$#" -eq 1
o=$(realpath -m "$1")
cd "$(dirname "$0")"
mkdir "$o"
sha256sum -c PLAN.sha256
w=$(mktemp -d)
trap 'rm -rf -- "$w"' EXIT
g++ -std=c++17 -O3 inputs/scan.cpp -o "$w/scan"
"$w/scan" "$w"
cmp "$w/A3_new.csv" inputs/A3_new.csv
echo "A3_new.csv matched byte for byte"
python3 -B code/return.py "$o"
bash later.sh "$o"
if [[ -d runs/primary ]]; then diff -qr runs/primary "$o"; echo 'All CSV files identical.'; fi
