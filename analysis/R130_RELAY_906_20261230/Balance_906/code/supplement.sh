#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../laws"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export OMP_NUM_THREADS=3
for code in fixed8 zero8;do
 g++ -O3 -fopenmp -std=c++17 "$code.cpp" -o "$tmp/$code"
 if [[ $code == fixed8 ]];then n=7;else n=8;fi
 "$tmp/$code" "$n" 8 "$tmp/$code.csv"
 cmp "$tmp/$code.csv" "$code.csv"
done
g++ -O3 -fopenmp -std=c++17 extend.cpp -o "$tmp/extend"
"$tmp/extend" > "$tmp/extended.csv"
cmp "$tmp/extended.csv" extended.csv
python3 -B blind.py "$tmp" --positive
cmp "$tmp/blind.csv" blind.csv
cmp "$tmp/obstructions.csv" obstructions.csv
echo PASS
