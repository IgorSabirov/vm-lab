#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
g++ -O3 -fopenmp -std=c++17 sectors.cpp -o "$tmp/sectors"
g++ -O3 -fopenmp -std=c++17 groups.cpp -o "$tmp/groups"
"$tmp/sectors" 3 8 "$tmp/sectors.csv"
cmp "$tmp/sectors.csv" sectors.csv
"$tmp/groups" > "$tmp/groups.csv"
cmp "$tmp/groups.csv" groups.csv
python3 -B check.py
python3 -B asymmetric.py
python3 -B affine.py --positive
for code in fixed8 zero8;do
 g++ -O3 -fopenmp -std=c++17 "$code.cpp" -o "$tmp/$code"
 if [[ $code == fixed8 ]];then n=7;else n=8;fi
 "$tmp/$code" "$n" 8 "$tmp/$code.csv"
 cmp "$tmp/$code.csv" "$code.csv"
done
python3 -B fixed8.py > "$tmp/selections8.csv"
cmp "$tmp/selections8.csv" selections8.csv
g++ -O3 -fopenmp -std=c++17 extend.cpp -o "$tmp/extend"
"$tmp/extend" > "$tmp/extended.csv"
cmp "$tmp/extended.csv" extended.csv
python3 -B blind.py "$tmp" --positive
cmp "$tmp/blind.csv" blind.csv
cmp "$tmp/obstructions.csv" obstructions.csv
