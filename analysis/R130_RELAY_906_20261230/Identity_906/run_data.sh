#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir -p out logs
for name in allcuts verify census;do
 (g++ -std=c++17 -O3 -Wall "src/$name.cpp" -o "$tmp/$name" && "$tmp/$name") &
 pids+=($!)
done
(cd four; python3 certify.py > ../logs/four.txt) &
pids+=($!)
(cd mirror; g++ -std=c++17 -O3 -Wall observe.cpp -o "$tmp/mirror"; "$tmp/mirror"; python3 prove.py > ../logs/mirror.txt) &
pids+=($!)
(cd phase; python3 phases.py; python3 mixed.py; python3 affine.py) > logs/phase.txt &
pids+=($!)
(g++ -std=c++17 -O3 -Wall src/search.cpp -o "$tmp/search"; python3 src/blind.py "$tmp/search") &
pids+=($!)
python3 src/necessity.py >logs/necessity.txt
for pid in "${pids[@]}";do wait "$pid";done
g++ -std=c++17 -O3 -Wall src/select.cpp -o "$tmp/sample"
"$tmp/sample"
python3 src/check.py > logs/check.txt
