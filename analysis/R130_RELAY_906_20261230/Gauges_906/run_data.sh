#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir -p out logs geometry/data ports/data
for name in unequal alternate long sparse more; do
  (g++ -std=c++17 -O3 -Wall "src/$name.cpp" -o "$tmp/$name" && "$tmp/$name") &
  pids+=($!)
done
(python3 src/measure.py > logs/attempt.txt; cd geometry; python3 solve.py data > ../logs/geometry.txt) &
pids+=($!)
(cd ports; python3 check.py data > ../logs/ports.txt; python3 pairs.py data >> ../logs/ports.txt; cd ../binary; python3 certify.py > ../logs/binary.txt) &
pids+=($!)
for pid in "${pids[@]}";do wait "$pid";done
python3 src/audit.py > logs/audit.txt &
pid=$!
(cd unequal; python3 allq.py; python3 tails.py)
wait "$pid"
python3 src/link.py
python3 src/ablate.py
