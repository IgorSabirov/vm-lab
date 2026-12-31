#!/usr/bin/env bash
# Run in a disposable copy. No network access.
set -euo pipefail
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
sha256sum -c sources.sha256
cp inputs/G3.csv synch/G3.csv
sh synch/run.sh
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
build(){ g++ -O3 -march=native -std=c++17 -fopenmp "$1" -o "$tmp/program"; }
build allcol/full.cpp
"$tmp/program" > allcol/totals.csv
build allcol/path.cpp
"$tmp/program"
"$tmp/program" both
build tests/independent.cpp
"$tmp/program" > tests/actual.csv
"$tmp/program" both > tests/both.csv
build tests/other_channels.cpp
"$tmp/program" > tests/channels.csv
for n in primary third eight project_pairs; do
  python3 -B tests/$n.py > "$tmp/$n.log"
  if [ "$n" = primary ]; then n=first; fi
  cmp "$tmp/${n/first/primary}.log" "tests/$n.log"
done
sh small/run.sh
build bridge/eligible.cpp
(cd bridge && "$tmp/program" ../inputs/G3.csv > "$tmp/eligible.csv")
cmp "$tmp/eligible.csv" bridge/eligible.csv
python3 -B bridge/field.py synch/witness_pair.csv > bridge/field.csv
python3 -B bridge/witness_signal.py synch/witness_pair.csv > "$tmp/witness_signal.csv"
cmp "$tmp/witness_signal.csv" bridge/witness_signal.csv
python3 -B tests/check.py > "$tmp/summary.json"
cmp "$tmp/summary.json" tests/summary.json
sha256sum -c generated.sha256
