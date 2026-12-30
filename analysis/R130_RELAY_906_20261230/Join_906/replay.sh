#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [[ "${1:-}" == "--snapshot" ]];then r=results;else r=$tmp/results;fi
mkdir -p "$r"
python3 -B standalone/verify.py "$tmp/lattice"
diff -r standalone/data "$tmp/lattice"
python3 -B code/pure_event.py "$r"
python3 -B bridge/verify.py "$tmp/probes" inputs/wide.csv
for x in real classify summary;do cmp "bridge/$x.csv" "$tmp/probes/$x.csv";done
python3 -B code/onepair.py "$r"
python3 -B code/gen.py "$r"
python3 -B code/relax.py "$r"
for x in direct dense_check cycles8 fit;do
  g++ -O3 -std=c++17 -fopenmp code/$x.cpp -o "$tmp/$x"
  if [[ "$x" == cycles8 ]];then "$tmp/$x" "$r/direct.csv" "$r/cycles8.csv";else "$tmp/$x" "$r";fi
done
python3 -B code/link.py "$r"
python3 -B code/full.py "$r/fit.txt"
python3 -B code/recurrence.py "$r"
python3 -B code/growth.py "$r"
python3 -B inputs/c1_check.py --full
if [[ "$r" != results ]];then diff -r results "$r";fi
if [[ "${1:-}" == "--all" ]];then
  bash observable/reproduce.sh "$tmp/full"
  for x in capture verify;do python3 -B kinematic/$x.py > "$tmp/$x.csv"; done
  cmp "$tmp/capture.csv" kinematic/capture.csv
  cmp "$tmp/verify.csv" kinematic/check.csv
else
  cp observable/{cycles,windows}.csv "$tmp/"
  (cd observable;python3 -B verify.py "$tmp";python3 -B positive.py "$tmp")
  cmp "$tmp/positive.csv" observable/positive.csv
fi
echo PASS
