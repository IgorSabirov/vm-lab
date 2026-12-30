#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
base=$PWD
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} LC_ALL=C
unset PYTHONOPTIMIZE
dest=$(mktemp -d)
trap 'rm -rf "$dest"' EXIT
cp -r code raw census recovery "$dest"
cd "$dest"
mkdir results
if [ "${1:-}" != quick ]; then
 (bash code/source.sh && echo 'Baseline complete') &
 prior=$!
fi
cmp raw/confirm/cycles.csv census/reference.csv
cmp raw/audit/periodic.csv census/periodic.csv
for p in census recovery raw/discovery/split_release/laws; do cmp raw/audit/dense.py "$p/dense.py"; done
(cd recovery && python3 probe.py && python3 dense_control.py)
for f in recovery/*.csv;do cmp "$f" "$base/$f";done
echo 'Recovery probes verified'
if [ "${1:-}" != quick ]; then
 (cd census && python3 classify.py > /dev/null && python3 refine.py > /dev/null && python3 probe.py > /dev/null)
 for f in census/*.csv census/counts.json;do cmp "$f" "$base/$f";done
 echo 'Periodic census verified'
fi
g++ -std=c++17 -fopenmp -O3 code/front.cpp -o front
./front
echo 'Full unlabelled refinement complete'
python3 code/active.py > active.log
python3 code/isolated.py > isolated.log
python3 code/wait.py
python3 code/anonymous.py
python3 code/single.py
python3 code/pair.py
python3 code/cert.py > cert.log
g++ -std=c++17 -O3 code/verify.cpp -o verify
./verify
python3 code/boundaries.py
python3 code/asymptotic.py > full.log
./verify full
python3 code/boundaries.py full
python3 code/tail_counts.py
diff -qr "$base/results" results
if [ "${1:-}" != quick ];then wait "$prior";fi
echo 'All selected tests and table comparisons passed.'
