#!/bin/sh
set -eu
cd "$(dirname "$0")"
root=$PWD
work=$(mktemp -d)
echo "$work"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cp -r ./*.py ./*.sh profile.cpp data mechanics obs PR_rates "$work"
cd "$work"
mkdir out
sh clocks.sh > clocks.log &
c=$!
sh build.sh
python3 escape.py
python3 full_ring.py
python3 color.py --states
python3 color24.py
wait "$c"
python3 grid.py
python3 observe.py
python3 scales.py
python3 independent.py
python3 analysis.py
diff -rq "$root/out" out
echo 'All output files match'
