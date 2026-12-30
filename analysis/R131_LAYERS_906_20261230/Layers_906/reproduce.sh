#!/bin/sh
set -eu
cd "$(dirname "$0")"
root=$PWD
work=$(mktemp -d)
echo "$work"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PROBE_JOBS=${PROBE_JOBS:-2} GATE_WORKERS=${GATE_WORKERS:-2} MATCH_WORKERS=${MATCH_WORKERS:-2} CUTOFF_JOBS=${CUTOFF_JOBS:-2}
cp -r echo ./*.py "$work/"
cd "$work"
mkdir results
cd echo/base
rm -f inputs.dat profile.so probe.so probe.cpp
python3 ../../check_manifest.py verify ..
sh build.sh
python3 ../../instrument.py
(python3 ../../mix.py && python3 ../../mix_window.py) >../../mix.log &
a=$!
python3 ../../gate.py >../../gate.log &
b=$!
python3 ../../match.py >../../match.log &
c=$!
(python3 ../../probe.py && python3 ../../cutoff.py) >../../probe.log &
d=$!
wait "$a";wait "$b";wait "$c";wait "$d"
echo 'Core runs complete'
python3 ../../extend.py
python3 ../../window_norm.py
python3 ../../audit.py
python3 ../../distances.py
diff -rq "$root/results" ../../results
echo 'All numerical outputs match.'
