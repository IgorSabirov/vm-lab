#!/bin/sh
set -eu
cd "$(dirname "$0")"
root=$PWD
work=$(mktemp -d)
echo "$work"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export FIT_JOBS=${FIT_JOBS:-2} PREP_WORKERS=${PREP_WORKERS:-2} ECHO_WORKERS=${ECHO_WORKERS:-2} FSCAN_WORKERS=${FSCAN_WORKERS:-3} BBN_WORKERS=${BBN_WORKERS:-3}
cp -r base ./*.py "$work/"
cd "$work"
mkdir results
cd base
rm -f inputs.dat profile.so
python3 check_manifest.py verify .
sh build.sh
python3 ../prep.py >../preparation.log &
a=$!
python3 ../echo.py >../echo.log &
b=$!
python3 ../fscan.py >../fscan.log &
c=$!
python3 ../fit.py >../fit.log &
d=$!
python3 ../witness.py
wait "$a"; wait "$b"
python3 ../bridge.py
python3 ../aperture.py
wait "$c"; wait "$d"
diff -rq "$root/results" ../results
printf '%s\n' 'All numerical outputs match.'
