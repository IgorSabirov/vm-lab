#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=ACTIVE NT=8
sh src/build.sh
python3 src/check.py
python3 src/run.py zero --ms 1.25 --sub 6.25 --g 0 > data/zero.log
python3 src/run.py physical --ms 1.25 --sub 6.25 --cut 5 > data/physical.log
python3 src/run.py coarse --ms 2 --sub 10 --cut 4 > data/coarse.log
python3 src/run.py static --ms 2 --sub 10 > data/static.log
python3 src/run.py off --cut -1 --ms 2 --sub 10 > data/off.log
OMP_WAIT_POLICY=PASSIVE NT=3 python3 src/freecheck.py > data/unprojected.log
python3 src/analyze.py
python3 src/plot.py
python3 src/verify.py
