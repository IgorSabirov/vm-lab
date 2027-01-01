#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-3} MKL_NUM_THREADS=1
dst="$1"
date -u
python3 -B inputs/code/high.py inputs/Q7_Tick "$dst/high.so" "$dst" 13/2 21/2 23/2 25/2
date -u
