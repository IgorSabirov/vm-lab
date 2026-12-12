#!/bin/sh
set -eu
base=$(CDPATH="" cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=5 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B "$base/code/repeat.py" "$1"
