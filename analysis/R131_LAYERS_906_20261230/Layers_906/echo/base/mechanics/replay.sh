#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 analysis/METRONOME_INVERSE_DEFECT_20261209/moving_base/bh1_sequence/run.py
python3 first_winding.py
python3 check_timing.py
