#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 repeat.py
python3 simulate.py
python3 onset.py
python3 pulse.py
python3 prolonged.py
python3 summary.py
python3 verify.py
