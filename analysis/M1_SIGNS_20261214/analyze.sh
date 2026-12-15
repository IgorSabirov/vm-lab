#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
mkdir -p results log
for name in provided_run core analytic reduce symmetry refine verify_more; do
    python3 "$name.py" >"log/$name.log"
done
python3 visualize.py

