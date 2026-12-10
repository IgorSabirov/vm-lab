#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
export MPLBACKEND=Agg
python point_defect.py
python check_full_space.py
python plot_comparison.py
python read_ring_spectra.py
python check_scattering.py
