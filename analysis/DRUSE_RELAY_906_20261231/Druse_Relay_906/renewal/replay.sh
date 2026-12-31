#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
case "${1:-full}" in
  full) python3 layers.py; python3 measure.py ;;
  extract) python3 layers.py; python3 measure.py "$2" ;;
  tables) ;;
  *) exit 2 ;;
esac
python3 network.py
python3 summary.py
python3 depth.py
python3 phase.py
python3 support.py
python3 endpoints.py
python3 intact.py
python3 certificate.py
python3 overlap.py
python3 threshold.py
python3 overview.py
python3 compare.py
python3 verify.py
