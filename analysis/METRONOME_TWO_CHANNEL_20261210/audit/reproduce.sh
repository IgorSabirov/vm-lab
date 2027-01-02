#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
g++ -std=c++17 -O3 -shared -fPIC ring/dynamics.cpp -o ring/dynamics.so
export PYTHONPATH="$PWD/ring:$PWD/quantum"
python ring/checks.py
python analysis/precision_orbits.py
python analysis/near_boundary.py
python analysis/precision_bounds.py
python analysis/rotation_example.py
python analysis/geometry_test.py
python analysis/cart_modes.py
python analysis/quantum_arrival.py
python quantum/audit.py
python quantum/continuous.py
python quantum/assistance.py
python quantum/intervention.py
python spin/compare.py
python spin/frames.py
python analysis/verify.py
