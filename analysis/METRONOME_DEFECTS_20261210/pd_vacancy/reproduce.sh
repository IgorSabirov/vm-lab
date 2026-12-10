#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python3 spectrum.py
g++ -std=c++17 -O3 -shared -fPIC active.cpp -o active.so
python3 test_active.py
python3 measure_active.py
python3 figure.py
