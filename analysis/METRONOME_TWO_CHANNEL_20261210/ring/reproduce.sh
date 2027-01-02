#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
g++ -std=c++17 -O3 -fPIC -shared dynamics.cpp -o dynamics.so
python3 experiment.py
python3 checks.py
python3 signals.py
python3 basin.py
python3 threshold.py
python3 matched.py
python3 figure.py
