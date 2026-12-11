#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
g++ -O3 -std=c++17 md.cpp -o md
python series.py
python exact.py
python reduce.py
python figure.py
