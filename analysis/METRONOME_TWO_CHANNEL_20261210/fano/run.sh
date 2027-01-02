#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
mkdir -p data
for stem in engine/dynamics lift validate; do
  g++ -O3 -fPIC -shared -std=c++17 "$stem.cpp" -o "$stem.so"
done
python search.py > data/search.log
python detail.py
python bare.py
python sensitivity.py
python fit_free.py
python figure.py
