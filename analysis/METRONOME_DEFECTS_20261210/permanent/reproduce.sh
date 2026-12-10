#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
for source in full cluster; do
    g++ -O3 -std=c++17 -fPIC -shared "$source.cpp" -o "$source.so"
done
python3 cluster_runs.py
for seed in 5000 5001 5002; do
    for delta in 0 -.01 .01; do
        python3 random_runs.py "$seed" "$delta" --duration 24000 --step .025
    done
done
for delta in 0 -.01 .01; do
    python3 random_runs.py 5000 "$delta" --duration 24000 --step .0125
done
python3 analyze.py
