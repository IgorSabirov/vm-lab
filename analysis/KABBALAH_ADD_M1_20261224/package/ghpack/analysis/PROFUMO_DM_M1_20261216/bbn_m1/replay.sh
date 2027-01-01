#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sha256sum -c plan.sha256 active.sha256
mkdir -p out
PYTHONPATH=inputs python3 -m unittest discover -s inputs/tests -v > out/tests.txt 2>&1
g++ -O3 -std=c++17 -shared -fPIC m1.cpp -o mechanical.so
g++ -O3 -std=c++17 -shared -fPIC network.cpp -o network_rhs.so
python3 m1.py > out/m1.log
python3 equal.py > out/equal.log
python3 wall.py native > out/native.log
python3 wall.py dense > out/dense.log
python3 geometry.py > out/geometry.log
python3 network.py > out/network.log
jobs=()
for label in base scaled speed_only constants less_heat; do
    python3 full.py "$label" > "out/full_${label}.log" &
    jobs+=("$!")
done
for job in "${jobs[@]}"; do wait "$job"; done
python3 verify.py | tee out/verification.txt
python3 plot.py
