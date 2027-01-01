#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-3} MKL_NUM_THREADS=1
dst="$1"
mkdir -p "$dst"
g++ -O3 -march=native -std=c++17 -fopenmp -fPIC -shared inputs/Q7_Tick/src/step.cpp -o "$dst/step.so"
g++ -O3 -march=native -std=c++17 -fopenmp -fPIC -shared inputs/code/high.cpp -o "$dst/high.so"
for r in 11 13 15;do
  for sign in + -; do
     echo "TAYLOR $r $sign";date -u
     python3 -B inputs/code/flow.py inputs/Q7_Tick "$dst/step.so" "$dst" "$r" "${sign}.25" 24 "t$sign"
  done
done
