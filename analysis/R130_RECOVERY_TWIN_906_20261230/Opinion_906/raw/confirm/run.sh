#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -O3 -std=c++17 -fopenmp all.cpp -o all
OMP_NUM_THREADS=${OMP_NUM_THREADS:-3} ./all
rm -f all
g++ -O3 -std=c++17 -fopenmp cycles.cpp -o cycles
OMP_NUM_THREADS=${OMP_NUM_THREADS:-3} ./cycles
rm -f cycles
