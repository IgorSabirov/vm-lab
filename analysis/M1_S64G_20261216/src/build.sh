#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp -mprefer-vector-width=512 -fPIC -shared solver.cpp grav.cpp -l:libfftw3.so.3 -o step.tmp.so
mv step.tmp.so step.so
g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp -mprefer-vector-width=512 -fPIC -shared check.cpp grav.cpp -l:libfftw3.so.3 -o check.so
