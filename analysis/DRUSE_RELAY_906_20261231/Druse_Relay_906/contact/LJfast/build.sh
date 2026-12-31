#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -O3 -std=c++17 -march=native -ffp-contract=off -fno-math-errno -shared -fPIC md.cpp -o lj_core.so
