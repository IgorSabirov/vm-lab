#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
if [ "${1:-}" = --spectra ]; then
    for k in 220 360 1050 1350; do python spectrum.py 64 32 "$k" 1 .25 2.3133333333333335; done
    python spectrum.py 64 8 220 1 .25 2.3133333333333335
    python spectrum.py 80 32 220 1 .25 2.3133333333333335
fi
g++ -O3 -std=c++17 pump.cpp -o pump
python run.py
python analyze.py
python verify.py
python lossless.py
python original.py
python figure.py
