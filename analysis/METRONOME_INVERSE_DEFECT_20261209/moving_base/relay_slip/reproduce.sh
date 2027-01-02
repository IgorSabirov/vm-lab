#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
# The supplied data/captured.npz is the synchronized 1000-slider preparation.
# python full.py independently regenerates that initial state.
python threshold.py phases --n 96 --workers 7
python refine.py
python validate.py scan
python validate.py full
python waveform.py
python tick_map.py
python plot.py
