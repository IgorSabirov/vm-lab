#!/bin/sh
set -eu
src=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
dst=${1:?Provide a new directory}
mkdir -- "$dst"
cp -R "$src/code" "$src/inputs" "$dst/"
cd "$dst"
mkdir runs results
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 code/run.py runs/main
python3 code/refine.py runs/main
python3 code/last.py runs/main
python3 code/cross.py runs/check
python3 code/blind.py runs/holdout
python3 code/pretick.py runs/holdout runs/pretick
python3 code/analyze.py runs/main results >results/timegrid.log
python3 code/sensitivity.py runs/main results
python3 code/rank.py results
python3 code/plot.py .
python3 "$src/code/verify.py" .
