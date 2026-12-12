#!/bin/sh
set -eu
src=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
dst=${1:?Specify a new directory}
mkdir "$dst"
cp -R "$src"/original "$src"/*.py "$src"/*.cpp "$src"/M1_64_PREDICTION.md "$src"/freeze.sha256 "$dst"/
cd "$dst"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum -c freeze.sha256
mkdir results
python3 field.py waves
python3 build.py
python3 series.py
python3 noise.py >noise.log &
task=$!
for taskname in cross floquet gain periodic relax kernel; do
 python3 "$taskname.py" > "$taskname.log"
done
wait "$task"
python3 noise_check.py >noise_check.log
python3 "$src"/verify64.py .
python3 "$src"/plot64.py .
