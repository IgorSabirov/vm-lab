#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
D=${1:?absolute new output directory}
test "${D:0:1}" = /
mkdir "$D"
cp -r input "$D/"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
(cd "$D/input/information"; python3 check.py > "$D/author_info.log")
(cd "$D/input/quantum"; python3 clocks.py > "$D/author_quantum.log")
python3 experiment.py "$D"
python3 reverse.py "$D"
