#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
out="${1:?new absolute output path}"
[[ $out = /* && ! -e $out ]]
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
unset FIELD_SNAPSHOT EDGE_SAMPLES
export PYTHONDONTWRITEBYTECODE=1
for pr in odd modes coherent identity rankcheck fieldcheck test; do
    echo "$pr"; date -u
    python3 -B "$pr.py" "$out" > "$out/$pr.log"
done
bash orig.sh "$out" > "$out/Taylor.log"
bash high.sh "$out" > "$out/high.log"
python3 -B analyse.py "$out" | tee "$out/analysis.log"
python3 -B validate.py "$out"
date -u
