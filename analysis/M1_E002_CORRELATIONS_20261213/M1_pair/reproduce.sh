#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sha256sum -c prediction.sha256
sha256sum -c holdout.sha256
if [[ -f SHA256SUMS.json ]]; then python3 -B check_manifest.py verify .; fi
tmp=$(mktemp -d); echo "$tmp"
export TICKLIB="$tmp/tick.so"
g++ -O3 -ffp-contract=off -shared -fPIC code/tick.cpp -o "$TICKLIB"
if [[ ${1:-} == --check ]]; then
    mkdir "$tmp/data"
    cp results/*.npz "$tmp/data/"
    python3 code/analysis.py "$tmp/data"
    for file in "$tmp"/data/*.csv; do cmp "$file" "results/$(basename "$file")"; done
    python3 code/validate.py results
    exit
fi
python3 code/sim.py "$tmp/data" 250 125 62.5 31.25 15.625
python3 code/holdout.py "$tmp/data" run
if [[ ${1:-} == --primary ]]; then
    for f in "$tmp"/data/*; do cmp "$f" "results/$(basename "$f")"; done
    echo 'RK4 and holdout replay verified'
    exit
fi
python3 code/independent.py "$tmp/data" 62.5
python3 code/independent.py "$tmp/data" 15.625
python3 code/direct.py "$tmp/data"
python3 code/analysis.py "$tmp/data"
python3 code/validate.py "$tmp/data"
diff -qr results "$tmp/data"
echo 'All results reproduced'
