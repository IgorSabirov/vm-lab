#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
python3 -B trajectories.py "$tmp/raw"
python3 -B cumulants.py "$tmp/raw" "$tmp/out"
python3 -B mechanism.py "$tmp/out"
diff -rq results "$tmp/out"
echo 'ring OK'
