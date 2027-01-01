#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
python3 check_manifest.py verify .
temp=$(mktemp -d)
trap 'rm -rf "$temp"' EXIT
sh profumo/reproduce.sh "$temp/replayed"
python3 verify.py "$temp/replayed" "$temp/summary.json"
(cd bbn_m1 && sha256sum --quiet -c SHA256SUMS && python3 verify.py)
