#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -B check_manifest.py verify .
bash ring/reproduce.sh
bash classic/reproduce.sh
bash bridge/reproduce.sh
bash operator/reproduce.sh "$tmp/op"
bash full/reproduce.sh
bash local/reproduce.sh
python3 -B verify.py
python3 -B check_manifest.py verify .
