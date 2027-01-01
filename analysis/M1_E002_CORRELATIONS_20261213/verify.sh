#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sha256sum -c SHA256SUMS
bash M1_pair/reproduce.sh --check
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
cp -r E002_bridge "$scratch/"
(
    cd "$scratch/E002_bridge"
    sha256sum -c SHA256SUMS
    mv results expected
    python3 -B check.py
    diff -qr results expected
)
echo 'M1 and E002 checks passed'
