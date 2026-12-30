#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sha256sum --quiet --check sources.sha256
mkdir -p tables
python3 code/audit.py
python3 code/history.py
sha256sum --quiet --check numbers.sha256
