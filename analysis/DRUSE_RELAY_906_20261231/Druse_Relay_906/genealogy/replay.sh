#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export LINEAGE_TMP="$(mktemp -d)"
trap 'rm -rf -- "$LINEAGE_TMP"' EXIT
sha256sum -c inputs.sha256
mkdir -p out
python3 dense.py
python3 inspect_graph.py
python3 sensitivity.py
python3 drift.py
python3 relay.py
python3 sweep.py
python3 aperture.py
python3 finite.py
python3 audit_events.py
python3 parallel.py
python3 layer.py
python3 cohort.py
python3 verify.py
