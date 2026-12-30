#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 UCX_TLS=self PYTHONDONTWRITEBYTECODE=1
for h in PLAN COLD LINEAR FORECAST SCALE; do sha256sum -c "$h.sha256"; done
python3 -B probe.py
python3 -B ordered.py
python3 -B independent/audit.py
python3 -B cold.py
python3 -B linear.py
python3 -B validation.py predict
python3 -B validation.py run
python3 -B validation.py compare
python3 -B scale.py
python3 -B summarize.py
python3 -B render.py
