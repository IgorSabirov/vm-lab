#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 UCX_TLS=self
python3 -B - <<'PY' | xargs -P "${JOBS:-8}" -n4 python3 -B atoms.py
from design import *
lock()
for rate in (1024,2048):
 for seed in [90602,90603,90600,90601]:
  for p,s in it.product(range(4),(1,-1)):print(p,seed,s,rate)
PY
