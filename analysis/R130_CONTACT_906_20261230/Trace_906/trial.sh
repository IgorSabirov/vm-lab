#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 UCX_TLS=self
sha256sum -c FIXED.sha256
{ echo 90602; seq 90731 90746; } | xargs -P "${JOBS:-6}" -n1 python3 -B intervene.py
