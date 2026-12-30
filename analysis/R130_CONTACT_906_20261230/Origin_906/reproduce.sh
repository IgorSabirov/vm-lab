#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 UCX_TLS=self
export PYTHONDONTWRITEBYTECODE=1
(cd free && sha256sum -c PLAN.sha256)
(cd traces && sha256sum -c FIXED.sha256)
if [[ ${1:-} == --free ]]; then
  for n in 512 1024 2048; do python3 -B free/bilateral.py "$n"; done
  python3 -B contact/audit.py
  python3 -B free/rings.py
  python3 -B free/summarize.py
  exit 0
fi
(cd history && sha256sum -c --quiet inputs.sha256 && sha256sum -c TRANSFER.sha256)
if [[ ${1:-} == --cached ]]; then
  bash persistence/reproduce.sh --cached
  python3 -B legacy_control/score.py
else
  for n in 512 1024 2048; do python3 -B free/bilateral.py "$n"; done
  python3 -B contact/audit.py
  python3 -B history/direct.py
  python3 -B history/longest.py
  python3 -B history/transfer.py
  python3 -B history/selected.py
  bash legacy_control/reproduce.sh
  bash persistence/reproduce.sh
fi
python3 -B free/rings.py
python3 -B free/summarize.py
python3 -B history/twins.py
python3 -B verify.py
