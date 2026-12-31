#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d)
echo "Scratch: $work"
g++ -O3 -std=c++17 -fPIC -shared -ffp-contract=off md.cpp -o lj_core.so
python geometry_test.py
python relay.py
python release.py "$work/md"
python stability.py "$work/md"
python audit_shells.py "$work/md"
if command -v node &>/dev/null && command -v unzip &>/dev/null; then node force_v8.js; fi
python force.py
if [[ -d final ]]; then
  if [[ "${1:-}" == "--growth" ]]; then
    python regrow.py "$work/growth" .004
    python regrow.py "$work/growth" .002 1p110
    python regrow.py "$work/growth" .001 1p110
    for R in 3.70 4.80 5.90 7.00 8.10; do python patch_run.py --radius "$R" .004; done
    python patch_run.py --radius 4.80 .002 .001
    python patch_run.py --radius 8.10 .002 .001
    python g5.py "$work/growth"
    python chronology.py "$work/growth"
  else
    python g5.py
    python chronology.py
  fi
fi
python patch_eval.py
python patch_certificate.py
python double.py
python diagnosis.py
if [[ "${1:-}" == "--growth" ]]; then python release5.py --regenerate; else python release5.py; fi
python phase.py
python matched.py
python verify_routes.py
python plate.py
python check.py
