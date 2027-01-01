#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
sha256sum -c PLAN.sha256
echo '35d6ddf0c48d5ff6607f6998fe3fb096b5b15078b1f7c18f48ea77709d1271a7  inputs/A3.csv' | sha256sum -c -
if [[ ! -f inputs/XiSeed.zip ]]; then
  echo 'Using the frozen A3.csv input. The optional historical XiSeed run was skipped.'
  exit 0
fi
echo 'c4a0ebdb0e0a83fb23d315333955573fda28029be208dad681c6f1967727f8f3  inputs/XiSeed.zip' | sha256sum -c -
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
python3 -m zipfile -e inputs/XiSeed.zip "$work"
(cd "$work/XiSeed"; python3 check_manifest.py verify .; bash reproduce.sh)
