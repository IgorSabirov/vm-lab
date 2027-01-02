#!/usr/bin/env bash
# Build in isolation. Only install a CSV verified against the frozen manifest.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
pkg="$PWD/Zero906"
cp -R "$pkg" "$work/Zero906"
cd "$work/Zero906"
rm -f results/words.csv results/summary.json
echo "Rebuilding from source in a fresh copy"
bash run.sh record
python3 -B check_manifest.py verify .
cmp results/summary.json "$pkg/results/summary.json"
cp -R src build.sh "$work/"
(
  cd "$work"
  bash build.sh
  PYTHONPATH="$work/src" python3 -B "$pkg/../check_events.py"
)
sha256sum results/words.csv results/summary.json
if [ -e "$pkg/results/words.csv" ]; then
  cmp results/words.csv "$pkg/results/words.csv"
else
  cp results/words.csv "$pkg/results/words.csv"
fi
cd "$pkg"
python3 -B check_manifest.py verify .
