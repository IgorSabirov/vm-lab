#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 check_manifest.py verify .
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cp -R . "$tmp/repeat"
cd "$tmp/repeat"
if [[ "${1:-}" == "--full" ]]; then
  rm -f out/* logs/* ports/data/* geometry/data/* binary/*.csv unequal/*.csv
  bash run_data.sh
else
  python3 src/link.py
  python3 src/ablate.py
fi
python3 src/check_old.py
python3 src/render.py
node src/ui_test.js
python3 check_manifest.py verify .
