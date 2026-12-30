#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 check_manifest.py verify .
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp -R . "$tmp/check"
cd "$tmp/check"
rm -f out/* logs/* contrast/*.csv change/*.csv transfer/{three,forward,reverse}.csv
bash run_data.sh
python3 src/render.py
node src/test.js
python3 check_manifest.py verify .
