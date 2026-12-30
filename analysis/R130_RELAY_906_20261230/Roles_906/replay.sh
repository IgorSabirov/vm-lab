#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 check_manifest.py verify .
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp -R . "$tmp/again"
cd "$tmp/again"
rm -f out/* logs/{geometry,plain,observe,family}.txt
if [[ "${1:-}" == "--full" ]];then
 rm -f logs/*.txt
 bash run_data.sh
else
 python3 geometry/geometry.py >logs/geometry.txt
 python3 src/family.py >logs/family.txt
 python3 src/observe.py >logs/observe.txt
 python3 src/plain.py >logs/plain.txt
fi
python3 src/render.py
node src/test.js
python3 check_manifest.py verify .
