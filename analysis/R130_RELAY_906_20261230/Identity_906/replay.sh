#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 check_manifest.py verify .
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp -R . "$tmp/again"
cd "$tmp/again"
if [[ "${1:-}" == "--full" ]];then
 rm -f out/* logs/* phase/*.csv four/*.csv four/*.json mirror/*.csv
 bash run_data.sh
else
 g++ -std=c++17 -O3 -Wall src/search.cpp -o "$tmp/search"
 python3 src/blind.py "$tmp/search"
 python3 src/necessity.py >logs/necessity.txt
 python3 src/check.py >logs/check.txt
 (cd four; python3 certify.py >../logs/four.txt)
fi
python3 src/render.py
node src/test.js
python3 check_manifest.py verify .
