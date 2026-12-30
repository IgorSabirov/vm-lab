#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -O3 -std=c++17 sweep.cpp -o "$tmp/sw"
"$tmp/sw" 13 96 "$tmp"
python3 -B analyze.py "$tmp"
python3 -B relay.py "$tmp"
python3 -B diamond.py "$tmp"
python3 -B anchors.py "$tmp"
if [[ "${1:-}" == "--write" ]]; then
  cp "$tmp/"*.csv data/
else
  for f in data/*.csv;do cmp "$f" "$tmp/$(basename "$f")";done
fi
