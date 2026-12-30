#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
python3 -B run.py "$dir"
python3 -B check.py "$dir"
cmp joint.csv "$dir/joint.csv"
python3 -B all36.py "$dir"
python3 -B fine.py "$dir"
python3 -B audit.py "$dir"
cat "$dir"/accuracy.csv
