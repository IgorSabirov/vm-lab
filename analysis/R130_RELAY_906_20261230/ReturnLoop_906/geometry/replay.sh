#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -B verify.py "$tmp"
cmp "$tmp/branches.csv" data/branches.csv
python3 -B support.py "$tmp/cells.csv" data/cells.csv
python3 -B mirror.py
