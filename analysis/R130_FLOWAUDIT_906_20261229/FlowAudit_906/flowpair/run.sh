#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
python3 -B search.py "$work/other.csv" >"$work/log"
rm "$work/log"
python3 -B paired.py "$work"
diff -qr data "$work"
