#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
python3 -B proof.py "$d"
python3 -B forecasts.py "$d"
diff -qr out "$d"
