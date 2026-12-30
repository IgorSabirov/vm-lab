#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
python3 -B pauli.py "$d"
python3 -B transfer.py "$d"
diff -rq results "$d"
