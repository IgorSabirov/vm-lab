#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
OPENBLAS_NUM_THREADS=1 python3 -B seventh.py "$d"
diff -rq results "$d"
