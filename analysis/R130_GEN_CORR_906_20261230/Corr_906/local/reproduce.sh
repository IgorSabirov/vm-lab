#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
python3 -B moments.py "$d" 6
for s in ladder signature invariant numeric decoder;do python3 -B "$s.py" "$d"; done
python3 -B compare.py "$d"
