#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
t=$(mktemp -d)
trap 'rm -rf -- "$t"' EXIT
mkdir -p "$t/new"
python3 code/tests.py ../XiSnow "$t/new"
for name in check basins interval;do
    python3 "code/$name.py" "$t/new"
done
diff -qr runs/primary "$t/new"
echo "PASS $PWD ($(find "$t/new" -type f | wc -l) files)"
