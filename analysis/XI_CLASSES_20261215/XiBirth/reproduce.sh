#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
if [[ $# -ne 1 ]]; then echo "Usage: bash reproduce.sh OUTPUT_DIR" >&2; exit 2; fi
OUT=$(realpath -m "$1")
cd "$(dirname "$0")"
case "$OUT/" in "$PWD/"*) echo 'Choose a new directory outside the package' >&2; exit 2;; esac
mkdir "$OUT"
mkdir "$OUT/exact"
python3 code/logger.py "$OUT/author.log" bash run_source.sh
python3 code/logger.py "$OUT/scan.log" bash scan.sh "$OUT/exact"
python3 code/logger.py "$OUT/test.log" python3 code/test.py "$OUT/exact"
diff -qr runs/exact "$OUT/exact"
echo "All exact results reproduced."
