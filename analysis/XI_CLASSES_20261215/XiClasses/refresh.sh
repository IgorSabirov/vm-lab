#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-6}
export PYTHONDONTWRITEBYTECODE=1
dir="$1"
mkdir -p "$dir"
w=$(mktemp -d)
trap 'rm -rf -- "$w"' EXIT
sha256sum -c initial.sha256
sha256sum -c THEORY.sha256
bash run_parent.sh
python3 code/original.py
bash build.sh "$w/xi"
"$w/xi" "$dir" all 8
"$w/xi" "$dir" fixed 12
bash extended.sh "$dir"
python3 code/verify.py "$dir"
