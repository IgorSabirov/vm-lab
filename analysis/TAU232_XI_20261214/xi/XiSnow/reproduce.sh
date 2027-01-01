#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1
sha256sum -c PLAN.sha256
sha256sum -c FOLLOWUP.sha256
sha256sum -c BOUND.sha256
tmpdir="$(mktemp -d)"
trap 'rm -rf -- "$tmpdir"' EXIT
for file in ring check_ring history m0 snow replay verify_shocks; do
    python3 "code/$file.py" "$tmpdir/output"
done
diff -qr runs/results "$tmpdir/output"
echo "Reproduction complete: $(find "$tmpdir/output" -type f | wc -l) byte-identical result files"
