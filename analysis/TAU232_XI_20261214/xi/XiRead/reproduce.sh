#!/usr/bin/env bash
set -euo pipefail
export PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
base="$(cd "$(dirname "$0")" && pwd)"
if [[ $# -eq 1 ]]; then
    mkdir -- "$1"
    output="$(cd "$1" && pwd)"
elif [[ $# -eq 0 ]]; then
    output="$(mktemp -d)"
    trap 'rm -rf -- "$output"' EXIT
else
    echo 'Usage: bash reproduce.sh [new-directory]' >&2
    exit 2
fi
for name in observability history unknown proofcheck compare_results;do
    python3 "$base/code/$name.py" "$output"
done
(cd "$output" && sha256sum -c "$base/EXPECTED.sha256")
