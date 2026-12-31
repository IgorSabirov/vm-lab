#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
root=$(cd "$(dirname "$0")" && pwd)
base="$root/../R131_LAYERS_906_20261230/Layers_906/echo/base"
src="$root/../R130_HYBRID_MEMORY_906_20261231/build"
out="$root/build/conditional"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
(cd "$base"; awk '{print $2}' "$root/in/base.sha256" | xargs cp --parents -t "$tmp")
cd "$tmp"
sha256sum --quiet -c "$root/in/base.sha256"
bash build.sh
PYTHONPATH="$tmp" python3 "$root/transfer.py" "$src" "$out"
python3 "$root/check_transfer.py" conditional
PYTHONPATH="$tmp" python3 "$root/transfer.py" "$src" "${out}_split" split_cuts
python3 "$root/check_transfer.py" conditional_split
python3 "$root/compare_masks.py"
