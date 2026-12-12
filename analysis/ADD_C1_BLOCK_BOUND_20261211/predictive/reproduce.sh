#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if [[ -f SHA256SUMS.json ]]; then python3 check_manifest.py verify .; fi
dest=$(realpath -m "${1:?choose a new path outside this package}")
[[ ! -e "$dest" && "$dest/" != "$PWD/"* ]] || exit 2
mkdir -p "$dest"
for i in board lower_g rate independent test explore fibers precision readout midpoint jets taylor cubic small; do
   echo "running $i"
   python3 "code/$i.py" "$dest"
done
python3 code/compare.py "$dest"
