#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 check_manifest.py verify .
dest=$(realpath -m "${1:?new output directory required}")
[[ ! -e "$dest" && "$dest/" != "$PWD/"* ]] || exit 2
for i in history experiment independent planes plot; do
  python3 -B "code/$i.py" "$dest"
done
diff -qr results "$dest"
echo 'Verified all results'
