#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 check_manifest.py verify .
dest=$(realpath -m "${1:?expected new target folder}")
[[ ! -e "$dest" && "$dest/" != "$PWD/"* ]] || exit 2
for test in run selection validate event; do
  python3 -B "code/$test.py" "$dest"
done
if command -v node >/dev/null; then node code/check_event.js "$dest"; fi
diff -qr results "$dest"
echo 'Exact replay OK.'
