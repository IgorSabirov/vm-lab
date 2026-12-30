#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 tables.py
if [[ "${1:-}" == tables ]]; then exit 0; fi
python3 bootstrap.py "${1:-../Druse_906}"
(
  cd g3
  bash replay.sh simulate
)
python3 tables.py
if [[ -f Druse_G3_906.html ]]; then
  cmp Druse_G3_906.html g3/Druse_G3_906.html
else
  cp g3/Druse_G3_906.html Druse_G3_906.html
fi
