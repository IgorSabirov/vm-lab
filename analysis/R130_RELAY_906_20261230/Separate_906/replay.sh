#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
if [[ -f SHA256SUMS.json ]];then python3 check_manifest.py verify .;fi
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
python3 src/event.py "$d"
python3 src/pulse.py "$d"
python3 src/cross.py "$d"
python3 src/long.py "$d"
if [[ "${1:-}" == '--full' ]];then
  python3 src/contact.py "$d" &
  p=$!
  python3 src/instruments.py "$d" &
  q=$!
  bash m1/replay.sh
  wait "$p"
  wait "$q"
else
  cp out/{mechanical,avg,contrasts,q7,joint}.csv "$d/"
fi
python3 src/audit.py "$d"
