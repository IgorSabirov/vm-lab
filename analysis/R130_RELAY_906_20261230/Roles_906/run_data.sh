#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
mkdir -p out logs
(cd both; bash replay.sh) >logs/both.txt & p1=$!
(cd rotating; python3 check.py; python3 sym.py) >logs/rotating.txt & p2=$!
(cd mirror; python3 certify.py; python3 native.py) >logs/mirror.txt
python3 geometry/geometry.py >logs/geometry.txt
python3 src/family.py >logs/family.txt
python3 src/observe.py >logs/observe.txt
python3 src/plain.py >logs/plain.txt
wait "$p1";wait "$p2"
