#!/bin/bash
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
dst=$(mktemp -d)
trap 'rm -rf "$dst"' EXIT
python3 -B formal.py "$dst"
python3 -B run.py "$dst" >"$dst/check.log"
for f in formal.json *.csv check.log; do cmp "$f" "$dst/$f"; done
echo "local OK"
