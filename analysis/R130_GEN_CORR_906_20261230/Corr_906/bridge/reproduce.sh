#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp -R in *.py sources.json "$work/"
(
  cd "$work"
  python3 -B bridge_check.py
  python3 -B cumulant.py
  python3 -B quadratures.py
  python3 -B direct.py
  python3 -B verify.py
)
for t in *.csv; do cmp "$t" "$work/$t"; done
echo "bridge reproduction OK"
