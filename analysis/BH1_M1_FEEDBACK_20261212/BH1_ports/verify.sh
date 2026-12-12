#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B check_manifest.py verify .
d=$(mktemp -d)
python3 -B enumerate_ports.py "$d/tables" > "$d/results.txt"
for f in tables/ports.csv tables/all.csv results.txt
do
  cmp "$d/$f" "$f"
done
cat "$d/results.txt"
