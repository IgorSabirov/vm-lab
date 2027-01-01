#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B check_manifest.py verify .
python3 -B code/run.py "${1:?Supply a new absolute output path outside the package}"
for item in comparison.csv branches.csv times.csv identities.json dyer.stdout
do
    cmp "runs/02/$item" "$1/$item"
done
echo "Saved and fresh comparison tables agree."
