#!/usr/bin/env bash
set -euo pipefail
R=$(realpath "${1:?Reconstructed directory R130_HYBRID_MEMORY_906_20261231 required}")
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
(cd "$R" && sha256sum --quiet -c "$OLDPWD/inputs.sha256")
g++ -std=c++17 -O3 -I "$R/feedback" choices.cpp -o "$tmp/choices"
"$tmp/choices" "$R/JointWrites_906/synch/witness_pair.csv" > "$tmp/programs.csv" 2>"$tmp/ext.log"
cmp ext.log "$tmp/ext.log"
python3 -B common.py "$R" "$tmp" "$tmp/programs.csv"
python3 -B expanded.py "$R" "$tmp" "$tmp/programs.csv"
python3 -B echo.py "$R" "$tmp"
for f in *.csv; do cmp "$f" "$tmp/$f"; done
echo "All echo tables matched."
