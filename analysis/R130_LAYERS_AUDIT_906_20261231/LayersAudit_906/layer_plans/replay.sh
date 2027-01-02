#!/usr/bin/env bash
# Usage: bash replay.sh /path/to/analysis/R130_HYBRID_MEMORY_906_20261231
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
R=$(realpath "${1:?Reconstructed R130 directory is required}")
cd "$(dirname "$0")"
base=$PWD
w=$(mktemp -d)
trap 'rm -rf "$w"' EXIT
(cd "$R" && sha256sum --quiet -c "$base/inputs.sha256")
g++ -std=c++17 -O3 -I "$R/feedback" graph.cpp -o "$w/graph"
cd "$w"
python3 -B "$base/inputs.py" "$R" | ./graph > graph.csv
python3 -B "$base/verify.py" "$R"
for t in graph.csv plays.csv stats.json; do cmp "$t" "$base/$t"; done
echo 'All graph and replay tables match'
