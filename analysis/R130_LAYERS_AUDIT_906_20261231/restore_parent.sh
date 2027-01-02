#!/usr/bin/env bash
# Produce the eleven R130/R131 audit inputs from the two compact parent directories.
# No downloads, no use of existing build outputs. Run in an empty destination.
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
if [[ $# != 2 ]]; then
  echo "Usage: bash restore_parent.sh path/to/analysis empty-output/inputs" >&2
  exit 2
fi
src=$(realpath -e "$1")
mkdir -p "$2"
out=$(realpath -e "$2")
if [[ ! -d "$out" || -n $(ls -A "$out") ]]; then
  echo "Use an empty output directory: $out" >&2
  exit 2
fi
r=R130_HYBRID_MEMORY_906_20261231
b=R131_HYBRID_CHANNEL_906_20261231
j=JointWrites_906
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
# Reuse eight small, versioned parent inputs.
(
  cd "$src"
  cp --parents "$r/$j/inputs/G3.csv" "$r/$j/tests/lineage.py" \
    "$r/$j/allcol/full.cpp" "$r/$j/allcol/path.cpp" \
    "$r/readout/law.py" "$r/feedback/feedback.cpp" \
    "$b/results/conditional/conditional.csv" "$b/results/conditional/pass.csv" "$out"
)
mkdir -p "$out/$r/$j/synch" "$out/$r/build/control"
mkdir -p "$tmp/inputs" "$tmp/allcol"
cp "$out/$r/$j/inputs/G3.csv" "$tmp/inputs/G3.csv"
cd "$tmp"
# First altered I at fixed E, followed by the minimum edit graph.
g++ -O3 -march=native -std=c++17 -fopenmp "$out/$r/$j/allcol/full.cpp" -o full
./full > totals.csv
g++ -O3 -march=native -std=c++17 -fopenmp "$out/$r/$j/allcol/path.cpp" -o path
./path
cp allcol/actual_paths.csv "$out/$r/$j/allcol/"
# Paired edits followed by control. Use the same flags as the parent scripts.
g++ -O3 -std=c++17 -Wall "$src/$r/$j/synch/pair.cpp" -o pair
cp inputs/G3.csv G3.csv
./pair > pair.csv
cp witness_pair.csv "$out/$r/$j/synch/"
g++ -O3 -std=c++17 -Wall "$out/$r/feedback/feedback.cpp" -o recover
./recover witness_pair.csv G3.csv > "$out/$r/build/control/recovery.csv"
test "$(find "$out" -type f | wc -l)" -eq 11
echo "Parent inputs rebuilt in $out"
