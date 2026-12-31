#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
script=$(cd "$(dirname "$0")" && pwd)
R=$(realpath "${1:-$script/inputs/R130_HYBRID_MEMORY_906_20261231}")
cd "$(dirname "$0")"
base=$PWD
python3 -B check_manifest.py verify .
python3 -B verify.py
(cd "$R";sha256sum --quiet -c "$base/inputs.sha256")
w=$(mktemp -d)
trap 'rm -rf "$w"' EXIT
if [ "${2:-full}" = verify ]; then
 cp -R layer_map/results "$w/out"
 for s in execute verify_clock exception_field verify_cascade verify_loops channel; do python3 -B "layer_map/$s.py" "$R" "$w/out"; done
 diff -qr layer_map/results "$w/out"
 echo 'Schedule execution and routing passed.'
 exit 0
fi
bash layer_plans/replay.sh "$R"
bash layer_echo/replay.sh "$R"
for t in sparse binary; do python3 -B "layer_sparse/$t.py" "$R" "$w/sparse"; done
for file in layer_sparse/*.csv layer_sparse/*.json; do cmp "$file" "$w/sparse/${file##*/}"; done
O="$w/results"
for t in fibres encode_history witness journal extra_cold field omega channel; do
 python3 -B "layer_map/$t.py" "$R" "$O"
done
bash layer_map/solve.sh "$R" "$O"
bash layer_map/solve.sh "$R" "$O" extend
python3 -B layer_map/execute.py "$R" "$O"
g++ -O3 -march=native -std=c++17 -I "$R/JointWrites_906/allcol" layer_map/clock.cpp -o "$w/clock"
echo '638 1700 26772 26783 26892 28202' | "$w/clock" "$R/JointWrites_906/allcol/actual_paths.csv" > "$O/clock.csv"
for t in relax early meet tight switch cascade loop; do bash "layer_map/$t.sh" "$R" "$O"; done
for t in verify_clock exception_field verify_cascade verify_loops; do python3 -B "layer_map/$t.py" "$R" "$O"; done
diff -qr layer_map/results "$O"
echo 'All tables matched.'
