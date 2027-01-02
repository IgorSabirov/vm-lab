#!/usr/bin/env bash
# Build the original 130-file distribution in a clean destination outside the checkout.
set -euo pipefail
export LC_ALL=C.UTF-8 PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1
export THREADS=${THREADS:-3}
unset PYTHONOPTIMIZE BINARY
if [[ $# = 2 ]]; then set -- "$1" "$(realpath -e "$2")"; fi
base=$(cd "$(dirname "$0")" && pwd)
analysis=$(dirname "$base")
net="$analysis/R131_LAYERS_AUDIT_906_20261231"
mkdir -p "${1:?Usage: bash restore.sh EMPTY_DIRECTORY [verified-inputs]}"
dst=$(realpath -e "$1")
if [[ -n "$(ls -A "$dst")" || "$dst/" == "$analysis/"* ]]; then
    echo "Expected an empty directory outside analysis/" >&2
    exit 2
fi
root="$dst/LayersAudit_906"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp -R "$base/LayersAudit_906" "$root"
cp "$net/channel.py" "$root/layer_map/"
cp "$net/alignments.csv" "$root/layer_map/results/"
cd "$root"
O="$root/layer_map/results"
R="$root/inputs/R130_HYBRID_MEMORY_906_20261231"
echo "Checking versioned sources and compact tables"
python3 -B "$base/inventory.py" compact "$root"
if [[ $# = 1 ]]; then
    time bash "$base/restore_parent.sh" "$analysis" "$root/inputs"
else
    cp -R "$2" "$root/inputs"
fi
(cd "$R" && sha256sum --quiet -c "$root/inputs.sha256")
echo "All 11 inputs verified"
# Reconstruction from the released sources. Independent table families may run together.
function restore_plans {
    local src="$root/layer_plans"
    (cd "$R" && sha256sum --quiet -c "$src/inputs.sha256")
    g++ -O3 -std=c++17 -I "$R/feedback" "$src/graph.cpp" -o "$tmp/graph"
    (cd "$src"; python3 -B inputs.py "$R" | "$tmp/graph" >graph.csv; python3 -B verify.py "$R")
}
function restore_echo {
    local src="$root/layer_echo"
    (cd "$R" && sha256sum --quiet -c "$src/inputs.sha256")
    g++ -std=c++17 -O3 -I "$R/feedback" "$src/choices.cpp" -o "$tmp/choices"
    "$tmp/choices" "$R/JointWrites_906/synch/witness_pair.csv" > "$tmp/programs.csv" 2> "$tmp/ext.log"
    cmp "$src/ext.log" "$tmp/ext.log"
    for t in common expanded echo; do python3 -B "$src/$t.py" "$R" "$src" "$tmp/programs.csv"; done
}
function restore_maps {
    for t in fibres encode_history journal channel; do
        python3 -B "layer_map/$t.py" "$R" "$O"
    done
    cmp "$net/alignments.csv" "$O/alignments.csv"
}
function restore_schedules {
    bash layer_map/solve.sh "$R" "$O"
    python3 -B layer_map/execute.py "$R" "$O"
}
function restore_checks {
    restore_plans
    restore_echo
    python3 -B layer_sparse/sparse.py "$R" "$root/layer_sparse"
    python3 -B layer_sparse/binary.py "$R" "$root/layer_sparse"
}
echo "Computing controls, readouts, graph, pair and sparse tables"
pids=()
for task in restore_schedules restore_maps restore_checks; do
    (set -e; time "$task") &
    pids+=("$!")
done
bad=0
for p in "${pids[@]}"; do wait "$p" || bad=1; done
test "$bad" = 0
echo "Replaying clock and field certificates"
time bash layer_map/cascade.sh "$R" "$O"
for t in verify_clock exception_field verify_cascade verify_loops; do
    time python3 -B "layer_map/$t.py" "$R" "$O"
done
python3 -B "$base/inventory.py" complete "$root"
python3 -B check_manifest.py verify .
python3 -B verify.py
echo "All 130 files verified. Output $root"
