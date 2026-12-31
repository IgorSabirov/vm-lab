#!/usr/bin/env bash
# Execute both sections in an empty scratch output directory outside analysis/.
set -euo pipefail
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
src=$(cd "$(dirname "$0")" && pwd)
mode=${1:-quick}
case "$mode" in quick|full) ;; *) echo 'Usage: bash run.sh [quick|full] [empty-directory]' >&2; exit 2;; esac
out=${2:-$(mktemp -d)}
mkdir -p "$out"; out=$(realpath "$out")
if [[ -n $(ls -A "$out") || "$out/" = "$(dirname "$src")/"* ]]; then
 echo "Use an empty output directory outside analysis/: $out" >&2; exit 1
fi
printf 'Replay in %s\n' "$out"
cd "$src/.."
sha256sum --quiet -c "$src/SHA256SUMS"
mkdir "$out/analysis"
r=R130_HYBRID_MEMORY_906_20261231
b=R131_HYBRID_CHANNEL_906_20261231
tar --exclude='*/build' --exclude='__pycache__' --exclude='*.so' --exclude='*.pyc' \
   -cf - "$r" "$b" R130_NATIVE_VACUUM_BEATS_906_20261230/Native_906/source/Hybrid_906.py \
   R131_LAYERS_906_20261230/Layers_906/echo/base | tar -C "$out/analysis" -xf -
cd "$out/analysis/$r"
python3 -B check.py
python3 -B journal.py test
bash "../$b/run.sh" - -
if [[ "$mode" = quick ]]; then echo 'Parent, compact tables and R131 network passed'; exit 0; fi
mkdir build
rm -f results/*.csv results/journal.json
bash JointWrites_906/rebuild.sh
bash feedback/run.sh "$PWD/JointWrites_906" "$PWD/build/control"
bash feedback/four/run.sh "$PWD/JointWrites_906" "$PWD/build/control/recovery.csv" "$PWD/build/control"
sh readout/run.sh "$PWD/JointWrites_906"
python3 -B journal.py
python3 -B validate_ledger.py
bash "../$b/transfer.sh"
g++ -O3 -std=c++17 -ffp-contract=off -fPIC -shared mechanics/dynamics.cpp -o mechanics/dynamics.so
pids=()
for rate in 1024 2048; do
 for sign in -1 1; do
  python3 -B mechanical.py "$sign" "$rate" 24 >"build/log_${sign}_${rate}" 2>&1 &
  pids+=("$!")
 done
done
bad=0; for id in "${pids[@]}"; do wait "$id" || bad=1; done
tail -n2 build/log_*
test "$bad" = 0
python3 -B wr.py
python3 -B wr_trace.py
python3 -B check.py "$src"
echo 'Full replay passed'
