#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 LC_ALL=C
unset PYTHONOPTIMIZE
base=$(cd "$(dirname "$0")/.." && pwd -P)
mode=${1:-check}
case "$mode" in check|full) ;; *) exit 2 ;; esac
out=$(realpath -m "$2")
mkdir -- "$out"
cd "$base"
cp reference/*.log "$out/"
python3 check.py >"$out/check.log"
python3 second/transfer906.py "$out" >"$out/polynomials.log"
cmp second/counts.csv "$out/counts.csv"
python3 second/verify_anchor.py >"$out/anchors.log"
python3 second/verify.py >"$out/verify.txt"
python3 second/isolate.py >"$out/isolate.txt"
python3 second/bijection.py . >"$out/bijection.txt"
python3 second/size.py >"$out/size.txt"
if [[ $mode == full ]]; then
    for p in second boundary minus_ring find_u14; do
        echo "Recomputing $p"
        g++ -O3 -std=c++17 -pthread "$p.cc" -o "$out/$p"
        if [[ $p == second ]]; then "$out/$p" 3 >"$out/$p.log"
        else "$out/$p" >"$out/$p.log"; fi
    done
    g++ -O3 -std=c++17 second/check_four.cpp -o "$out/check_four"
    "$out/check_four" >"$out/four.txt"
    python3 second/blocks.py >"$out/blocks.log"
    python3 second/count.py >"$out/local_count.log"
    PYTHONPATH="$base" python3 second/check_s.py >"$out/S.log"
    python3 second/bridge.py >"$out/bridge.log"
    python3 second/windows.py >"$out/windows.log"
fi
python3 compare.py "$out"
echo "Second increment $mode passed."
