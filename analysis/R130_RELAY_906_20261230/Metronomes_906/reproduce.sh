#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
if [[ -f SHA256SUMS.json ]];then python3 -B check_manifest.py verify .;fi
tmp=$(mktemp -d);trap 'rm -rf -- "$tmp"' EXIT
mkdir "$tmp/new" "$tmp/ft"
function dynamics_tests {
 python3 -B code/contrast.py "$tmp/new"
 cmp results/main_blocks.csv "$tmp/new/main_blocks.csv"
 cmp results/comparison.csv "$tmp/new/comparison.csv"
}
function event_tests {
 python3 -B code/wide.py "$tmp/new"
 python3 -B code/port.py "$tmp/new"
 python3 -B kinematic/verify.py > "$tmp/check.csv"
 python3 -B kinematic/capture.py > "$tmp/capture.csv"
 for f in check capture;do cmp kinematic/"$f".csv "$tmp/$f.csv";done
 python3 -B hidden/channels.py "$tmp/hidden"
 for f in local profile;do cmp hidden/"$f".csv "$tmp/hidden/$f.csv";done
}
function old_tests {
 python3 -B inputs/flowequal/check.py
 python3 -B inputs/review/auditdiv/proof.py "$tmp/series"
 for f in tails summary;do cmp inputs/review/auditdiv/out/"$f".csv "$tmp/series/$f.csv";done
 python3 -B inputs/review/discover.py "$tmp/blind.csv" >"$tmp/blind.txt"
 cmp inputs/blindblocks.csv "$tmp/blind.csv"
 python3 -B inputs/review/auditorder/order.py "$tmp/orders"
 for f in orders pairs length5 laws;do cmp "inputs/$f.csv" "$tmp/orders/$f.csv";done
}
function counter_tests {
 cp -r energy "$tmp/energy"; cd "$tmp/energy"
 python3 -B clock.py >"$tmp/exact.txt"
 grep '^rank >=' "$tmp/exact.txt"
 python3 -B register.py >"$tmp/reg.txt"
 cat "$tmp/reg.txt"
}
function factorial_tests {
 cd inputs/originals
 g++ -std=c++17 -fopenmp -O3 compare.cpp -o "$tmp/test"
 g++ -std=c++17 -O3 phaseY.cpp -o "$tmp/ty"
 "$tmp/ty" "$tmp/ft"
 OMP_NUM_THREADS=2 "$tmp/test" "$tmp/ft"
 python3 -B rollup.py "$tmp/ft"
 for f in summary paired;do cmp ../"$f".csv "$tmp/ft/$f.csv";done
}
dynamics_tests & a=$!
event_tests & b=$!
old_tests & c=$!
counter_tests & d=$!
factorial_tests & e=$!
rc=0
for p in $a $b $c $d $e;do wait "$p" || rc=1;done
test "$rc" = 0
diff -qr results "$tmp/new"
echo 'OK. All classical CSVs match. Quantum rank witnesses and probability tests passed.'
