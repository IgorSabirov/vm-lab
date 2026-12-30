#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
out="$work/data"
mkdir -p "$out"
echo "Output $work"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
run_pair(){
 python3 -B input/Hybrid_906.py >"$out/orig_G.log"
 python3 -B input/c1_check.py --full >"$out/orig_C1.log"
 python3 -B ballistic.py >"$out/ballistic.csv"
 python3 -B single.py input/Hybrid_906.py >"$out/single.csv"
 python3 -B covers.py >"$out/covers.csv" 2>"$out/covers.log"
}
run_pair & pair=$!
python3 -B signedtest.py >"$out/independent.log" & signed=$!
python3 -B affine.py "$out" >"$out/affine.log" & aff=$!
for script in census calendar dense; do
 g++ -O3 -std=c++17 -Wall "$script.cpp" -o "$work/$script"
done
"$work/census" "$out"
python3 -B grid.py "$out" & gpid=$!
"$work/calendar" "$out" & cpid=$!
wait "$aff"
python3 -B anchor.py "$out"
"$work/dense" "$out"
wait "$cpid"
wait "$gpid"
wait "$pair"
wait "$signed"
python3 -B verify.py "$out" | tee "$out/verify.log"
diff -qr data "$out"
echo "OK"
