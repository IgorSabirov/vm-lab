#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
D="$PWD"
TMP=$(mktemp -d)
trap 'rm -rf -- "$TMP"' EXIT
cp -R ring v sym causal m1 algebra.py "$TMP"
cd "$TMP"
echo "Running $(python3 --version), $(g++ --version|head -1)"
python3 -c 'import numpy, sympy; print("NumPy",numpy.__version__,"SymPy",sympy.__version__)'
( cd ring; python3 run.py; cmp result.json "$D/ring/result.json"; echo 'PASS R130' ) & a=$!
( cd causal; python3 channels.py >results.json; cmp results.json "$D/causal/results.json"; echo 'PASS 19 and 24' ) & b=$!
( cd sym; python3 sym.py; python3 controls.py >controls.json; for file in maps.csv summary.json controls.json;do cmp "$file" "$D/sym/$file";done;echo 'PASS local symmetry' ) & c=$!
( cd m1; python3 clean.py; python3 trace.py > trace.txt; cmp trace.txt "$D/m1/trace.txt";cmp clean.json "$D/m1/clean.json";echo 'PASS 2x4' ) & e=$!
( cd v; for src in block maps;do g++ -O3 -std=c++20 "$src.cpp" -o "$src"; "./$src";done
  python3 all_times.py;python3 full.py;python3 summarize.py > summary.json
  for file in block.csv block_multi.csv maps.csv contexts.csv events.csv all_times.json full_trajectory.csv verified.json summary.json;do cmp "$file" "$D/v/$file";done;echo 'PASS 3x3 and 32x32' ) & g=$!
for job in "$a" "$b" "$c" "$e" "$g";do wait "$job";done
python3 algebra.py > algebra.json;cmp algebra.json "$D/algebra.json"
echo 'PASS algebra and all numerical files'
if command -v node >/dev/null; then cd "$D"; node demo_test.js | diff -u "$D/demo_test.log" -; fi
