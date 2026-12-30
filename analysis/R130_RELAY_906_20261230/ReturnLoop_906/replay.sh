#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-5}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
r=$tmp/results
mkdir -p "$r"
mode=${1:-standard}
if [[ -e SHA256SUMS.json ]];then python3 -B check_manifest.py verify .;fi
if [[ $mode == --all ]];then
  g++ -O3 -fopenmp -std=c++17 code/pool.cpp -o "$tmp/probe"
  for n in 1 2 3 4 5 6;do "$tmp/probe" "$n" 256 128 "$r" > "$r/pool$n.txt";done
  for prog in shake long permutations3 deep;do python3 -B "code/$prog.py" "$r";done
else
  cp results/{trial*.csv,pool*.txt,shocks.csv,responses.csv,long.csv,rename.csv,deep.csv} "$r"
fi
if [[ $mode == --quick ]];then
  cp results/{hist.csv,stability.csv,verified.csv} "$r"
else
  python3 -B code/blocks.py "$r"
fi
python3 -B code/combine.py "$r"
python3 -B code/verdict.py "$r" "$mode"
diff -r results "$r"
bash timing/replay.sh
if [[ $mode != --quick ]];then
   bash geometry/replay.sh
   bash currents/replay.sh
fi
echo PASS
