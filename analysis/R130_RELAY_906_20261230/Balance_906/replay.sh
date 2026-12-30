#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
r=$tmp/results
mkdir -p "$r/scans" "$tmp/blind"
if [[ "${1:-}" == --check ]]; then
  python3 -B check_manifest.py verify .
  cp -r results/scans "$r/"
  cp results/all8.csv "$r/"
  cp results/tails.csv "$r/"
else
  for app in census full8 independent8; do g++ -std=c++17 -O3 -fopenmp code/$app.cpp -o "$tmp/$app"; done
  for n in 3 4 5 6; do "$tmp/census" "$r/scans" "$n" -1 n"$n"; done
  for n in 7 8 9; do "$tmp/census" "$r/scans" "$n" 8 w"$n"; done
  "$tmp/full8" "$r"
  python3 -B code/asym.py "$r"
fi
python3 -B code/summary.py "$r"
python3 -B code/aliases.py "$r"
python3 -B code/check8.py "$r"
python3 -B code/local.py "$r"
python3 -B code/extra.py "$r"
python3 -B code/plateau.py "$r"
if [[ "${1:-}" != --check ]];then "$tmp/independent8" "$r";fi
diff -r results "$r"
if [[ "${1:-}" == --all ]];then
  bash stationarity/replay.sh
  bash intersection/replay.sh
  bash laws/replay.sh
else
  (cd laws; python3 -B fixed8.py >"$tmp/fixed8.csv"; cmp selections8.csv "$tmp/fixed8.csv"; python3 -B blind.py "$tmp/blind" --positive; cmp blind.csv "$tmp/blind/blind.csv"; cmp obstructions.csv "$tmp/blind/obstructions.csv"; python3 -B affine.py)
  (cd stationarity; python3 -B verify_tags.py)
  (cd intersection; cp -r data "$tmp/tags"; python3 -B verify.py "$tmp/tags"; diff -r data "$tmp/tags")
fi
echo "PASS"
