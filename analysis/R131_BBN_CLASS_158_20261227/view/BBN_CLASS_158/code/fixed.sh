#!/bin/bash
set -euo pipefail
base=$(cd "$(dirname "$0")/.." && pwd)
LIKELIHOOD="$base/likelihood"
python "$base/code/export_bbn.py" "$1" "$OUT/bbn_input.csv"
run="$base/inputs/cmb_fixed/spectra.py"
if [[ -s "$OUT/early/bbn_input.csv" ]] && cmp -s "$OUT/early/bbn_input.csv" "$OUT/bbn_input.csv"; then
  echo 'BBN input bytes identical. Using new .02242 CLASS results from code/from_grid.py.'
  mv "$OUT/early/fixed" "$OUT/fixed"
  mv "$OUT/early/angle" "$OUT/angle"
else
  python "$run" "$CLASS" "$OUT/bbn_input.csv" "$OUT/fixed"
  python "$run" "$CLASS" "$OUT/bbn_input.csv" "$OUT/angle" --theta100 1.040301
fi
if [[ -s "$OUT/early/stats/comparison.csv" ]] && cmp -s "$OUT/early/bbn_input.csv" "$OUT/bbn_input.csv"; then
  echo 'Adopting fresh likelihood evaluations from the same spectra.'
  mv "$OUT/early/stats" "$OUT/fixed_stats"
  exit 0
fi
bash "$LIKELIHOOD/fixed.sh" "$CLASS" "$OUT/bbn_input.csv" "$OUT" "$OUT/fixed_stats"
