#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -B check.py
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir -p "$tmp"/results "$tmp"/rv_sense "$tmp"/rv_pairs "$tmp"/rv_lit
if [ "${REPEAT_NU:-1}" = 1 ];then sh Nu_906/run.sh;fi
python3 -B rv_lit/verify_contrasts.py "$tmp/rv_lit"
python3 -B rv_lit/verify_nevo.py Nu_906/transport "$tmp/rv_lit"
for p in pairs roots; do python3 -B rv_pairs/$p.py --source Nu_906 --out "$tmp/rv_pairs";done
for p in scan_alpha joint;do python3 -B rv_sense/$p.py --source Nu_906 --out "$tmp/rv_sense";done
for p in windows refinements flavors helium3;do python3 -B $p.py Nu_906 "$tmp/results";done
python3 -B summarize.py "$tmp/results"
for file in rv_lit/*.csv rv_pairs/*.csv rv_sense/*.csv results/*; do
 if [ "$file" != rv_lit/published.csv ]; then cmp "$file" "$tmp/$file"; fi
done
echo "OK all new calculations"
