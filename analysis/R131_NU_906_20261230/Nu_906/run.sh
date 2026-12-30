#!/bin/sh
set -eu
root=$(cd "$(dirname "$0")" && pwd)
cd "$root"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export JOBS=${JOBS:-4} REFINE_JOBS=${REFINE_JOBS:-3}
if test -f SHA256SUMS.json;then python3 -B check_manifest.py verify .; fi
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -B rates/check_manifest.py verify rates
python3 -B transport/verify.py
python3 -B literature/compare.py "$tmp/lit"
for file in Neff_check.csv log_ppm.csv; do cmp "$tmp/lit/$file" "literature/$file";done
python3 -B audit/thermal.py --source rates --out "$tmp/compare"
python3 -B audit/claims.py --source rates --out "$tmp/compare"
for file in audit/*.csv;do cmp "$file" "$tmp/compare/$(basename "$file")";done
python3 -B prepare.py "$tmp/work"
cd "$tmp/work"
python3 -B "$root/scan.py" & a=$!
python3 -B "$root/refine.py" & b=$!
ok=0
wait "$a" || ok=1
wait "$b" || ok=1
test "$ok" = 0
python3 -B "$root/extra.py" & a=$!
python3 -B "$root/diagnostics.py"
wait "$a"
python3 -B "$root/reduce.py"
python3 -B "$root/isolate.py"
diff -rq "$root/results" "$tmp/results"
echo "Verified $(find "$tmp/results" -type f | wc -l) new model outputs and 11 independent checks."
cd "$root"
python3 -B check.py
