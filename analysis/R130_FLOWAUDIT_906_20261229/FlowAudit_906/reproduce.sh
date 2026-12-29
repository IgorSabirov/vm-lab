#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
if [[ -f SHA256SUMS.json ]]; then python3 -B check_manifest.py verify .; fi
python3 -B check_manifest.py verify review
if [[ "${1:-}" == "--full" ]]; then
  g++ -std=c++17 -O3 -fopenmp observer.cpp -o "$work/observe"
  OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}" "$work/observe" 18 G "$work/series.csv"
  gzip -cd data/series.csv.gz | cmp - "$work/series.csv"
fi
mkdir "$work/tables"
python3 -B flowequal/check.py --discover
python3 -B flowmore/check.py
bash flowpair/run.sh
python3 -B flowlocal/channels.py "$work/loc"
diff -qr "$work/loc" flowlocal/data
for script in orientation saturation decoder memory repair capacity stats online confident;do
 python3 -B "$script.py" "$work/tables"
done
for f in "$work/tables"/*;do
 n=$(basename "$f")
 if [[ "$n" == *.gz ]];then
  diff <(gzip -dc "$f") <(gzip -dc "data/$n")
 else
  cmp "$f" "data/$n"
 fi
done
test $(find "$work/tables" -type f | wc -l) -eq $(($(find data -type f | wc -l)-1))
(cd flowbalance; python3 -B check.py > "$work/balance.txt")
grep -q '^OK$' "$work/balance.txt"
cat "$work/balance.txt"
echo "OK"
