#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-3}"
dst="${1:-$(mktemp -d)}"
mkdir -p "$dst"
dst="$(cd "$dst"; pwd)"
[[ -z "$(ls -A "$dst")" ]] || { echo "Need an empty output directory";exit 1; }
echo "New output in $dst"
mkdir "$dst/results" "$dst/logs"
cp -R geometry energy "$dst/"
now(){ date -u +'%FT%TZ'; }
now
bash runs/source.sh > "$dst/logs/source.log" & p=$!
(cd "$dst/geometry"; python3 -B proof.py ) > "$dst/logs/proof.log" & q=$!
(python3 -B code/twins.py "$dst/results" > "$dst/logs/twins.log"; python3 -B code/crosscheck.py "$dst/results" > "$dst/logs/cross.log") & r=$!
python3 -B invariants/certify.py >"$dst/minors.json"
cmp invariants/minors.json "$dst/minors.json"
(cd "$dst/energy"; python3 -B register.py > register.txt; python3 -B probe.py > probe.txt; python3 -B exact.py)
diff -rq energy "$dst/energy"
python3 -B code/find.py "$dst/results"
python3 -B code/start.py "$dst/results"
g++ -std=c++17 -O3 -fopenmp code/scan.cpp -o "$dst/scan"
for law in G S; do "$dst/scan" "$dst/results/starts.txt" "$dst/results/$law.csv" "$law";done
wait "$q"
diff -rq geometry "$dst/geometry"
wait "$r"
python3 -B code/check.py "$dst/results" > "$dst/logs/check.log"
diff -rq results "$dst/results"
wait "$p"
grep -qx 'ring OK' "$dst/logs/source.log"
now
echo 'All checks passed'
