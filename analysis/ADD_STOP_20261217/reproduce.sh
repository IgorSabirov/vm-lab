#!/bin/bash
set -euo pipefail
[ "$#" -eq 1 ]
out=$(realpath -m "$1")
cd "$(dirname "$0")"
case "$out/" in "$PWD/"*) echo 'Choose a new directory outside this package.'; exit 2;; esac
mkdir "$out"
exec > >(tee "$out/reproduce.log") 2>&1
date -u
bash code/base.sh "$out"
cmp <(sed -E 's@^.*\/frames.csv: OK$@frames.csv: OK@' "$out/capacity.log") <(sed -E 's@^.*\/frames.csv: OK$@frames.csv: OK@' runs/capacity.log)
python3 -B - "$out" <<'PY'
import sys,json
from pathlib import Path
a,b=[json.loads(p.read_text()) for p in (Path(sys.argv[1])/'r130.log',Path('runs/r130.log'))]
for k in ['elapsed_seconds','python']:
    a.pop(k);b.pop(k)
assert a==b
print('R130 reference OK (timing and Python version excluded), capacity replay OK')
PY
bash code/named.sh "$out"
cmp "$out/raw.sha256" data/raw.sha256
for a in cases events.csv rays.csv frames.csv; do zstd -qdc "data/$a.zst" | cmp - "$out/$a"; done
echo 'Raw trajectories OK'
bash code/local.sh "$out" & lp=$!
bash code/pulse.sh "$out" & pp=$!
bash code/check.sh "$out"
python3 -B code/witness.py "$out"
wait "$lp"
wait "$pp"
bash code/branch.sh "$out"
python3 -B code/results.py "$out"
for p in data/*.csv comparison.csv; do cmp "$p" "$out/$(basename "$p")"; done
echo 'All CSV matched byte for byte'
date -u
