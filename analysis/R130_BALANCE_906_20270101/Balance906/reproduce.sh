#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 PYTHONUTF8=1
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
if [ -f SHA256SUMS.json ]; then python3 -B check_manifest.py verify .; fi
cp -R inputs/Horizon "$tmp/Horizon"
bash "$tmp/Horizon/rebuild.sh"
python3 -B - "$tmp/Horizon" <<'PY'
from pathlib import Path
import hashlib,json,sys
d=json.load(open('results/artifact.json'))
for name,ref in d['files'].items():
    b=(Path(sys.argv[1])/name).read_bytes()
    assert len(b)==ref['bytes'] and hashlib.sha256(b).hexdigest()==ref['sha256'],name
print('Verified all archived GitHub artifact entries:',len(d['files']))
PY
g++ -std=c++17 -O3 code/lower.cpp -o "$tmp/lower"
"$tmp/lower" "$tmp/Horizon/generated/words.csv" > "$tmp/lower.csv"
cmp results/lower.csv "$tmp/lower.csv"
echo 'Verified all 14 fields of 1,118,480 rows'
g++ -std=c++17 -O3 joint/joint.cpp -o "$tmp/joint"
"$tmp/joint" > "$tmp/counts.csv"
cmp joint/counts.csv "$tmp/counts.csv"
python3 -B joint/control.py inputs/Horizon/Horizon906/src/rings.py > "$tmp/control.json"
cmp joint/control.json "$tmp/control.json"
echo 'Verified all 33,686,016 directed pairs and third-step controls'
cmp group/rings.py inputs/Horizon/Horizon906/src/rings.py
bash group/replay.sh
python3 -B charges/classify.py > "$tmp/classification.json"
cmp charges/classification.json "$tmp/classification.json"
python3 -B charges/witness.py > "$tmp/witness.json"
cmp charges/witness.json "$tmp/witness.json"
python3 -B code/build_contexts.py
for item in laws general controls joint_code delay read_delay; do
    python3 -B "code/$item.py" > "$tmp/$item.json"
    cmp "results/$item.json" "$tmp/$item.json"
    echo "Verified $item"
done
python3 -B match/search.py > "$tmp/match.json"
cmp match/results.json "$tmp/match.json"
python3 -B report.py > "$tmp/Balance906.html"
cmp Balance906.html "$tmp/Balance906.html"
echo 'All checks passed.'
