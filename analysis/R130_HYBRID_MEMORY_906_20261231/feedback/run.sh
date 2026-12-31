#!/usr/bin/env bash
# Usage: bash run.sh /path/to/JointWrites_906 [output-directory]
set -euo pipefail
src="$(cd "${1:?JointWrites_906 needed}" && pwd)"
dest="${2:-$(dirname "$0")/generated}"
mkdir -p "$dest"
dest="$(cd "$dest" && pwd)"
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -O3 -std=c++17 -Wall feedback.cpp -o "$tmp/recover"
"$tmp/recover" "$src/synch/witness_pair.csv" "$src/synch/G3.csv" > "$dest/recovery.csv"
python3 -B transfer.py "$src" "$dest/recovery.csv" > "$dest/results.json"
if [ -f expected.json ]; then
 python3 -B - "$dest/results.json" <<'PY'
import json,sys,math
v=json.load(open(sys.argv[1]));ref=json.load(open('expected.json'))
for sign in ref:
    a=v[sign]['main'].pop('field_end');b=ref[sign]['main'].pop('field_end')
    assert all(math.isclose(x,y,abs_tol=1e-10,rel_tol=1e-10) for x,y in zip(a,b))
assert v==ref
print("Controller checks passed")
PY
fi
