#!/bin/sh
# Regenerate in an isolated directory and check the published results.
set -eu
joint=$(cd "${1:?JointWrites_906 directory required}" && pwd)
base=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"
python3 -B "$base/readout.py" "$joint" > quantum.json
python3 -B "$base/layer.py" "$joint" > layer.json
python3 -B "$base/marked.py" "$joint" > marked.json
cmp injection.csv "$base/injection.csv"
python3 - "$base" <<'PY'
from pathlib import Path
import math,sys,json
def check(a,b):
    if isinstance(a,float):assert math.isclose(a,b,abs_tol=1.e-12,rel_tol=1.e-12)
    elif isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:check(a[k],b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):check(x,y)
    else:assert a==b
for f in ['quantum.json','example.json','layer.json','layer_example.json','marked.json']:
    check(json.loads(Path(f).read_text()),json.loads((Path(sys.argv[1])/f).read_text()))
print("G3 field, labelled alternatives and two-branch coherence: OK")
PY
