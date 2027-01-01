#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=$(realpath "$1")
mkdir -p "$out"
python3 - "$out" <<'PY'
from pathlib import Path
import sys,json
out=Path(sys.argv[1])
with (out/'cases').open('w') as f:
    for n in range(1,5):
        for i in range(16**n):
            w=f'{i:0{n}x}'
            print(w,'X',w,32,1,file=f)
    w=''.join(format(u,'x') for u in bytes.fromhex(json.load(open('inputs/X_1024_256.json'))['seed_hex']))
    print('big','X',w,512,1,file=f)
PY
g++ -O3 -std=c++17 inputs/full.cpp -o "$out/full"
"$out/full" "$out/cases" "$out"
cd "$out"
wc -l *.csv
sha256sum cases events.csv frames.csv rays.csv >raw.sha256
tail -2 rays.csv
