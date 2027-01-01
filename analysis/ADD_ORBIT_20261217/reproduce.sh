#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
[[ $# -eq 1 ]] || { echo 'Usage: bash reproduce.sh EMPTY_OUTPUT_OUTSIDE_THIS_DIR' >&2; exit 2; }
root="$PWD"
dest=$(realpath -m "$1")
[[ "$dest/" != "$root/"* ]] || exit 2
mkdir -p "$dest"
[[ -z "$(ls -A "$dest")" ]] || { echo 'Need empty output directory' >&2; exit 2; }
exec > >(tee "$dest/replay.log") 2>&1
trap 'status=$?; date -u; echo status=$status; exit $status' EXIT
date -u
if [[ -f SHA256SUMS.json ]]; then python3 check_manifest.py verify .; fi
sha256sum -c frozen.sha256 plan2.sha256 plan3.sha256 plan4.sha256 scores.sha256
sed 's|  code/full.cpp$|  checks/attempt2/full.cpp.old|' design.sha256 |sha256sum -c -
mkdir -p "$dest"/{checks/native,blind,run}
cp inputs/r130_reference.py "$dest/checks/native/"
python3 "$dest/checks/native/r130_reference.py" >"$dest/checks/native/log.txt"
python3 code/design.py "$dest/design"
diff -r design "$dest/design"
g++ -O3 -std=c++17 code/full.cpp -o "$dest/full"
g++ -O3 -std=c++17 code/long.cpp -o "$dest/longrun"
export dest
python3 code/dual.py "$dest" seeds
"$dest/full" "$dest/extra/seeds" "$dest/extra"
for f in "$dest/design/"*.txt; do basename "$f" .txt; done | xargs -n1 -P4 bash -c 'set -e; mkdir -p "$dest/run/$1"; "$dest/full" "$dest/design/$1.txt" "$dest/run/$1"; echo "$1 OK"' _
(cd "$dest"; sha256sum -c "$root/checks/attempt2/before.sha256")
python3 code/native.py "$dest" >"$dest/checks/native.log" &
p1=$!
python3 code/mask.py "$dest" >"$dest/checks/mask.log"
python3 code/choose.py "$dest/blind/features.csv" "$dest/blind/decisions.csv"
python3 code/unmask.py "$dest" >"$dest/checks/summary.log"
python3 code/second.py "$dest" >"$dest/checks/second.log" &
p2=$!

python3 code/prepare.py "$dest"
"$dest/longrun" "$dest"
for target in gap reversal dual witness; do
 python3 "code/$target.py" "$dest" >"$dest/checks/$target.log"
done
wait "$p2"
python3 code/roles.py "$dest" >"$dest/checks/roles.log"
wait "$p1"
python3 code/concordance.py "$dest"
python3 - "$dest" <<'PY'
import sys,filecmp,json
from pathlib import Path
p=Path(sys.argv[1]);files=[]
for n in ('design','run','blind','extra','long'):
    files+=list(x for x in Path(n).rglob('*') if x.is_file())
files+=list(Path('checks').glob('*.csv'))+[Path('comparison.csv')]
for f in files: assert filecmp.cmp(f,p/f,shallow=False),f
def result(f):
    j=json.loads(f.read_text())
    for k in ('elapsed_seconds','python'): del j[k]
    return j
r=Path('checks/native/CHECKS.json')
assert result(r)==result(p/r)
print('MATCH',len(files),'byte-identical tables and inputs. Native result matches excluding Python version and elapsed time.')
PY
