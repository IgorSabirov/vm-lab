#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if [[ -f SHA256SUMS.json ]]; then python3 -B check_manifest.py verify .; fi
printf '%s\n' '536c1d41f6f57e3116914f0e7f88f404c25ac6bbdf9a677cf8baee34a7e663d7  Tail_906.zip' | sha256sum --check -
root=$(pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -m zipfile -e Tail_906.zip "$tmp"
export R131="$tmp/Tail_906/Nu_906"
export PROFILE="$tmp/work"
base="$R131/rates/ref/echo/base"
mkdir -p "$tmp/run/results"
cp ./*.py rank_ref.csv "$tmp/run/"
cd "$tmp/run"
python3 -B kernel.py "$base" results/matrices
python3 -B orbits.py "$base" results
python3 -B "$R131/prepare.py" "$PROFILE"
python3 -B - <<'PY'
from pathlib import Path
import os
p=Path(os.environ['PROFILE'])/'engine.py'
s=p.read_text()
key='np.r_[result,y[12:]]'
assert s.count(key)==1
p.write_text(s.replace(key,'np.r_[result,y[12:],y[1],y[2]]'))
PY
for script in dynamics analysis refine profile_F checks dose; do python3 -Bu "$script.py"; done
python3 -B pairs.py "$base" results/orbits.csv results/extra
python3 -B box.py "$base" results/orbits.csv results/histories.csv results/box
python3 -B "$root/verify.py" "$tmp/run/results"
