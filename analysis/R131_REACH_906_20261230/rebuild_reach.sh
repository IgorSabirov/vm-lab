#!/usr/bin/env bash
# Run from any working directory in a checkout of vm-lab.
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
if [[ $# -gt 1 || ( $# == 1 && $1 != --discrete ) ]]; then
    echo "Usage: bash rebuild_reach.sh [--discrete]" >&2; exit 2
fi
if [[ $# == 0 && ( -e out/Reach_906 || -e out/verification.json ) ]]; then
    echo 'Previous output exists in out/' >&2; exit 2
fi
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if [[ -z ${REACH_TAIL:-} && -f Reach_906/Tail_906.zip ]]; then
    REACH_TAIL="$PWD/Reach_906/Tail_906.zip"
fi
: "${REACH_TAIL:=$(git rev-parse --show-toplevel)/analysis/R131_TAIL_906_20261230/archive/Tail_906.zip}"
test -f "$REACH_TAIL" || { echo "Missing #312 archive: $REACH_TAIL" >&2; exit 2; }
printf '%s  %s\n' '536c1d41f6f57e3116914f0e7f88f404c25ac6bbdf9a677cf8baee34a7e663d7' "$REACH_TAIL" | sha256sum --check -
python3 -B reach_check.py inputs
here=$PWD
temp=$(mktemp -d)
trap 'rm -rf "$temp"' EXIT
python3 -B -m zipfile -e "$REACH_TAIL" "$temp"
export R131="$temp/Tail_906/Nu_906" PROFILE="$temp/work"
base="$R131/rates/ref/echo/base"
new="$temp/Reach_906"
mkdir -p "$new/results"
cp "$REACH_TAIL" "$new/Tail_906.zip"
# Copy source files only, never the reference results or rendered report.
for f in Reach_906/*; do
    [[ -f "$f" ]] || continue
    case "$f" in
        Reach_906/Reach_906.html|Reach_906/SHA256SUMS.json|Reach_906/Tail_906.zip) continue ;;
    esac
    cp "$f" "$new/"
done
cd "$new"
python3 -B kernel.py "$base" results/matrices
python3 -B orbits.py "$base" results
python3 -B pairs.py "$base" results/orbits.csv results/extra
python3 -B "$here/reach_check.py" discrete "$new"
if [[ ${1:-} == --discrete ]]; then exit 0; fi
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
for script in dynamics analysis refine profile_F checks dose; do
    python3 -Bu "$script.py"
done
python3 -B box.py "$base" results/orbits.csv results/histories.csv results/box
python3 -B verify.py
python3 -B render.py
node test_report.js
python3 -B check_manifest.py create .
python3 -B check_manifest.py verify .
python3 -B "$here/reach_check.py" complete "$new"
mkdir -p "$here/out"
test ! -e "$here/out/Reach_906" || { echo "Use a clean checkout, out/Reach_906 already exists" >&2; exit 2; }
cd "$here"
mv "$new" out/Reach_906
mv "$temp/verification.json" out/verification.json
