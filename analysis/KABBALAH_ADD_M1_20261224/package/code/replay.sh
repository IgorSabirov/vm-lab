#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
name=$1
dest=$2
mkdir -p "$dest"; dest=$(cd "$dest" && pwd)
work=$(mktemp -d); trap 'rm -rf "$work"' EXIT
unzip -q "$root/inputs/$name.zip" -d "$work"
cd "$work"; if [ -d "$name" ];then cd "$name";fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
if [ -e SHA256SUMS ];then sha256sum -c --quiet SHA256SUMS;fi
case "$name" in
ADD_Nash) sh replay.sh; cp *.csv *.log "$dest/";;
ADD_Common) TMPDIR=$work bash reproduce.sh --analysis;;
ADD_Hexagram) g++ -O3 -Wall -Wextra -std=c++17 scan.cpp -o scan
./scan 7 >counts.tsv 2>solutions.tsv
unzip -p "$root/inputs/ADD_Hidden.zip" ADD_Hidden/r130_reference.py >ref.py
python3 -B check.py --ref "$work/ref.py"; cp *.tsv audit.json "$dest/";;
ADD_6plus1) python3 -B test61.py;python3 -B cut.py;cp *.csv "$dest/";;
ADD_C3) python3 -B check.py; python3 -B harmonic_check.py;cp *.csv summary.json "$dest/";;
M1_R130) python3 -B check.py;cp result.json symbols.csv "$dest/";;
M1_Rhythm) python3 check_manifest.py verify .
g++ -std=c++17 -O3 -fno-math-errno -march=native -fPIC -shared code/flow.cpp -o code/flow.so
python3 -B code/check.py;;
*) exit 2;;
esac
