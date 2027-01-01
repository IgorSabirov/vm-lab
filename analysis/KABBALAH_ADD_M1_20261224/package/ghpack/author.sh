#!/bin/bash
set -eu
base=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$1"
dest=$(cd "$1" && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE NT=8 PYTHONDONTWRITEBYTECODE=1
D=$base/analysis/M1_S64G_20261216
E=$base/analysis/PROFUMO_DM_M1_20261216
(cd "$D"; sha256sum -c SHA256SUMS; python3 src/verify.py)
(cd "$E"; python3 check_manifest.py verify .; sh check.sh)
temp=$(mktemp -d)
trap 'rm -rf "$temp"' EXIT
cp -R "$E"/bbn_m1 "$temp/287"
cd "$temp/287"
rm -r out
mkdir out
g++ -O3 -std=c++17 -shared -fPIC m1.cpp -o mechanical.so
python3 m1.py > out/m1.log
python3 equal.py > out/equal.log
mkdir "$dest/287"
cp out/*.log out/{m1,equal_period,ticks,harmonics}.csv "$dest/287/"
for f in out/*.csv; do if cmp -s "$f" "$E/bbn_m1/$f"; then echo "same $f"; else echo "diff $f"; fi; done
cp -R "$D" "$temp/286"
cd "$temp/286"
mkdir "$dest/286"
python3 src/analyze.py
python3 src/verify.py
for f in M1_S64G.csv data/blocks.csv data/summary.json; do if cmp -s "$f" "$D/$f"; then echo "same $f"; else echo "diff $f"; fi; done
cp M1_S64G.csv data/blocks.csv data/summary.json "$dest/286/"
sh src/build.sh
python3 src/check.py
cp data/force_test.json "$dest/286/"
python3 src/run.py replay_zero --ms 1.25 --sub 6.25 --g 0 --seconds 0.60
python3 src/run.py replay_physical --ms 1.25 --sub 6.25 --cut 5 --seconds 0.60
cp data/replay* "$dest/286/"
