#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C PYTHONUTF8=1 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
unset PYTHONOPTIMIZE
base=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp -r core local mirror scan notes invariants "$tmp"
cd "$tmp"
mkdir results
if [ "${1:-}" != quick ];then
 (bash mirror/replay.sh) &
 pid=$!
else
 (cd mirror && python3 -B check.py)
fi
bash local/replay.sh
python3 -B invariants/certify.py | cmp invariants/minors.json -
echo 'Conservation laws OK'
g++ -O3 -std=c++17 -fopenmp scan/filter.cpp -o ./filter
./filter 8 2 | sort >results/motif.txt
./filter 10 1 | sort >results/filter.txt
python3 -B core/search.py
python3 -B core/check.py
python3 -B core/colours.py
python3 -B core/ensemble.py
python3 -B core/probes.py
python3 -B core/shift.py
python3 -B core/controls.py
python3 -B core/path.py
python3 -B core/cert.py
diff -qr "$base/results" results
bash "$base/independent/replay.sh"
if [ "${1:-}" != quick ]; then wait "$pid"; fi
echo 'Twin_906 replay OK'
