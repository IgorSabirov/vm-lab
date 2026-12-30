#!/usr/bin/env bash
# Run inside the fresh Twin_906/ directory. Never read an archived result.
set -euo pipefail
unset PYTHONOPTIMIZE
export LC_ALL=C PYTHONUTF8=1 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
mkdir results
python3 -B local/formal.py local
python3 -B local/run.py local >local/check.log
python3 -B invariants/certify.py >invariants/minors.json
g++ -O3 -std=c++17 -fopenmp scan/filter.cpp -o "$work/filter"
"$work/filter" 8 2 | sort >results/motif.txt
"$work/filter" 10 1 | sort >results/filter.txt
for part in search check colours ensemble probes shift controls path cert; do
    python3 -B "core/$part.py"
done
g++ -O3 -std=c++17 independent/direct.cpp -o "$work/direct"
python3 -B independent/verify.py "$work/direct" independent/anchors.csv
python3 -B page/render.py
node page/test.js
# The two raw arrays used for sorting are temporary, unlike the five CSV files.
g++ -O3 -std=c++17 -fopenmp mirror/mirror.cpp -o "$work/mirror"
g++ -O3 -std=c++17 -fopenmp mirror/radii.cpp -o "$work/radii"
(cd "$work" && ./mirror && ./radii && ./radii image)
cp "$work"/*.csv mirror/
(cd mirror && python3 -B check.py)
python3 -B check_manifest.py verify .
