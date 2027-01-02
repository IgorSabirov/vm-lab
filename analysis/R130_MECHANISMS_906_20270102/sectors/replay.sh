#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -ne 1 ] || [ -z "$1" ]; then echo "Usage: bash sectors/replay.sh NEW_DIR" >&2; exit 2; fi
src=$(cd "$(dirname "$0")" && pwd -P)
out=$(realpath -m -- "$1")
mkdir -- "$out"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONOPTIMIZE
mkdir "$out/third" "$out/sectors"
cp "$src"/../third/{boundary,third}.py "$out/third/"
cd "$out/sectors"
for sub in sectors compare_finite third_by_count validate; do
    mkdir "$sub"
    cp "$src/$sub/"*.py "$sub/"
done
cp "$src"/validate/{direct.cpp,ring.hpp} validate/
python3 -B sectors/sectors.py > sectors.log
python3 -B compare_finite/seam.py > seam.log
cmp "$src/compare_finite/seam.log" seam.log
python3 -B compare_finite/weighted.py sectors > weighted.log
cmp "$src/compare_finite/weighted.log" weighted.log
python3 -B third_by_count/count3.py > sectors3.log
python3 -B validate/direct.py | tee direct.log
python3 -B validate/certify.py | tee certify.log
sha256sum --quiet -c "$src/expected.sha256"
echo "Verified 33 CSV files in $out/sectors"
