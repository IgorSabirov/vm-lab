#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
t=$(mktemp -d)
trap 'rm -rf -- "$t"' EXIT
mkdir -p "$t/new"
scratch_dir="$t"
cp -r inputs/base "$scratch_dir/base"
python3 "$scratch_dir/base/check.py" > "$scratch_dir/base.log"
for file in flow.csv modes.csv test.csv; do cmp "$scratch_dir/base/$file" "inputs/base/$file"; done
echo "Xi_hole: 3/3 tables byte-identical."
for name in analyze extra crosscheck inverse peaks; do
    python3 "code/$name.py" "$scratch_dir/fresh" > "$scratch_dir/$name.log"
    echo "$name: OK"
done
diff -qr runs/primary "$scratch_dir/fresh"
echo "All $(find "$scratch_dir/fresh" -type f | wc -l) regenerated files match byte-for-byte."
