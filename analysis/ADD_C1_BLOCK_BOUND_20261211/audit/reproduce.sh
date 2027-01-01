#!/bin/sh
set -eu
if [ "$#" -ne 1 ]; then
    echo "Usage: sh reproduce.sh /path/to/new/output" >&2
    exit 2
fi
root=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
mkdir -- "$1"
out=$(CDPATH='' cd -- "$1" && pwd)
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
cd "$root"
cp -R inputs/december "$out/december"
mkdir "$out/short"
ref="$out/december/ADD_C1_BLOCK_BOUND_20261211"
run() {
    python3 code/run_stage.py "$out/log" "$@"
}
run author_blocks python3 "$ref/verify.py"
run author_archive python3 "$ref/check_november.py" inputs/november
run short python3 code/short_rings.py "$out/short"
run window_crosscheck python3 code/crosscheck_windows.py "$out"
run author_uniform python3 code/author_uniform.py inputs/author "$out/replayed"
run independent_long python3 code/long_sparse.py inputs/november "$out"
run compare python3 code/compare.py "$root" "$out" "$ref"
cat "$out/comparison.json"
