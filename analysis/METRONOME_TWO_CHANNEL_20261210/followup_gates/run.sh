#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
mkdir -p results
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
build_dir=$(mktemp -d)
trap 'rm -rf "$build_dir"' EXIT
python3 t9.py
g++ -std=c++17 -O3 t8.cpp -o "$build_dir/t8"
"$build_dir/t8"
g++ -std=c++17 -O3 failures.cpp -o "$build_dir/failures"
"$build_dir/failures"
g++ -std=c++17 -O3 audit_current.cpp -o "$build_dir/current"
"$build_dir/current"
python3 reconcile.py
python3 check_t8.py
python3 s4.py
python3 budget.py
python3 budget.py --long
python3 budget.py --refine
python3 w2.py
python3 audit.py
