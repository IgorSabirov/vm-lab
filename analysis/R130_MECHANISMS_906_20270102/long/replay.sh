#!/usr/bin/env bash
# Full series by default. All output, including binaries, goes to a new directory.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 LC_ALL=C
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
unset PYTHONOPTIMIZE
src=$(cd "$(dirname "$0")" && pwd -P)
usage() { echo 'bash replay.sh NEW_DIR [--smoke | --prefix | --analyse INCREMENTS_NPZ]' >&2; exit 2; }
(( $# >= 1 )) || usage
work=$(realpath -m -- "$1")
case "$work/" in "$src/"*) echo 'Choose an output path outside long/' >&2; exit 2 ;; esac
mode=${2:-full}
case "$mode" in
    --analyse) (( $# == 3 )) || usage; data=$(realpath -- "$3"); test -f "$data" ;;
    --smoke|--prefix) (( $# == 2 )) || usage ;;
    full) (( $# == 1 )) || usage ;;
    *) usage ;;
esac
mkdir -- "$work"
echo "Series C in $work"
cd "$work"
if [[ $mode != --analyse ]]; then
    python3 -c 'import sys; assert sys.byteorder=="little"'
    if [[ $mode != --prefix ]]; then
        g++ -std=c++17 -O3 -march=native -fopenmp "$src/extend.cpp" -o extend
    fi
    if [[ $mode == --smoke || $mode == --prefix ]]; then
        g++ -std=c++17 -O3 -march=native -fopenmp "$src/sweep.cpp" -o sweep
        if [[ $mode == --smoke ]]; then
            ./extend raw 0 1 16384 8192 4 906003
            ./sweep prefix.csv 906003 16384 1024 1 4
            python3 -B "$src/verify_prefix.py" prefix.csv raw/0.bin
        else
            ./sweep prefix.csv 906003 16384 1024 256 4
            python3 -B "$src/verify_prefix.py" prefix.csv
        fi
        exit 0
    fi
    ./extend raw 0 256 16384 8192 4 906003
    python3 -B "$src/analyse.py" raw data
    data="$work/data/increments.npz"
else
    python3 -B "$src/analyse.py" "$data" data
fi
python3 -B "$src/phase.py" "$data" data
(cd data && sha256sum -c "$src/TABLES.sha256")
echo 'Both analyses and all ten tables agree.'
