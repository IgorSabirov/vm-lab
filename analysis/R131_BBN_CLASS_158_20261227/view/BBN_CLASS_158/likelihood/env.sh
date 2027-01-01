# source /path/to/env.sh [absolute-path-to-unpacked-inputs]
export LIKELIHOOD="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LIKE_VENDOR="${1:-$(cd "$LIKELIHOOD/../vendor" && pwd)}"
export PLANCK="$LIKE_VENDOR/planck-lite-py-2c0d0f67e59ce781654cf62dd7fb10757b0e60be"
export ACT="$LIKE_VENDOR/pyactlike-1cac8c5d047bc2cad991890f2ebf1d8e3fb483b3"
export LOWE="$LIKE_VENDOR/prob_table.txt"
export BBN="$LIKELIHOOD/orig/results/bbn.csv"
export PYTHONPATH="$LIKELIHOOD/orig:$PLANCK:$ACT${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
