#!/bin/sh
set -eu
# $1 is the companion BBN package, $2 a new directory for comparisons.
cd "$(dirname "$0")"
python -B verify_runs.py "$1/results" "$2" --fine fine --fine-inputs "$1/tabulated"
