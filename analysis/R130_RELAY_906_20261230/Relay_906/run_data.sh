#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
mkdir -p logs out
run_one(){
    python3 -B "$1" >"logs/$2.txt"
}
run_one src/flow.py flow & a=$!
run_one src/control.py control & b=$!
run_one src/clocktest.py clocktest & c=$!
run_one transfer/transfer.py transfer & d=$!
run_one change/coverage.py coverage & e=$!
run_one contrast/contrast.py contrast
run_one src/window.py window
run_one src/native.py native
for pid in "$a" "$b" "$c" "$d" "$e"; do wait "$pid";done
