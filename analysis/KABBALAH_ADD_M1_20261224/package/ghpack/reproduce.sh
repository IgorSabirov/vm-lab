#!/bin/bash
set -eu
test -n "${1:-}" || { echo "bash reproduce.sh OUTPUT"; exit 1; }
mkdir "$1"
output=$(cd "$1" && pwd)
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for step in author independent; do
    start=$(date -u +%FT%TZ)
    elapsed=$SECONDS
    code=0
    if [ "$step" = author ]; then
        bash -x author.sh "$output" > "$output/$step.log" 2>&1 || code=$?
    else
        python3 independent.py "$output" > "$output/$step.log" 2>&1 || code=$?
    fi
    echo "$step $start $((SECONDS-elapsed)) s exit=$code" | tee -a "$output/attempt.txt"
    if [ "$code" != 0 ]; then tail -30 "$output/$step.log"; exit "$code"; fi
done
