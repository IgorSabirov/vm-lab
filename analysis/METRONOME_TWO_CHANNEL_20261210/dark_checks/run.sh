#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python3 s3.py
python3 ringdown.py
python3 prepare.py
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for tool in t6 basin examples; do
    g++ -std=c++17 -O3 "$tool.cpp" -o "$tmp/$tool"
    "$tmp/$tool"
done
python3 replicate.py
python3 summarize.py
