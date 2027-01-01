#!/bin/sh
set -eu
base=$(CDPATH="" cd "$(dirname "$0")/.." && pwd)
out=$1
mkdir -p "$out/prior"
cd "$out/prior"
cp "$base/inputs/author/verify.py" .
python3 -B verify.py
cmp blocks.csv "$base/inputs/author/blocks.csv"
cmp check.json "$base/inputs/author/check.json"
python3 -B "$base/inputs/author/audit/saturation/check_c1_saturation.py" "$base/inputs/author/audit" saturation.csv
cmp saturation.csv "$base/inputs/author/audit/saturation/saturation.csv"
