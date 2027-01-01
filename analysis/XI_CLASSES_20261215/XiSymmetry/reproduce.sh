#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS.txt
out=$(mktemp -d)
trap 'rm -rf -- "$out"' EXIT
python3 -B Xi_symmetry.py "$out/result"
diff -ru full "$out/result"
g++ -O3 -std=c++17 verify.cpp -o "$out/check"
"$out/check" > "$out/observed.csv"
awk -F, 'NR==1||$2=="all"||$2=="base_E_asym"' full/outcomes.csv > "$out/expected.csv"
cmp "$out/observed.csv" "$out/expected.csv"
echo 'PASS: direct signs and masks agree on both joint tables.'
