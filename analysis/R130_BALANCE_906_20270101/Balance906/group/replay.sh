#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf -- "$tmp"' EXIT
g++ -std=c++17 -O3 -Wall -Wextra language.cpp -o "$tmp/language"
"$tmp/language" > "$tmp/lengths.csv"
cmp "$tmp/lengths.csv" lengths.csv
for file in check controls; do
    python3 -B "$file.py" > "$tmp/$file.json"
done
cmp "$tmp/check.json" verify.json
cmp "$tmp/controls.json" controls.json
echo 'Time reversal, length languages and sharp bound verified.'
