#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 count.cpp -o "$tmp/count"
g++ -std=c++17 -O3 steady.cpp -o "$tmp/steady"
mkdir "$tmp/res"
"$tmp/count" "$tmp/res"
"$tmp/steady" "$tmp/res"
python3 -B solo.py "$tmp/res"
python3 -B families.py "$tmp/res"
python3 -B verify_tags.py
diff -r data "$tmp/res"
echo PASS
