#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir "$tmp/results"
g++ -O3 -std=c++17 survey.cpp -o "$tmp/survey"
"$tmp/survey" "$tmp/results"
python3 -B pumping.py "$tmp/results"
python3 -B verify.py "$tmp/results"
diff -r data "$tmp/results"
echo PASS
