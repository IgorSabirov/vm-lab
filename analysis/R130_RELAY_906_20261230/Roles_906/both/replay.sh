#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
g++ -std=c++17 -O3 -Wall search.cpp -o "$TMP/search"
"$TMP/search" 80 192
"$TMP/search" 192 320
python3 -B verify_roles.py
