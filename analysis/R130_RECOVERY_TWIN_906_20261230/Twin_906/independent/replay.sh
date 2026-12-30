#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 direct.cpp -o "$tmp/direct"
python3 -B verify.py "$tmp/direct" "$tmp/anchors.csv"
cmp anchors.csv "$tmp/anchors.csv"
