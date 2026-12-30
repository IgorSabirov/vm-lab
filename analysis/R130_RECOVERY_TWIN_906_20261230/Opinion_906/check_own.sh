#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
base=$PWD
unset PYTHONOPTIMIZE
dest=$(mktemp -d)
trap 'rm -rf "$dest"' EXIT
cp -r code raw results "$dest"
cd "$dest"
mkdir comparison
python3 -B code/own.py
diff -qr "$base/comparison" comparison
