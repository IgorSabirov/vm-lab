#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
dest=$(realpath -m "$1")
[[ "$dest/" != "$PWD/"* && ! -e "$dest/stretch" ]] || exit 2
mkdir -p "$dest"
sha256sum -c plan5.sha256
python3 -B code/stretch.py "$dest" cases
g++ -O3 -std=c++17 code/full.cpp -o "$dest/stretch_run"
"$dest/stretch_run" "$dest/stretch/cases" "$dest/stretch"
python3 -B code/stretch.py "$dest"
diff -qr stretch "$dest/stretch"
