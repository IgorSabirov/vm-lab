#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=$(realpath "$1")
mkdir -p "$out/ref"
cp inputs/r130_reference.py "$out/ref/"
python3 -B "$out/ref/r130_reference.py" > "$out/r130.log"
unzip -qo inputs/ADD_capacity.zip -d "$out"
cmp "$out/ADD_capacity/src/full.cpp" inputs/full.cpp
bash "$out/ADD_capacity/reproduce.sh" > "$out/capacity.log"
