#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export PYTHONDONTWRITEBYTECODE=1
python3 phase.py > "$work/phases.csv"
python3 windows.py > "$work/windows.log"
python3 bridge.py > "$work/bridge.log"
for f in phases.csv windows.log; do diff -u "$f" "$work/$f"; done
python3 verify.py
if [[ -n "${1:-}" ]]; then
  cp "$1" "$work/second.cc"
  echo "9a3a244fc7c78c7ec7a0d429c0dc5ffbcb10da0c129b15e583d6f24b4e402fd8  $work/second.cc" | sha256sum -c -
  for m in check smallpair; do
    g++ -std=c++17 -O3 -Wno-return-type -I"$work" "$m.cc" -o "$work/$m"
    "$work/$m" > "$work/$m.log"
    diff -u "$m.log" "$work/$m.log"
  done
  echo 'C++ PASS'
fi
