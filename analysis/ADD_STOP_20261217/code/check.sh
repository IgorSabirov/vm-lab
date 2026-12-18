#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=$(realpath "$1")
g++ -std=c++17 -O3 code/check.cpp -o "$out/check"
"$out/check" "$out"
