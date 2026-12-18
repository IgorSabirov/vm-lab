#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=$(realpath "$1")
g++ -std=c++17 -O3 code/branch.cpp -o "$out/branch"
"$out/branch" "$out"
