#!/usr/bin/env bash
# First impulse in the classical six-site G preparation only.
set -euo pipefail
if (( $# != 1 )); then echo 'Usage: bash replay.sh NEW_DIR' >&2; exit 2; fi
src=$(cd "$(dirname "$0")" && pwd -P)
out=$(realpath -m -- "$1")
case "$out/" in "$src/"*) echo 'Choose an output path outside calibration/' >&2; exit 2 ;; esac
mkdir -- "$out"
cd "$out"
g++ -std=c++17 -Wall -O3 "$src/broad.cpp" -o broad
node "$src/screen.js" .
node "$src/transfer.js" .
node "$src/resolve.js" .
node "$src/validate_extended.js" .
./broad .
node "$src/check.js"
sha256sum -c "$src/RESULTS.sha256"
