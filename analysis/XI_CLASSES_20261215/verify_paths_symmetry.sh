#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf -- "$out"' EXIT
(
  cd XiPaths
  sha256sum -c SHA256SUMS.txt
  python3 -B Xi_paths.py "$out/results"
  g++ -std=c++17 -O3 check.cpp -o "$out/check"
  python3 -B compare.py "$out/check" > "$out/results/overlap.csv"
  diff -ru results "$out/results"
  echo 'PASS: XiPaths'
)
bash XiSymmetry/reproduce.sh
echo 'PASS: XiSymmetry'
