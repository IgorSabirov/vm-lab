#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
g++ -std=c++17 -O3 -Wall -Wextra -pedantic code/scan.cpp -o "$tmp/scan"
"$tmp/scan" "$1"
cat "$1/B1.csv"
