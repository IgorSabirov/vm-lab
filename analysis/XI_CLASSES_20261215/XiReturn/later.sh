#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c AFTER.sha256
w=$(mktemp -d)
trap 'rm -rf -- "$w"' EXIT
g++ -std=c++17 -O3 -Wall -Wextra code/fiber.cpp -o "$w/late"
"$w/late" > "$1/late.csv"
python3 code/join.py "$1"
