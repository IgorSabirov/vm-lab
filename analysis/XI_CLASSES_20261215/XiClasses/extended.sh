#!/usr/bin/env bash
set -euo pipefail
d="$1"
w=$(mktemp -d)
trap 'rm -rf -- "$w"' EXIT
for prog in zero orbits zero_target; do
 g++ -O3 -std=c++17 -fopenmp -Wall -Wextra code/"$prog".cpp -o "$w"/"$prog"
 "$w"/"$prog" "$d"
done
