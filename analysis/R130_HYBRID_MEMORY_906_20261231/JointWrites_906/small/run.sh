#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 search.cpp -o "$tmp"/search
"$tmp"/search 1 4 720 > "$tmp"/matches.csv 2> "$tmp"/counts.csv
"$tmp"/search 5 5 120 > "$tmp"/m5.csv 2> "$tmp"/c5.csv
python3 -B verify.py > "$tmp"/certificates.txt
for f in matches.csv counts.csv m5.csv c5.csv certificates.txt
do
  cmp "$f" "$tmp/$f"
done
printf 'OK\n'
