#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for job in sync pair; do
  g++ -O3 -std=c++17 -Wall "$job.cpp" -o "$tmp/$job"
  "$tmp/$job" > "$job.csv"
done
python3 -B tagged.py > tagged.log
python3 -B classify.py > classify.log
python3 -B verify.py > verify.log
cat classify.log verify.log
