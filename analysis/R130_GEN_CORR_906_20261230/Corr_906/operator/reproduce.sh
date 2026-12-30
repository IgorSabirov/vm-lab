#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
o=${1:?absolute path of new directory}
test "${o:0:1}" = /
mkdir "$o"
python3 -B -c 'import spin, tags, ranks' "$o"
for p in results/*.csv; do cmp "$p" "$o/$(basename "$p")";done
echo "All exact tables agree."
