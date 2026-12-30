#!/bin/sh
set -eu
dest=$(mktemp -d)
cp -r mechanics/. "$dest"
(cd "$dest"; python3 -B first_winding.py; python3 -B check_timing.py)
cmp "$dest/timing/markers_0.00625.csv" data/markers.csv
for h in 0.025 0.0125 0.00625; do cmp "$dest/timing/markers_${h}.csv" "mechanics/timing/markers_${h}.csv"; done
rm -rf "$dest"
