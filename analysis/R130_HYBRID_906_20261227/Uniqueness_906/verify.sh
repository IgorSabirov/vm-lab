#!/bin/sh
# In an extracted bundle. Python 3.9+ and g++ with C++17.
set -eu
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
python3 -B Hybrid_906.py > "$tmp/original_run.txt"
python3 -B measure.py > "$tmp/measurements.json"
python3 -B recover.py "$tmp/measurements.json" 46 > "$tmp/recovered.json"
g++ -O3 -std=c++17 exhaust.cpp -o "$tmp/exhaust"
"$tmp/exhaust" > "$tmp/census.txt"
g++ -O3 -std=c++17 probes.cpp -o "$tmp/probes"
"$tmp/probes" > "$tmp/probes.txt"
for file in original_run.txt measurements.json recovered.json census.txt probes.txt; do
   cmp "$tmp/$file" "$file"
done
python3 -B checks.py > "$tmp/checks.txt"
cmp "$tmp/checks.txt" checks.txt
if [ "${1:-}" = "--repeat" ]; then
    g++ -O3 -std=c++17 -DSECOND_PASS exhaust.cpp -o "$tmp/repeat"
    "$tmp/repeat" > "$tmp/second.txt"
    sed '/^max_events/d' "$tmp/second.txt" > "$tmp/r"
    sed '/^max_events/d' census.txt > "$tmp/o"
    cmp "$tmp/r" "$tmp/o"
fi
echo "All selected checks passed."
