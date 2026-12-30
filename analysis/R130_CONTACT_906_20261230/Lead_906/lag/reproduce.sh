#!/usr/bin/env bash
# Optional argument: path to the original Memory_906/sweep.
set -euo pipefail
if [ "$#" -gt 0 ]; then src=$(cd "$1" && pwd); fi
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [ "$#" -gt 0 ]; then
    python3 -B extract.py "$src" "$tmp/inputs"
    diff -r inputs "$tmp/inputs"
fi
python3 -B replay.py "$tmp/data"
python3 -B summarize.py "$tmp/data"
diff -r data "$tmp/data"
echo 'Paired delays, censored observations and visible-word replays verified.'
