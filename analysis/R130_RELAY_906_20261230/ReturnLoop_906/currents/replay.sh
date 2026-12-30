#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
python3 -B blocks.py "$d"
python3 -B windows.py "$d"
diff -r data "$d"
