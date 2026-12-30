#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -B family.py "$tmp"
python3 -B audit.py "$tmp"
diff -r data "$tmp"
echo PASS
