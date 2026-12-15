#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
w=$(mktemp -d)
trap 'rm -rf -- "$w"' EXIT
if test -e SHA256SUMS.json; then python3 check_manifest.py verify .; fi
bash refresh.sh "$w/exact"
(cd "$w/exact"; sha256sum -c -) < data/plain.sha256
python3 -B code/derive.py "$w/exact" "$w/tables"
python3 -B code/examples.py "$w/tables"
diff -qr tables "$w/tables"
if command -v node >/dev/null; then node code/test_browser.js; else echo 'Node.js unavailable, skipping the optional HTML test'; fi
echo 'CSV and tables matched.'
