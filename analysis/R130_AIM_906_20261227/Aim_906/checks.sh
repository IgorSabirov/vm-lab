#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
python3 -B Aim_Check_906.py
python3 -B code/phases.py "$tmp/more"
python3 -B code/reverse.py "$tmp/more"
mkdir -p "$tmp/sync"
python3 -B witness_sync/sync.py "$tmp/sync"
diff -qr witness_sync/data "$tmp/sync"
python3 -B code/layers.py "$tmp/sync" "$tmp/more"
diff -qr diagnostics "$tmp/more"
node code/demo_check.js
echo "Extended checks PASS"
node code/page_check.js
