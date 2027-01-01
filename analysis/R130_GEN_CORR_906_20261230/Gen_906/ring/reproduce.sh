#!/bin/bash
set -eu
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
python3 -B run.py 256 "$tmp/blocks.json"
python3 -B eval_ring.py "$tmp/blocks.json" "$tmp/tables"
python3 -B global_test.py "$tmp/tables"
diff -rq results "$tmp/tables"
python3 -B polynomial.py
echo 'ring OK'
