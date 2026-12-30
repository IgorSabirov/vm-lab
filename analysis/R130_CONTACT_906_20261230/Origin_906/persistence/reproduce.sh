#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
sha256sum --check --quiet sources.sha256
if [ "${1:-}" = --cached ]; then
    cp data/extended.csv data/drift.csv "$tmp/"
else
    python3 -B extend.py "$tmp"
fi
python3 -B audit.py "$tmp" "$tmp"
python3 -B verify.py data "$tmp"
