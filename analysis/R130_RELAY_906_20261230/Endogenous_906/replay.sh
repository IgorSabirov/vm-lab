#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 check_manifest.py verify .
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp -R . "$tmp/again"
cd "$tmp/again"
if [[ "${1:-}" == "--full" ]];then
 rm -f out/* logs/*
 bash run_data.sh
else
 (cd native; python3 certify.py; python3 native.py) > logs/native.txt
 (cd relational; python3 audit.py; python3 forward_lock.py) > logs/relational.txt
 python3 src/masks.py >logs/masks.txt
 python3 src/check.py >logs/check.txt
fi
python3 src/render.py
node src/test.js
python3 check_manifest.py verify .
