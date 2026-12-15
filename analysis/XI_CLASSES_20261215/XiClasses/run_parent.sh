#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c PLAN.sha256; sha256sum -c INPUT.sha256
w=$(mktemp -d)
trap 'rm -rf -- "$w"' EXIT
python3 -m zipfile -e inputs/XiReturn.zip "$w"
(cd "$w/XiReturn"; python3 check_manifest.py verify .; bash reproduce.sh ../prev)
