#!/bin/sh
set -eu
if [ "$#" -gt 1 ]; then
    echo 'usage: sh reproduce.sh [path-to-pinned-vm-lab]' >&2
    exit 2
fi
if [ "$#" -eq 1 ]; then
    root=$(cd "$1" && pwd -P)
    set -- --repo "$root"
fi
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 godel/check_manifest.py verify .
python3 check_rosser.py
cd godel
python3 check_manifest.py verify .
python3 gr_checks.py "$@"
python3 delivery.py
python3 verify.py "$@"
