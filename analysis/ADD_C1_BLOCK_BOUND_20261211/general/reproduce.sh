#!/bin/sh
set -eu
if [ "$#" -ne 1 ]; then echo 'Usage: sh reproduce.sh /path/to/new-output' >&2; exit 2; fi
base=$(CDPATH="" cd "$(dirname "$0")" && pwd)
exec python3 -B "$base/code/replay.py" "$1"
