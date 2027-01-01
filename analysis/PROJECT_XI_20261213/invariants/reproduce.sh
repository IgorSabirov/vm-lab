#!/bin/sh
set -eu
dest=$(python3 -I -c 'import sys; from pathlib import Path; print(Path(sys.argv[1]).resolve())' "$1")
cd "$(dirname "$0")"
python3 -I -B check_manifest.py verify .
python3 -I -B code/run.py "$dest"
diff -ru -x execution.jsonl runs "$dest"
echo 'PASS. All deterministic outputs match.'
