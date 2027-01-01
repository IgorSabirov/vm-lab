#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 PYTHONUTF8=1
python3 -V
g++ -dumpfullversion
python3 -B check_lineage.py
start=$SECONDS
bash Horizon906/replay.sh
echo "Replay and independent verification: $((SECONDS-start)) s"
start=$SECONDS
mkdir -p generated
work="$(mktemp -d generated/rebuild.XXXXXXXX)"
trap 'rm -rf -- "$work"' EXIT
python3 -B expand.py "$work/words.csv"
python3 -B check_lineage.py --csv "$work/words.csv"
mv -f "$work/words.csv" generated/words.csv
echo "CSV generation and verification: $((SECONDS-start)) s"
