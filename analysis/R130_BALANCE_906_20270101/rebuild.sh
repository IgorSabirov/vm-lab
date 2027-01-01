#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 PYTHONUTF8=1
python3 -B verify.py
bash Balance906/reproduce.sh
mkdir -p generated
work=$(mktemp -d generated/build.XXXXXXXX)
trap 'rm -rf -- "$work"' EXIT
# The frozen upstream replay uses temporary output. Export persistent copies here.
python3 -B Balance906/inputs/Horizon/expand.py "$work/words.csv"
python3 -B export_balance.py "$work/words.csv" "$work/balance.csv"
python3 -B verify.py "$work"
for file in words.csv balance.csv; do
  mv -f "$work/$file" "generated/$file"
done
