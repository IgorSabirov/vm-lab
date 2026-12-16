#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
sha256sum -c plan.sha256
work="$(mktemp -d)"
trap 'rm -rf -- "$work"' EXIT
python3 inputs/Mirror666.py > "$work/previous.log"
cmp "$work/previous.log" runs/previous.log
python3 check666.py "inputs/Вакуум два.txt" "$work/tables" > "$work/current.txt"
cmp "$work/current.txt" runs/output.txt
diff -qr runs/data "$work/tables"
echo "All checks passed."
