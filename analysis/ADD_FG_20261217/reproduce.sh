#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname -- "$0")"
export LC_ALL=C
unset NEW_ONLY PYTHONOPTIMIZE
if [[ -e SHA256SUMS ]]; then sha256sum -c --quiet SHA256SUMS; fi
out="${1:-$(mktemp -d)}"
mkdir -p "$out"
if [[ -n "$(ls -A "$out")" ]]; then echo "Output directory must be empty" >&2; exit 1; fi
echo "Output $out"
python3 -B src/base.py "$out/base"
python3 -B src/instrument.py "$out/base" "$out/read"
python3 -B src/run_score.py "$out"
python3 -B src/independent.py "$out"
python3 -B src/summary.py "$out"
python3 -B src/finalise.py "$out"
python3 -B src/controls.py "$out"
python3 -B src/scope.py "$out"
for f in data/*;do cmp "$f" "$out/summary/$(basename "$f")"; done
echo 'All checks passed'
