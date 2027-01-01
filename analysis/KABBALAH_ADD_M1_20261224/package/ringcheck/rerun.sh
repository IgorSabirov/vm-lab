#!/usr/bin/env bash
set -eu -o pipefail
base=$(cd "$(dirname "$0")" && pwd)
inputs=$(cd "${2:-$base/../inputs}" && pwd)
out=${1:-$(mktemp -d)}
mkdir -p "$out"
out=$(cd "$out" && pwd)
test -z "$(ls -A "$out")" || { echo 'Choose an empty output directory' >&2; exit 2; }
start=$(date +%s)
trap 'rc=$?; echo "elapsed_s=$(( $(date +%s)-start )) exit_code=$rc" >> "$out/replay.log"' EXIT
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
(
  date -u +%FT%TZ
  python3 -V; g++ --version | head -1
  cd "$inputs"
  sha256sum -c - <<'HASH'
316cc8a094017ea88eae14c4f6d3f3b4cfa7d1481f7d6a9fd2387ccbce41b8bd  ADD_Hidden.zip
f3ea4691cd778562d44bccaa6a57fb33f5fdb6ed328335deaea27b79a6b1ff40  ADD_Restart.zip
HASH
  python3 -m zipfile -e ADD_Hidden.zip "$out"
  cmp ADD_Restart.zip "$out/ADD_Hidden/input/ADD_Restart.zip"
  cd "$out/ADD_Hidden"
  echo 'bash reproduce.sh --analysis ../repeat'
  bash reproduce.sh --analysis ../repeat
  echo 'python3 independent.py <repeat/results> <output>'
  python3 "$base/independent.py" "$out/repeat/results" "$out"
) 2>&1 | tee "$out/replay.log"
