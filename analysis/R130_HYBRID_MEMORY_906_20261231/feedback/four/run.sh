#!/usr/bin/env bash
# bash run.sh /path/to/JointWrites_906 /path/to/recovery.csv [output-directory]
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
out="${3:-$here/generated}"
mkdir -p "$out"
python3 -B "$here/four.py" "${1:?JointWrites_906 directory}" "${2:?controller recovery.csv}" "$out/four.csv" > "$out/four.json"
cmp "$out/four.json" "$here/expected.json"
echo 'Verified 19,944 selected pairs.'
