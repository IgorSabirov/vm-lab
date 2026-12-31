#!/usr/bin/env bash
# First optional argument names the JointWrites_906 folder for comparison with full source tables.
# Second optional argument locates a copy of Layers_906/echo/base.
# Third optional argument is an empty or new folder for the raw ledgers and output tables.
set -euo pipefail
root="$(cd "$(dirname "$0")" && pwd)"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if [[ -n ${1:-} && $1 != - ]]; then
  if [[ -d "$1/bridge/Parts_906/results" ]]; then
    (cd "$1/bridge/Parts_906/results" && sha256sum --quiet -c "$root/in/trace.sha256")
  else
    echo 'Original micro tables not present. Running on the included extracts.' >&2
  fi
fi
base=${2:-}
if [[ -z "$base" || $base == - ]]; then
  for x in "$root" "$root/.." "$root/../.." "$root/../../.." "$root/../../../.."; do
    for p in "$x"/{,analysis/}R131_LAYERS_906_20261230/Layers_906/echo/base; do
      if [[ -f "$p/profile.cpp" ]]; then base="$p"; break 2; fi
    done
  done
fi
test -f "$base/profile.cpp" || { echo 'Missing Layers_906/echo/base. Pass its path as the second argument.' >&2; exit 1; }
out="${3:-$root/build}"
mkdir -p "$out"; out="$(realpath "$out")"
if [[ -n "$(ls -A "$out")" ]]; then echo "Use a fresh output directory: $out" >&2; exit 1; fi
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
(cd "$base"; awk '{print $2}' "$root/in/base.sha256" | xargs cp --parents -t "$tmp")
cd "$tmp"
sha256sum --quiet -c "$root/in/base.sha256"
bash build.sh
PYTHONPATH="$tmp" python3 "$root/experiment.py" "$out"
python3 "$root/compact.py" "$out"
python3 "$root/check.py" "$out"
