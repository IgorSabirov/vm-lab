#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 PYTHONUTF8=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONOPTIMIZE
root=$PWD
work=$(mktemp -d "$root/.rebuild.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
out="$work/reconstructed"
mkdir "$out"
sha256sum -c INPUTS.sha256
(cd Now906 && sha256sum -c SHA256SUMS)
python3 -B check_lineage.py
(
  cd Now906
  node check_ui.js
  python3 -B phase.py > "$out/phases.csv"
  python3 -B windows.py > "$out/windows.log"
  python3 -B bridge.py > "$out/bridge.log"
  for f in phases.csv windows.log bridge.log; do cmp "$f" "$out/$f"; done
)
for tool in check smallpair; do
  g++ -O3 -std=c++17 -Wno-return-type -Isource "Now906/$tool.cc" -o "$work/$tool"
  "$work/$tool" > "$out/$tool.log"
  cmp "Now906/$tool.log" "$out/$tool.log"
done
g++ -std=c++17 -O3 -Wno-return-type export.cc -o "$work/export"
(
  cd "$out"
  python3 -B "$root/Now906/verify.py" | tee verify.log
  "$work/export"
  python3 -B "$root/validate.py" | tee records.log
  cmp "$root/data/joint.csv" joint.csv
  sha256sum -c "$root/data/SHA256SUMS"
  sha256sum *.bin joint.csv phases.csv check.log smallpair.log windows.log bridge.log > SHA256SUMS
)
mkdir -p generated
for f in "$out"/*; do mv -f -- "$f" generated/; done
echo 'Now906 PASS'
