#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
out="${1:-$(mktemp -d)}"
echo "$out"
[[ $out = /* ]]
if [[ ! -d $out ]]; then mkdir "$out";fi
[[ -z $(ls -A "$out") ]]
case "${2:-all}" in
 all) branch="q7 ring relay mechanics";;
 q7|relay|ring|mechanics) branch="$2";;
 *) exit 2;;
esac
for item in $branch; do
    echo "$item"
    date -u
    case $item in
      q7) bash q7/reproduce.sh "$out/q7" ;;
      ring) bash ring/reproduce.sh ;;
      relay) bash relay/reproduce.sh "$out/relay" ;;
      mechanics) cp -r mechanics "$out/mechanics"; sh "$out/mechanics/run.sh";;
    esac
    date -u
done
