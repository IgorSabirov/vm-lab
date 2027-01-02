#!/usr/bin/env bash
# bash restore_history.sh [tables|smoke|full] [q7|review|both] [NEW_DIR] [VM_LAB]
# Archives sit next to this file. No network access or changes to the checkout.
set -euo pipefail
unset PYTHONOPTIMIZE PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1 JOBS="${JOBS:-3}"
src=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
mode=${1:-tables}
target=${2:-q7}
case "$mode" in tables|smoke|full) ;; *) echo "Use tables, smoke or full" >&2; exit 2 ;; esac
case "$target" in q7|review|both) ;; *) echo "Use q7, review or both" >&2; exit 2 ;; esac
if [[ -n ${3:-} ]]; then mkdir -- "$3"; work=$(realpath "$3"); else work=$(mktemp -d); fi
echo "Restoring 906.2 in $work"
mkdir "$work/tmp"
export TMPDIR="$work/tmp"
restore() {
    local zip=$1 digest=$2 dest=$3
    (cd "$src"; printf '%s  %s\n' "$digest" "$zip" | sha256sum -c -)
    unzip -q "$src/$zip" -d "$dest"
}
if [[ $target != review ]]; then
    restore Q7_Memory906.zip 1bab4b397ae9e305760abcf4b8c124d72f83851bef8d358df573d813dd45bd29 "$work/Q7"
fi
if [[ $target != q7 ]]; then
    restore Hybrid906_Review.zip f82dd3b534b27df10da04289641d9bf45058f2646765d0fa778c7f042f77de1c "$work"
    (cd "$work/Hybrid906_Review"; sha256sum --quiet -c SHA256SUMS)
fi
if [[ $target == both ]]; then
    for f in "$work"/Q7/prior/*.csv; do cmp "$f" "$work/Hybrid906_Review/out/${f##*/}"; done
fi
if [[ $mode == tables ]]; then
    if [[ $target != q7 ]]; then bash "$work/Hybrid906_Review/replay.sh" tables; fi
    if [[ $target != review ]]; then bash "$work/Q7/reproduce.sh" tables; fi
    exit 0
fi
# Use the original kit from PR 333 and the five Grok sources at 93cc5f23.
repo=${4:-$(git -C "$src" rev-parse --show-toplevel 2>/dev/null || echo "$src")}
kitpath=analysis/R130_UNIFIED_906_20270101/joint/snapshot/Hybrid906_2.zip
kit="$repo/$kitpath"
if [[ -f "$src/../snapshot/Hybrid906_2.zip" ]]; then kit="$src/../snapshot/Hybrid906_2.zip"; fi
if [[ -f "$src/Hybrid906_2.zip" ]]; then kit="$src/Hybrid906_2.zip"; fi
if [[ $target != q7 ]]; then
    grok=analysis/R130_MECHANISMS_906_20270102
    mkdir -p "$work/upstream/$grok" "$work/upstream/${kitpath%/*}"
    cp "$kit" "$work/upstream/$kitpath"
    donor="$src/grok"
    if [[ -n ${4:-} || ! -d "$donor" ]]; then donor="$repo/$grok"; fi
    cp "$donor/"{core.py,check.py,boundary.cc,minus_ring.cc,second.cc} "$work/upstream/$grok/"
    bash "$work/Hybrid906_Review/replay.sh" "$work/upstream" "$work/review_run" "$mode"
fi
if [[ $target != review ]]; then
    bash "$work/Q7/reproduce.sh" "$mode" "$kit" "$work/q7_run"
fi
