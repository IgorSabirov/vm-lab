#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
case "${1:-check}" in
  check)
    python3 -B verify.py
    ;;
  full)
    python3 -B third.py > "$work/third.log"
    python3 -B boundary.py --events "$work/counts.csv" > "$work/boundary.log"
    g++ -std=c++17 -O3 ring4.cc -o "$work/direct"
    for n in 2 3; do "$work/direct" "$n" > "$work/ring$n.log"; done
    cp ring4.log "$work/"
    python3 -B verify.py "$work"
    for f in third.log boundary.log counts.csv ring2.log ring3.log; do cmp "$f" "$work/$f"; done
    echo "Fresh exact counts and direct n=2,3 agree. Direct n=4 used the archived certificate."
    ;;
  ring4)
    g++ -std=c++17 -O3 -fopenmp ring4.cc -o "$work/direct"
    OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" "$work/direct" 4 > "$work/ring4.log"
    cmp ring4.log "$work/ring4.log"
    cat "$work/ring4.log"
    ;;
  *) echo "Use check, full or ring4" >&2; exit 2 ;;
esac
