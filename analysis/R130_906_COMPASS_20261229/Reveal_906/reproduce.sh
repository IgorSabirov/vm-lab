#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
test ! -e "${1:?new output directory outside this package}"
mkdir -p "$1"
out=$(cd "$1" && pwd -P)
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
export PYTHONHASHSEED=163
(
 cd pairs
 python3 -B pulse.py "$out/pairs"
 python3 -B witness.py "$out/pairs"
 python3 -B periodic.py "$out/pairs"
 diff -qr data "$out/pairs"
) >"$out/pairs.log" 2>&1 &
pairjob=$!
(
 python3 -B code/reach.py "$out/main"
 python3 -B code/check.py "$out/main"
 diff -qr checks/main "$out/main"
) >"$out/main.log" 2>&1 &
mainjob=$!
(
 cd forever
 python3 -B prove.py "$out/forever"
 diff -qr results "$out/forever"
) >"$out/forever.log" 2>&1 &
proofjob=$!
(
 cd graph
 python3 -B blind.py "$out/graph"
 diff -qr data "$out/graph"
) >"$out/graph.log" 2>&1
wait "$proofjob"
wait "$mainjob"
wait "$pairjob"
printf "%s\n" 'All four result directories are byte-for-byte identical.'
