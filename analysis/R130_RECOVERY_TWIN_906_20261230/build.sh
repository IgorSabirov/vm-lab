#!/usr/bin/env bash
# Build each package in a fresh directory, even on a checkout containing all data.
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C.UTF-8 PYTHONUTF8=1 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
unset PYTHONOPTIMIZE
case "$1" in Recovery|Opinion|Twin) name=${1}_906 ;; *) exit 2 ;; esac
dest=$(realpath -m "$2")
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
task=${1,,}
mkdir "$work/$name"
tar -C "$name" -cf - -T "$PWD/$task.keep" | tar -C "$work/$name" -xf -
cp "$task.sh" "$work/"
echo "$name  $(wc -l < "$task.keep") source files  OMP_NUM_THREADS=$OMP_NUM_THREADS"
(
  cd "$work/$name"
  time bash "../$task.sh"
)
python3 -B repack906.py "$work/$name" "$dest"
