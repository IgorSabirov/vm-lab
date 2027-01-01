#!/bin/bash
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
cp -R m1_symmetry "$scratch/"
rm -r "$scratch"/m1_symmetry/results
mkdir -p "$scratch"/m1_symmetry/results
bash "$scratch/m1_symmetry/run.sh"
diff -qr m1_symmetry/results "$scratch/m1_symmetry/results"
echo "All m1_symmetry tables match."
