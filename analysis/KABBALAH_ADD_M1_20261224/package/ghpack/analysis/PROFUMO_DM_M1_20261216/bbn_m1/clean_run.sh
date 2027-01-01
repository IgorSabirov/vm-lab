#!/usr/bin/env bash
set -euo pipefail
dest="${1:?specify new directory}"
mkdir "$dest"
cp -R inputs *.py *.cpp *.sha256 PLAN.md ADDENDUM.md replay.sh "$dest/"
cd "$dest"
bash replay.sh
