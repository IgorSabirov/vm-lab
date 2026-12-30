#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
mkdir -p out logs
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
( cd native; python3 certify.py; python3 native.py ) > logs/native.txt
for i in results.csv inputs.csv certificates.json; do cmp "inputs/$i" "native/$i"; done
( cd relational; python3 audit.py; python3 forward_lock.py ) > logs/relational.txt &
p1=$!
(g++ -O3 -Wall -std=c++17 src/late.cpp -o "$tmp/late"; "$tmp/late") &
p2=$!
g++ -O3 -Wall -std=c++17 src/survey.cpp -o "$tmp/survey"
"$tmp/survey" > logs/survey.txt
python3 src/single.py > logs/single.txt &
p3=$!
g++ -O3 -Wall -std=c++17 src/precheck.cpp -o "$tmp/check"
"$tmp/check"
wait "$p1"
wait "$p2"
python3 src/confirm.py > logs/confirm.txt
python3 src/roles.py > logs/roles.txt
python3 src/coincide.py > logs/coincide.txt
wait "$p3"
python3 src/masks.py > logs/masks.txt
python3 src/check.py > logs/check.txt
