#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
test ! -e "${1:?fresh directory}"
mkdir -p "$1"
out=$(cd "$1" && pwd -P)
src=$PWD
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 verify.py > "$out/verify.log"
cmp verify.log "$out/verify.log"
python3 native.py > "$out/native.json"
cmp data/native.json "$out/native.json"
python3 replica.py > "$out/replica.log"
cmp replica.log "$out/replica.log"
python3 small/check.py "$out/small"
python3 small/extended.py "$out/small"
python3 backwards.py > "$out/back.log"
cmp back.log "$out/back.log"
diff -qr small/data "$out/small"
ids=()
for l in joint minus plus; do
 (
   cd "$out"
   python3 "$src/compare.py" "$l" c 111
   if [ "$l" = joint ]; then python3 "$src/longer.py" joint c 180; fi
   for i in all i j k;do python3 "$src/compare.py" "$l" "$i" 36;done
 ) > "$out/$l.log" &
 ids+=($!)
done
for l in joint minus plus short; do
 python3 second.py "$l" > "$out/second_$l.jsonl" &
 ids+=($!)
done
for pid in "${ids[@]}"; do wait "$pid"; done
for item in data/*.json*;do cmp "$item" "$out/${item#data/}"; done
echo 'All exact outputs match.'
