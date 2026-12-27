#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
export t=Triple_906
o="$tmp/data"
mkdir -p "$o"/{cycles,loop,repeat,rect{4,5,8},sq{4,5,8},large{4,5,8}} "$tmp/base/data"
cp -r "$t"/base/{code,inputs} "$tmp/base/"
echo "Begin $(date -Iseconds)"
jobs=()
for task in turn_arrow gap_goal gate_rho;do
 ( python3 -B "$task/run.py" "$t" "$tmp/$task"
 if [[ $task == gap_goal ]];then python3 -B gap_goal/check.py "$t" "$tmp/$task";fi
 diff -qr "$task/data" "$tmp/$task"; echo "$task PASS" ) & jobs+=($!)
done
( b="$tmp/base"
  python3 -B "$b/code/named_run.py" "$b/inputs" "$b/data"
  cmp <(gzip -dc "$t/base/data/named.csv.gz") <(gzip -dc "$b/data/named.csv.gz")
  python3 -B "$b/code/check_data.py" "$b/data"
  echo "R130 source PASS" ) & jobs+=($!)
( python3 -B "$tmp/base/code/films.py" "$tmp/base/data"
  cmp <(gzip -dc "$t/base/data/fields.csv.gz") <(gzip -dc "$tmp/base/data/fields.csv.gz")
  echo "V source PASS" ) & jobs+=($!)
( python3 -B code/earlier.py "$t" "$o/ret"
  for c in cycles return horizon;do g++ -std=c++17 -O3 "code/$c.cpp" -o "$tmp/$c";done
  "$tmp/cycles" "$o/cycles"
  "$tmp/return" "$o/loop"
  "$tmp/horizon" "$o/repeat"
  echo "small V PASS" ) & jobs+=($!)
for c in scope extended;do g++ -std=c++17 -O3 "code/$c.cpp" -o "$tmp/$c";done
for l in 4 5 8;do
 ( "$tmp/scope" "$o/rect$l" "$l" 4 3 12
   "$tmp/scope" "$o/sq$l" "$l" 4 4 7
   "$tmp/extended" "$o/large$l" "$l" 4 3
   cmp "$o/rect$l/input_search.csv" "$o/large$l/input_search.csv"
   echo "grid $l PASS" ) & jobs+=($!)
done
failed=0
for j in "${jobs[@]}";do wait "$j" || failed=1;done
test "$failed" = 0
python3 -B code/close.py "$t" "$o/joint"
diff -qr data "$o"
echo "Numeric tables PASS $(date -Iseconds)"
