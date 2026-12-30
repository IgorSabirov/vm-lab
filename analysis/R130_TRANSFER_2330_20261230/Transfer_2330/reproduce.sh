#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
d=$(mktemp -d)
echo "Output $d"
mkdir -p "$d"/{original,even,holdout,direct,blind}
sha256sum -c FROZEN.sha256 additional.sha256 exploratory.sha256 forecasts.sha256
(cd blind && sha256sum -c first_phase.sha256)
cmp code/direct.cpp blind/direct.cpp
(cd inputs && python3 growth.py .) > "$d/original/growth.txt"
cmp inputs/growth.txt "$d/original/growth.txt"
if [[ ${1:-} == full ]]; then
  unzip -q inputs/PairClock_906.zip -d "$d"
  (cd "$d/PairClock_906" && python3 check_manifest.py verify . && bash reproduce.sh) > "$d/original/PairClock.log"
  tail -1 "$d/original/PairClock.log"
fi
python3 code/blocks.py "$d" >"$d/search.log"
python3 code/even.py "$d/even" >"$d/even.log"
python3 code/holdout.py "$d/holdout" >"$d/holdout.log"
python3 code/compare.py "$d"
for nm in cert even holdout;do diff -qr "runs/$nm" "$d/$nm";done
for nm in blocks.csv comparison.csv even.log holdout.log;do cmp "runs/$nm" "$d/$nm";done
for nm in family parity gap_even orbits;do
  python3 code/"$nm".py >"$d/$nm.log"; cmp "runs/$nm.log" "$d/$nm.log"
done
for nm in family masks;do
  python3 two_threes/"$nm".py >"$d/$nm.csv"; cmp "two_threes/$nm.csv" "$d/$nm.csv"
done
python3 extras/post.py "$d/post"
for f in "$d"/post/*.csv; do cmp "extras/$(basename "$f")" "$f"; done
g++ -O3 -std=c++17 code/contacts.cpp -o "$d/contacts"
python3 code/contacts.py "$d" "$d/contacts"
for nm in contacts.csv focus.csv;do cmp "runs/$nm" "$d/$nm";done
if [[ ${1:-} == full ]]; then
  g++ -O3 -std=c++17 code/direct.cpp -o "$d/direct_engine"
  pids=()
  for label in 2330 906 23300000000000 3000000300000000 odd even length100; do
    word=$(python3 -c 'import sys,json;w=sys.argv[1];print(json.load(open("forecasts.json")).get(w,{}).get("word",w))' "$label")
    "$d/direct_engine" "$word" 20 "$d/direct/$label" >"$d/direct/$label.csv" 2>"$d/direct/$label.log" &
    pids+=($!)
    if (( ${#pids[@]} == 4 ));then for i in "${pids[@]}";do wait "$i";done;pids=();fi
  done
  for i in "${pids[@]}";do wait "$i";done
  for f in "$d"/direct/*_{forward,reverse}.csv;do cmp "runs/direct/$(basename "$f")" "$f";done
else
  cp runs/direct/* "$d/direct/"
fi
python3 code/measure.py "$d"
for nm in fits.csv lengths.csv;do cmp "runs/$nm" "$d/$nm";done
cp blind/*.py "$d/blind/"
cp "$d/direct/2330_forward.csv" "$d/blind/run_forward.csv"
cp "$d/direct/2330_reverse.csv" "$d/blind/run_reverse.csv"
(
cd "$d/blind"
python3 steps.py run_forward.csv run_reverse.csv >events.txt
python3 certificate.py >proof_trace.txt
python3 crosscheck.py >crosscheck.txt
python3 odd.py >odd_trace.txt
)
for nm in events proof_trace crosscheck odd_trace;do cmp "blind/$nm.txt" "$d/blind/$nm.txt";done
echo "OK. The additional reverse forecast was refuted, as recorded in comparison.csv."
