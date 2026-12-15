#!/bin/sh
set -eu
dest=$(python3 -I -c 'from pathlib import Path; import sys; print(Path(sys.argv[1]).resolve())' "$1")
cd "$(dirname "$0")"
python3 -I -B check_manifest.py verify .
mkdir "$dest"
python3 -I -B code/check.py "$dest/unit" > "$dest/unit.log" 2> "$dest/unit.err"
python3 -I -B code/cycles.py "$dest/general" > "$dest/general.log" 2> "$dest/general.err"
python3 -I -B code/splice.py "$dest/splice" > "$dest/splice.log" 2> "$dest/splice.err"
for x in unit general splice
do
 diff -ru "runs/$x" "$dest/$x"
 diff -u "runs/$x.log" "$dest/$x.log"
 diff -u "runs/$x.err" "$dest/$x.err"
done
node code/compare_model.js > "$dest/js.log" 2> "$dest/js.err"
diff -u runs/js.log "$dest/js.log"
diff -u runs/js.err "$dest/js.err"
echo "All tables and numerical logs match."
