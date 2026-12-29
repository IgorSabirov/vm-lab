#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
test ! -e "${1:?specify a new directory outside this package}"
mkdir -p "$1"
out=$(cd "$1" && pwd -P)
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
if [ "${2:-}" = full ]; then
 (cd "$out"; python3 -m zipfile -e "$OLDPWD/prior/Reveal_906.zip" .; python3 Reveal_906/check_manifest.py verify Reveal_906; cd Reveal_906; bash reproduce.sh ../old > ../replay.txt) > "$out/old.log" 2>&1 &
 oldpid=$!
fi
mkdir "$out/data"
bash rays/run.sh "$out/rays" >"$out/rays.log" &
rayspid=$!
(python3 -B classify.py "$out/data" 6 24 > "$out/classify.log"; python3 -B quotient.py "$out/data") &
classpid=$!
(cd horizon; python3 -B check.py > "$out/horizons.csv"; cmp horizons.csv "$out/horizons.csv") &
horpid=$!
(cd exact; python3 -B r3.py > "$out/max.txt"; cmp max.txt "$out/max.txt")
(cd periods; python3 -B check.py > "$out/certificate.txt"; cmp certificate.txt "$out/certificate.txt")
(cd contact; python3 -B contact.py > "$out/contact.json"; cmp result.json "$out/contact.json")
(cd lemma; python3 -B check.py > "$out/lemma.json"; cmp result.json "$out/lemma.json"; python3 -B density.py > "$out/basis.json"; cmp basis.json "$out/basis.json")
(cd cycle; python3 -B check.py "$out/cycle" > "$out/cycle.log"; diff -qr data "$out/cycle")
for t in native replica teleport; do python3 -B "$t.py" > "$out/data/$t.json"; done
wait "$rayspid"
wait "$classpid"
wait "$horpid"
diff -qr rays/data "$out/rays"
diff -qr data "$out/data"
if [ "${2:-}" = full ]; then
 wait "$oldpid"
 cmp prior/replay.txt "$out/replay.txt"
fi
echo "OK. Exact comparison of all selected outputs."
