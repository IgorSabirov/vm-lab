#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
if [[ -f SHA256SUMS.json ]];then python3 -B check_manifest.py verify .;fi
bash factorial/run.sh >"$work/factorial.log" || { tail -60 "$work/factorial.log";exit 1; }
tail -1 "$work/factorial.log"
bash laws/run.sh "$work/laws" >"$work/laws.log" || { tail -60 "$work/laws.log";exit 1; }
diff -qr laws/result "$work/laws"
cmp input/certificates.json "$work/laws/G_certificates.json"
cmp input/S_certificates.json "$work/laws/S_certificates.json"
for name in raw raw_cover; do
 python3 -B "ident/$name.py" input/certificates.json > "$work/$name.csv"
 cmp "ident/$name.csv" "$work/$name.csv"
done
echo "Geometric certificates, dense trajectories and infinite-time tests matched."
mkdir "$work/data"
g++ -O3 -std=c++17 emit.cpp -o "$work/emit"
"$work/emit" "$work/data"
for code in decode extra_check evaluate independent;do
 python3 -B "$code.py" "$work/data"
done
diff -qr data "$work/data"
python3 -B silent.py
python3 -B build_report.py "$work/report.html"
cmp "$work/report.html" ClockSplit_906.html
if command -v node >/dev/null;then node ui_test.js;fi
cat "$work/data/combined.csv"
echo "All numerical outcomes matched."
