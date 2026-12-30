#!/usr/bin/env bash
# Run from a clean Opinion_906 source directory. Rebuild every CSV from computation.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} LC_ALL=C.UTF-8
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir -p logs results comparison
compile() { g++ -std=c++17 -fopenmp -O3 "$1" -o "$tmp/$2"; }

# In the existing labelled enumeration, also record the physically distinct
# rotations at their first exact return. Leave the archived source untouched.
python3 - "$tmp/cycles.cpp" <<'PY'
from pathlib import Path
import sys
src = Path("raw/confirm/cycles.cpp").read_text()
mark = ' ofstream o("cycles.csv")'
assert src.count(mark) == 1
emit = r"""
 map<string,int> periods;
 for (const auto &entry : list) {
    string w = entry.word;
    for (size_t k=1; k<entry.word.size(); ++k)
        w = min(w,entry.word.substr(k)+entry.word.substr(0,k));
    auto [it, fresh] = periods.emplace(w,entry.p);
    assert(fresh || it->second == entry.p);
 }
 assert(periods.size()==24198);
 ofstream out("../audit/periodic.csv");
 out << "word,period\n";
 for (const auto &[word,period]: periods) out << word << ',' << period << '\n';
"""
Path(sys.argv[1]).write_text(src.replace(mark, emit+mark))
PY
g++ -Iraw/confirm -std=c++17 -fopenmp -O3 "$tmp/cycles.cpp" -o "$tmp/cycles"
(cd raw/confirm && "$tmp/cycles")
cp raw/confirm/cycles.csv census/reference.csv
cp raw/audit/periodic.csv census/periodic.csv

compile raw/confirm/all.cpp all
(cd raw/confirm && "$tmp/all")
for f in independent independent10; do
    compile "raw/audit/$f.cpp" "$f"
    "$tmp/$f" > "raw/audit/$f.csv"
done
(cd raw/audit && python3 periods.py > periods.csv)

# The archived logs/old.log and logs/replay.log preserve the original run,
# including the scheduling of concurrent commands. All other logs are regenerated.
(cd recovery
 python3 hunt.py > hunt.log
 { python3 probe.py; python3 dense_control.py; } > check.log)
(cd census
 python3 classify.py > /dev/null
 python3 refine.py
 python3 probe.py)

compile code/front.cpp front
"$tmp/front"
python3 code/active.py > logs/active.log
python3 code/isolated.py
python3 code/wait.py
python3 code/anonymous.py
python3 code/single.py
python3 code/pair.py
python3 code/cert.py > logs/cert.log
compile code/verify.cpp verify
"$tmp/verify"
python3 code/boundaries.py
python3 code/asymptotic.py > logs/full.log
"$tmp/verify" full
python3 code/boundaries.py full
python3 code/tail_counts.py
python3 code/own.py > logs/own.log
python3 code/render.py
node code/check_panel.js > logs/panel.log
python3 check_manifest.py verify .
