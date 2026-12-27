#!/usr/bin/env bash
# Identical cosmologies across three CLASS discretizations, no refitting.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
LIKELIHOOD="$root/likelihood"
G="$OUT/grid"
mkdir "$G"
python - "$PROF" "$G" <<'PY'
import csv,sys
from pathlib import Path
rows=[r for r in csv.DictReader(open(sys.argv[1])) if r['CLASS_grid']=='fine' and 'SimAll' not in r['data']]
assert len(rows)==3
for grid in ['archive','fine']:
    with open(Path(sys.argv[2])/(grid+'.csv'),'w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader()
        for row in rows:w.writerow(dict(row,CLASS_grid=grid))
PY
python "$root/code/replay.py" "$CLASS" "$G/archive.csv" "$G" --workers 1
python "$root/code/replay.py" "$CLASS" "$G/fine.csv" "$G" --grid finer --workers 1
python "$LIKELIHOOD/evaluate.py" "$G" "$G/archive.csv" "$G/g0" --comparison-only --subset
python "$LIKELIHOOD/evaluate.py" "$G" "$G/fine.csv" "$G/g2" --finer --subset
python - "$G" <<'PY'
import csv,sys
from pathlib import Path
G=Path(sys.argv[1])
trip=[]
for i,source in enumerate([G/'g0',G.parent/'likelihood',G/'g2']):
    u=[r for r in csv.DictReader((source/'likelihood.csv').open()) if r['mode']=='noee' and (i!=1 or r['grid']=='fine')]
    assert len(u)==3
    for row in u:trip.append({k:row[k] for k in ['case','grid','Planck','ACT','DESI','sum','delta_chi2']})
with (G/'compare.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(trip[0]));w.writeheader();w.writerows(trip)
PY
