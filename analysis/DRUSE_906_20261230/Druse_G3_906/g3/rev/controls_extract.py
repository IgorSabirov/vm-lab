"""Threshold derivation from direct NVE controls. No re-initialization or journal correction."""
import csv
from pathlib import Path
import sys
p=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'packet'
a=list(csv.DictReader((p/'controls.csv').open()))
out=[]
for st,mode in dict.fromkeys((q['stage'],q['control'])for q in a):
    rows=[q for q in a if q['stage']==st and q['control']==mode]
    for start in [1e-8,1e-4,.01,.1,.35,1.]:
        hit=next((q for q in rows if float(q['rms_x'])>start),None)
        out.append(dict(stage=st,control=mode,threshold=start,t_first_over=hit['t_back']if hit else '',rms_x=hit['rms_x']if hit else ''))
with (p/'thresholds.csv').open('w')as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
