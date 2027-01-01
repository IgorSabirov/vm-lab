from pathlib import Path
import csv,sys
from collections import Counter
root=Path(sys.argv[1])
dec={r['code']:[r[k] for k in ('tail','switch')] for r in csv.DictReader((root/'blind/decisions.csv').open())}
groups={};p={}
with (root/'checks/paired.csv').open('w',newline='') as fo:
    inp=csv.DictReader((root/'checks/link.csv').open())
    w=csv.DictWriter(fo,fieldnames=inp.fieldnames+['tail','switch']);w.writeheader()
    for a in inp:
        def look(y):
            if y not in ('left','right'):return y
            return 'plus' if (y=='right')^int(a['flip']) else 'minus'
        a['tail'],a['switch']=map(look,dec[a['code']])
        groups.setdefault((a['block'],a['law']),Counter()).update(['N','tail_'+a['tail'],'sw_'+a['switch']])
        p[a['id']]=a
        w.writerow(a)
with (root/'checks/summary.csv').open('w',newline='') as f:
    h='N tail_plus tail_minus tail_tie tail_empty sw_plus sw_minus sw_conflict sw_none'.split()
    w=csv.writer(f);w.writerow(['block','law']+h)
    for k,v in groups.items():w.writerow([*k]+[v[kk] for kk in h])
print((root/'checks/summary.csv').read_text())
