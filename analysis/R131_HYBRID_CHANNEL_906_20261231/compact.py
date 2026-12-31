"""Lossless factorization of the R131 pre-normalization ledger."""
import csv,sys
from collections import defaultdict
from pathlib import Path
src=Path(sys.argv[1])
raw=defaultdict(list)
with open(src/'ledger.csv',newline='') as f:
    for r in csv.DictReader(f):
        if r['mode']=='raw':
            raw[tuple(r[k] for k in ('word','sign','target','ref','channel'))].append(
                tuple(r[k] for k in ('time','u_raw','total_raw','b_raw')))
with open(src/'profile_map.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n');w.writerow('word sign target ref channel profile'.split())
    ids={}
    for k,data in raw.items():w.writerow((*k,ids.setdefault(tuple(data),len(ids))))
assert len(raw)==32 and len(ids)==13
with open(src/'pre_norm.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n');w.writerow('profile time u_raw total_raw b_raw'.split())
    for data,i in ids.items():w.writerows((i,*row) for row in data)
