import csv,sys,collections
from pathlib import Path
w=collections.defaultdict(set)
norm=lambda w:min(w[i:]+w[:i] for i in range(len(w)))
with (Path(sys.argv[1])/'JointWrites_906/allcol/actual_paths.csv').open() as f:
 for r in csv.DictReader(f):
    if r['dir']=='-1' and 0<=int(r['minimum'])<=3:w[norm(r['other'])].add(norm(r['preI']))
A=[(k,*sorted(s)) for k,s in w.items() if len(s)>1]
assert len(A)==160 and all(len(r)==3 for r in A)
for row in sorted(A):print(*row)
