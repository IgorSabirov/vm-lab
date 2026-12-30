# Cross-check the symmetry class used in the old M1 reference.
import csv
from itertools import product
from verify import parse
def orbit(w):
    x=''.join(str(c)for p in parse(w)for c in p)
    return min(''.join(x[(s*i+j)%6]for i in range(6))for s,j in product([1,-1],[0,3]))
f=list(csv.DictReader(open('inputs/m1.csv')))
for r in f:assert r['orbit']==orbit(r['seed'])
for s in ['1','-1']:
    v=[r for r in f if r['ray']==s];assert len(v)==36
    for r,u in product(v,v):
        assert (r['orbit']==u['orbit'])==(abs(float(r['direct_s'])-float(u['direct_s']))<1e-11)
print('M orbit OK')
