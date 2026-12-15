import csv,sys
from pathlib import Path
res=Path(sys.argv[1])
a=list(csv.DictReader((res/'late.csv').open()))
assert len(a)==2016
def key(r):
 return tuple(int(r[k]) for k in ['n','g0','e0','gw','ew'])
d={key(r):r for r in a if r['sign']=='1'}
cnt=0
for r in csv.DictReader((res/'fiber.csv').open()):
 n=int(r['n']);z=d[(n,)+tuple((1 if r[k][0]=='+' else -1) for k in ['G0','E0','Gw','Ew'])]
 assert int(z['exact'])==int(r['final_equal_target'])
 assert r['ever_both_necessary']=='1'
 assert int(z['mask_size'])==len(r['eventual_register'].split())
 assert set(r['immediate'].split())=={str(v) for v,t in [(0,'t0'),(n//2,'tw')] if z[t]=='0'}
 cnt+=1
assert cnt==240
print('D extended: 2016 cases; 240 shared rows match.')
