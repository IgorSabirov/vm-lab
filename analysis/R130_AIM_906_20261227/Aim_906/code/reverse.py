import csv,gzip,sys,itertools
from collections import defaultdict,Counter
from pathlib import Path
d=Path(sys.argv[1]);d.mkdir(exist_ok=True,parents=True)
assert __debug__
with (d/'reverse.csv').open('w') as f,(d/'block.csv').open('w') as h:
 w=csv.writer(f);z=csv.writer(h)
 w.writerow('direction start_family starts observations ambiguous max_group conflict_pairs same_previous odd components max_time_for_conflict'.split())
 z.writerow('sign family z1 age1 z2 age2 same_previous first_previous second_previous'.split())
 for s in [1,-1]:
  for name in (['Bplus'] if s==1 else ['Bminus','Bplus']):
   groups=defaultdict(list);starts=set()
   with gzip.open('Triple_906/base/data/named.csv.gz','rt') as src:
    for r in csv.DictReader(src):
     j=int(r['t'])*s
     if r[name]=='1' and j>0:
      groups[r['K'],r['C5'],r['C10']].append((r['Z'],j,r['Kprev']))
      starts.add(r['Z'])
   a=defaultdict(set);n=cycles=loop=last=0;bad=0
   for g in groups.values():
    for p,q in itertools.combinations(g,2):
     n+=1;last=max(last,p[1],q[1])
     i,j=p[-1],q[-1];a[i].add(j);a[j].add(i)
     loop+=int(i==j)
     z.writerow([s,name,*p[:2],*q[:2],int(i==j),i,j])
   c={}
   for r in a:
    if r in c: continue
    c[r]=0;queue=[r];cycles+=1
    for b in queue:
     for p in a[b]:
      if p not in c: c[p]=1-c[b];queue.append(p)
      if c[p]==c[b]:bad=1
   row=[s,name,len(starts),8*len(starts),sum(len(g)>1 for g in groups.values()),max(map(len,groups.values())),n,loop,bad,cycles,last]
   print(row);w.writerow(row)
sys.path.insert(0,"Triple_906/base/code")
import core as c
with (d/'class.csv').open('w') as fp:
 out=csv.writer(fp);out.writerow('sign family pairs_with_same_mask loops_same_mask max_greedy_colors_except_loops'.split())
 for s,name in [(1,'Bplus'),(-1,'Bminus'),(-1,'Bplus')]:
  graph=defaultdict(set);eq=0;loops=0
  for r in csv.DictReader(open(d/'block.csv')):
   if int(r['sign'])!=s or name!=r['family']:continue
   def state(z,t):
    for j in range(int(t)):z=(c.F if s==1 else c.inv)(z)
    return z
   i,j=r['first_previous'],r['second_previous']
   if state(c.read(r['z1']),r['age1'])==state(c.read(r['z2']),r['age2']):
    eq+=1;loops+=int(i==j)
   if i!=j:graph[i].add(j);graph[j].add(i)
  col={}
  for i in sorted(graph,key=lambda key:(-len(graph[key]),key)):
   col[i]=next(k for k in range(len(graph[i])+1) if all(col.get(j)!=k for j in graph[i]))
  answer=[s,name,eq,loops,1+max(col.values())];print(answer);out.writerow(answer)
for a,b in [('0A0C1712C','0C12512CA'),('050C12B2C','05C12A12C')]:
 print(a,c.fmt(c.inv(c.read(a))),b)
