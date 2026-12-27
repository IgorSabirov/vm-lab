"""R130: all natural graph operations, counts, ordering and local interventions.
Usage: python3 -B run.py PATH_TO_Necessity_Color_906 OUTPUT_DIR
"""
import csv,sys
from collections import Counter
from itertools import product
from pathlib import Path
assert __debug__
base=Path(sys.argv[1])
dest=Path(sys.argv[2]);dest.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(base/'code'))
import core as c
import r130_reference as R
E=(1,-1)
def save(name,cols,rows):
 with (dest/(name+'.csv')).open('w',newline='')as f:
  o=csv.writer(f,lineterminator='\n');o.writerow(cols.split());o.writerows(rows)
def part(rows,k):
 groups={}
 for x in sorted(set(a[k]for a,b in rows)):
  sign=tuple(b for a,b in sorted(rows)if a[k]==x)
  groups.setdefault(sign,[]).append(x)
 return '|'.join(''.join(format(i,'X')for i in g)for g in groups.values())
def local():
 out=[];entries=[];labs=[]
 for r in range(1,3):
  for x in product(range(16),repeat=r):
   y=R.interact(R.named(x+(0,)),E);m=R.word(y)[:-1]
   assert R.word(y)[-1]==0
   score=int(len(m)==1)if r==2 else int(len(m)==2)
   ports=tuple(i for b in x for i in (b&5,b&10))
   out.append((r,c.fmt(x),c.fmt(m),score))
   entries.append((ports,score))
  data=[v for v in entries if len(v[0])==2*r]
  for i in range(2*r):labs.append((r,i,part(data,i)))
  if r==2:
   for k in [(1,2),(8,4)]:
    i,j=(0,3)if k==(1,2)else(1,2)
    im=[v for v in data if (v[0][i],v[0][j])==k]
    assert len(im)==16
    for i in range(4):labs.append((c.fmt(k),i,part(im,i)))
 save('operations','width word result event',out)
 save('port_partition','context position classes',labs);print(labs,flush=True)
def tag(w):return tuple(((a,index)if a else None,(b,index)if b else None)for index,u in enumerate(w)for a,b in [(u&5,u&10)])
def raw(z):return tuple(sum(x[0] for x in p if x)for p in z)
def Q(z,d):return tuple((a[0],b[1])for a,b in zip(z,c.rot(z,1)))if d==-1 else tuple((b[0],a[1])for a,b in zip(z,c.rot(z,1)))
def I(z):
 out=[];w=raw(z)
 for i,x in enumerate(w):
  if (w[i-1],x)in((1,2),(8,4)):continue
  a,b=z[i];p,q=z[(i+1)%len(w)]
  y=w[(i+1)%len(w)]
  if (x,y)==(1,2):out.append((a,q))
  elif (x,y)==(8,4):out.append((p,b))
  elif x==3:out.extend(((a,None),(None,b)))
  elif x==12:out.extend(((None,b),(a,None)))
  else:out.append((a,b))
 return tuple(out)
def inspect(z):
 for i,((a,b),(p,q))in enumerate(zip(z,c.rot(z,1))):
  if a and b and (a[0],b[0])in((1,2),(4,8)):yield 1,(a,b),(None,None),i
  if a and q and a[0]==1 and q[0]==2:yield -1,(a,q),(p,b),i
  if b and p and b[0]==8 and p[0]==4:yield -1,(p,b),(a,q),i
def sequence(z,k):
 return tuple(v[k] for v in z if v[k])
def coords(z):
 return {x:i for i,ab in enumerate(z)for x in ab if x}
def intervals(z):
 for k,neutral in enumerate([5,10]):
  a=sequence(z,k)
  for i,x in enumerate(a):
   if x[0]!=neutral:continue
   ins=[]
   for y in c.rot(a,i+1):
    if y[0]==neutral:
     yield k,x,y,tuple(ins)
     break
    ins.append(y)
def gap(pos,x,y,n):return (pos[y]-pos[x])%n or n
def merged(w,i):
 v=R.interact(R.named(w),E)
 return any(t==('v',('atom',i),('atom',(i+1)%len(w)))for t,m in v)
def intervention(z,i,y):
 w=raw(z);s=coords(z)[y];m=y[0]
 assert s in(i,(i+1)%len(z))and not merged(w,i)
 v=list(w);v[s]^=m
 for h in ((1,4)if m==5 else (2,8)):
  v[s]^=h;assert not merged(v,i);v[s]^=h
 for j,u in enumerate(w):
  if j not in(i,(i+1)%len(z))and not u&m:
   v[j]|=m
   assert merged(v,i)
   return c.fmt(v),j
 raise AssertionError
def label(x):return '%X@%d'%x
def run():
 starts=list(csv.DictReader((base/'inputs/data/unmarked.csv').open()))
 tally=Counter();stats=Counter();chains=[];singular=Counter()
 for r in starts:
  w=c.read(r['ring'])
  for d in (1,-1):
   z=tag(w)
   gaps=list(intervals(z))
   ss=[c.cyclic(sequence(z,k))for k in(0,1)]
   last={};changes={}
   for t in range(8):
    before=raw(z)
    if d<0:z=Q(z,-1)
    p=coords(z);n=len(z)
    scan=list(inspect(z))
    actions={}
    for e,pair,rest,i in scan:
     if not any(rest):
      for x in pair:actions[x]=e
    v=I(z);q=coords(v);m=len(v)
    assert m-n==sum(actions.values())//2
    beyond=Q(v,1)if d>0 else v
    assert c.cyclic(raw(beyond))==(c.F if d>0 else c.inv)(before)
    for k in (0,1):assert ss[k]==c.cyclic(sequence(beyond,k))
    stats[d,'steps']+=1
    for k,a,b,ins in gaps:
     D=gap(p,a,b,n);D1=gap(q,a,b,m)
     actual=[actions[x]for x in ins if x in actions]
     assert D1-D==sum(actual)
     tally[d,k,int(a==b),len(ins),len(actual),D1-D]+=1
     if len(ins)==1 and a!=b:
      x=ins[0]
      singular[d,x[0],D1-D]+=1
      if D1!=D:changes[x]=(t,D,D1)
    for e,pair,rest,i in scan:
     if e!=-1 or sum(y is not None for y in rest)!=1:continue
     lane=0 if rest[0]else 1
     y=rest[lane];x=pair[lane]
     if y[0]not in (5,10)or x not in last:continue
     e0,t0,h0,y0,u0,s0=last[x]
     assert e0==-1 and y0==y and s0==2
     assert abs(p[x]-p[y]) in(1,n-1)
     new,j=intervention(z,i,y)
     isolated=int(changes.get(x) and changes[x][0]==t0 or False)
     chain=[r['ring'],d,t0,t,label(x),label(y),label(h0[1-lane]),label(pair[1-lane]),int(pair!=h0),isolated,c.fmt(u0),c.fmt(raw(z)),i,new,j]
     chains.append(chain)
     stats[d,'intervened']+=1
     if pair!=h0:stats[d,'fresh_partner']+=1
     if isolated:stats[d,'two_neutral_boundaries']+=1
     if isolated and pair!=h0:stats[d,'fresh_isolated']+=1
    for e,pair,rest,i in scan:
     if any(rest):continue
     for k,x in enumerate(pair):
      h=1 if x[0]in(1,8)else -1
      for j0 in range(1,n+1):
       y=z[(p[x]+h*j0)%n][k]
       if y:
        if y[0]in(5,10):
         assert ((h*(q[y]-q[x]))%m or m)==j0+e
         last[x]=(e,t,pair,y,raw(z),j0)
        else:last.pop(x,None)
        break
    z=beyond
 assert len(starts)==19798
 save('gaps','direction lane closed active events delta count',[(*k,v)for k,v in sorted(tally.items())])
 save('isolated','direction group delta count',[(*k,v)for k,v in sorted(singular.items())])
 save('chains','start direction write read active neutral original_partner current_partner changed_partner isolated pre_write pre_read edge move_control destination',chains)
 save('statistics','direction metric count',[(*k,v)for k,v in sorted(stats.items())])
 print(stats);print(singular)
 for d in (1,-1):
  for other in(0,1):
   print(min((a for a in chains if a[1]==d and a[8]==other),key=lambda a:(-a[9],a[3],a[2]),default='NA'))
if __name__=='__main__':local();run()
def small():
 probes=Counter();records=[];wcount=0
 for w in product(range(16),repeat=4):
  if c.cyclic(w)!=w:continue
  wcount+=1
  for d in (-1,1):
   zz=tag(w);z=Q(zz,-1)if d<0 else zz
   v=I(z);q=coords(v);p=coords(z)
   a=Q(v,d)
   assert c.cyclic(raw(a if d>0 else v))==(c.F if d>0 else c.inv)(w)
   b=I(a)
   assert c.cyclic(raw(Q(b,1) if d>0 else b))==(c.F if d>0 else c.inv)((c.F if d>0 else c.inv)(w))
   actions={x:e for e,pair,rest,i in inspect(z)if not any(rest)for x in pair}
   for lane,f,g,ins in intervals(z):
    if f==g or len(ins)!=1:continue
    h,=ins
    D=gap(p,f,g,len(z));new=gap(q,f,g,len(v))
    assert new-D==actions.get(h,0)
    probes[d,lane,new-D]+=1
    if new>=D:continue
    for e,pair,rest,i in inspect(a):
     if e!=-1 or pair[lane]!=h or rest[lane]not in(f,g)or rest[1-lane]:continue
     y=rest[lane]
     assert not merged(raw(a),i)
     r=list(raw(a));r[coords(a)[y]]^=y[0]; assert merged(tuple(r),i)
     records.append([c.fmt(w),d,lane,D,new,c.fmt(raw(z)),c.fmt(raw(a)),i,c.fmt(r)])
 assert wcount==16456
 print('all 4-vertex rings',wcount,probes,Counter(a[1]for a in records))
 save('four_counts','direction lane delta records',[(*k,v)for k,v in sorted(probes.items())])
 save('four','start direction lane D0 D1 pre_write pre_read edge delete_control',records)
if __name__=='__main__':small()
