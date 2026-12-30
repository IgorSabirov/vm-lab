"""Tick-by-tick recomputation. All starts use the unaltered G for both time orientations."""
from pathlib import Path
import csv,sys,dense,induct
assert __debug__
induct.setlaw('G')
out=Path(sys.argv[1])
def tab(name,header,values):
 with open(out/(name+'.csv'),'w')as f:
  t=csv.writer(f,lineterminator='\n');t.writerow(header.split());t.writerows(values)
def observe(y,s):
 es=[];ed=[]
 for i,(m,a,b) in enumerate(y):
  v,j,k=y[(i+1)%len(y)]
  if m in (3,12):ed.append((a,'%X'%m))
  if (m,v)in ((1,2),(8,4)):ed.append((a if a!=None else j,'%X|%X'%(m,v)))
  if a!=None and b!=None and m!=(12 if s>0 else 3):
   es.append((a,(m&1)+2*int(bool(m&4)),int(bool(m&2))+2*int(bool(m&8))))
  if s>0 and (m,v)==(8,4):es.append((j,2,2))
  if s<0 and (m,v)==(1,2):es.append((a,1,1))
 assert len(es)<=1 and len(ed)<=1
 return es,ed
def show(z):return ''.join('%X'%m for m,a,b in z)
def orient(z):
 i=next(i for i,(_,a,b)in enumerate(z)if b==0)
 return z[i:]+z[:i]
def reached(w,m,goal,flip):
 z=dense.parse(w)
 for i in range(m):z=dense.step(z,1)[1]
 r=orient(dense.parse(goal))
 if flip:r=[(m,1-a if a!=None else None,b)for m,a,b in r]
 assert orient(z)==r,(z,r)
def run(w,s,count=20,dump=False):
 z=dense.parse(w);A=sum(a!=None for m,a,b in z)
 prev={};times=[[]for i in range(A)]
 prevB=None;t=0
 while min(map(len,times))<count:
  y,q=dense.step(z,s);e,d=observe(y,s)
  assert set(a for m,a,b in y if a!=None)==set(range(A))
  assert sum(b!=None for m,a,b in y)==1
  a,c,b=e[0]if e else ('','','')
  if e:
   times[a].append(t)
   # Each carrier is propagated independently using only its own consecutive encounters.
   for p,v in ((a,c),(A,b)):
    if p in prev:
     u,k=prev[p];gap=t-u
     if s>0:
      if gap%2==0:k=(0,2,1,3)[k]
      k=(0,2,3,1)[k]
     else:
      k=(0,3,1,2)[k]
      if gap%2==0:k=(0,2,1,3)[k]
     assert k==v
    prev[p]=t,v
  if dump:
   j,f=d[0]if d else ('','')
   snapshots.append((w,s,t,show(z),show(y),len(y),a,c,b,j,f,len(q)))
   if e:events.append((w,s,t,a,c,b,len(y),t-prevB if prevB!=None else '',t-times[a][-2] if len(times[a])>1 else ''))
  if e:prevB=t
  z=q;t+=1;assert t<50000
 return times
def parse_gaps(n,s,i,count):
 if s>0:
  p=[n-1]*(2-i) if n%2 else []
  p+=[n+int(n%2==0)+2*(j//3)for j in range(count)]
 elif n%2:
  p=[n+4*(j//3)+((1,3,5)if i else (3,3,5))[j%3]for j in range(count)]
 else:
  # reverse n -> n-2 -> ... -> 4 -> 3, then use odd n=3 with exchanged labels
  p=[]
  for k in range(n,4,-2):p.extend([k-1]*2+[k-3])
  p.extend([3,3,2,2,4]if i else [3,3,2,4])
  p+=parse_gaps(3,-1,1-i,count)
 return p[:count]
snapshots=[];events=[];growth=[];checked=[]
for w in ('750','705','814','0814','201000','200100'):
 for s in (1,-1):
  run(w,s,12,True)
  r=induct.find(w,s);g,h,d=r['delta_L'],r['passages_per_pair'],r['duration_slope']
  assert g*h==d and g>0 and d>0
  growth.append((w,s,r['anchor'],g,h,d,r['kappa']))
for n in range(3,22):
 w='814'.ljust(n,'0')
 for s in (1,-1):
  for i,r in enumerate(run(w,s,42)):
   gaps=[b-a for a,b in zip(r,r[1:])]
   expected=parse_gaps(n,s,i,len(gaps))
   assert gaps==expected,(n,s,i,gaps,expected)
   checked.append((n,s,i,len(gaps),' '.join(map(str,gaps))))
reached('705',4,'0814',True)
reached('814',12,'0814',True)
reached('814',8,'705',False)
reached('201000',25,'200100',False)
for n in range(4,20,2):reached('814'.ljust(n,'0'),3*n+3,'814'.ljust(n+2,'0'),False)
tab('steps','word sign t full preI before E_with_A colourA colourB edit_A edit_input after',snapshots)
tab('events','word sign t A colourA colourB length gap_B gap_fixed_pair',events)
tab('growth','word sign anchor gain passages_per_pair duration_slope kappa',growth)
tab('gaps','length sign A intervals values',checked)
print(sum(q[3]for q in checked),'gap checks and',len(growth),'certificates')
