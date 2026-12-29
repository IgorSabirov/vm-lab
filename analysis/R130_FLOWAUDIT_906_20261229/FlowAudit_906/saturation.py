"""Exact flux on the two synchronised sectors. Integrate events at the input to I."""
import csv,sys
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base/'review'))
from discover import discover
from induct import Aff,tick,start,setlaw
from orientation import events,parse,step,digits
out=Path(sys.argv[1]) if len(sys.argv)>1 else base/'data'
def check(w,s):
 setlaw('G')
 _,_,pre,a,r,g,b,d,h,kind,val=discover(w,s,'G',32768)
 p,z=start(w,s);q=len(z[1])-p
 rho=1 if s==1 else 2
 assert kind=='root' and g==rho*p*q*h
 def walk(z,n,last):
  t=0;J=0;H=0;seen=set()
  for _ in range(n):
   u,X,c=z
   holds=set();end=set();contacts=set()
   for i in range(p):
    for j in range(p,p+q):
     if X[i]==X[j]:
      assert c[i]==c[j]
      seen.add(c[i]);contacts.add((i,j))
      if c[i]==(2 if s>0 else 1):holds.add((i,j))
      if c[i]==(3 if s>0 else 2):end.add((i,j))
   assert end==last
   dt,z,m=tick(z,p,s)
   assert m[2:]==[0,0] and m[1]==len(holds)
   assert not contacts or dt==1
   e=len(contacts)-len(holds)
   assert m[0]+m[1]==rho*e+len(holds)-len(last)
   J+=e;H+=len(holds);t+=dt;last=holds
  return z,t,J,H,last,seen
 z0,t,J0,H0,start_hold,seen=walk(z,pre,set())
 assert t==a and z0[0]==len(w)+rho*J0+len(start_hold)
 z1,t,J1,H1,end_hold,seen1=walk(z0,r,start_hold)
 assert t==b and J1==p*q*h and end_hold==start_hold
 def family(z):return Aff(z[0],g),tuple(Aff(x,v-u)for x,u,v in zip(z[1],z0[1],z1[1])),z[2]
 zK,t,J,H,end,seenK=walk(family(z0),r,start_hold)
 assert zK==family(z1) and t==Aff(b,d) and J==J1 and H==H1 and end==start_hold and seen1==seenK
 assert seen|seen1==({1,2,3} if s>0 else {1,2})
 return [w,s,rho,p,q,a,r,g,b,d,h,J0,H0,len(start_hold),J,H]
def oscillation():
 for s in (1,-1):
  x=y=parse('021');J=0
  for t in range(12):
   if t in (4,8):
    assert J==t//4 and len(y)==4+int((t==8)==(s==1))
   q,y=step(y,s)
   J+=sum(v in ('merge_in','out','regular')for v in events(q,s).values())
  assert J==3 and any(y==x[i:]+x[:i]for i in range(len(x)))
if __name__=='__main__':
 oscillation()
 with (out/'saturation.csv').open('w')as f:
  o=csv.writer(f,lineterminator='\n');o.writerow('word sign rho p q anchor steps g b d h J_pre held_pre pending_at_anchor J_block held_block'.split())
  for r in csv.DictReader((base/'flowpair/data/paired.csv').open()):
   if r['cohort']!='small':o.writerow(check(r['word'],1 if r['cohort']=='VG+'else -1))
