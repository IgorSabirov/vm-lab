"""Finite certificates extending the four stamped inputs to every even or odd tail."""
import dense
from record import get
from pathlib import Path
import csv,sys
patterns={'1222':['E14A','E41A','E104A','E401A'],'2222':['F100E','F400B','F1000E','F4000B']}
O=(0,None,None)
def anchor(w):
 i=next(i for i,z in enumerate(w)if z[1]==0)
 return w[i:]+w[:i]
def spin(w,s):
 return anchor(w if s>0 else w[::-1])
def gap(a,b):
 # at least two actual zeros in the base, with two extra there in b
 assert len(a)+2==len(b)
 z=[j for j in range(1,len(a))if a[j-1]==a[j]==O and b==a[:j]+[O,O]+a[j:]]
 assert z,(a,b)
 return z[0]
def grow(w,sign,rule,steps):
 dense.law=rule;u=dense.parse(w)
 states=[anchor(u)];events=[]
 for t in range(steps):
  if rule=='R':
   dense.law='G'
   if sign>0:z,u=u,dense.L(dense.Q(u,1),1)
   else:z=u=dense.Q(dense.L(u,-1),-1)
  else:z,u=dense.step(u,sign)
  e,x,b=get(z,sign,t)
  events.append(x[0]+2*b[0] if rule=='R' else int((0,0)in e))
  states.append(anchor(u))
 return states,events
def certify(p,n,m,s,r):
 a,e=grow(p.ljust(n,'0'),s,r,n)
 b,f=grow(p.ljust(n+2,'0'),s,r,n+2)
 if r=='V' and s<0:
  dense.law='V'
  for i in range(m):
   gap(a[i],b[i])
   u,_=dense.step(a[i],s)
   if (3,0,1) in u:
    assert not any(e) and not any(f)
    return ('trap',i,'')
 for i in range(m+1):gap(a[i],b[i])
 for i in range(m,n):gap(a[i],b[i+2])
 if r=='R':assert e[:m]+e[m:]==f[:m]+f[m+2:]
 else:assert e[:m]+[0,0]+e[m:]==f
 # Rotate to the first A in cyclic order traversed in direction s,
 # so all A precede all B, and the gap extension starts just before the A block.
 x,y,z=[spin(w,s)for w in (a[m],b[m],b[m+2])]
 idx=next(i for i,v in enumerate(x) if v[2]!=None)
 j=next(i for i in range(idx+1,idx+len(x)+1) if x[i%len(x)][1]!=None)%len(x)
 def rot(w):
  t=w.index(x[j]);return w[t:]+w[:t]
 x,y,z=map(rot,(x,y,z))
 aa=max(i for i,v in enumerate(x)if v[1]!=None)
 bs=min(i for i,v in enumerate(x)if v[2]!=None)
 bb=max(i for i,v in enumerate(x)if v[2]!=None)
 assert aa+2<bs and bb+2<len(x)
 assert y==x+[O,O] and z==x[:bs]+[O,O]+x[bs:]
 return (bs-aa-1,len(x)-1-bb,''.join('%X'%k[0]for k in x))
def check(out):
 rows=[]
 for n in [19,20]:
  for load,ps in patterns.items():
   for p in ps:
    for s in [1,-1]:
     for r in 'FGYSVXR':
      rows.append([n,load,p,s,r,*certify(p,n,9,s,r)])
 with open(out/'extension.csv','w')as f:
  t=csv.writer(f,lineterminator='\n')
  t.writerow('N load prefix sign law after_A_gap_or_trap after_B_gap_or_time cut'.split())
  t.writerows(rows)
 case=[]
 for load,ps in patterns.items():
  for n in range(5 if load=='1222' else 7,23):
   for s in (1,-1):
    for r in 'FGYSVXR':
     logs=[]
     for k,p in enumerate(ps):
      a,e=grow(p.ljust(n,'0'),s,r,n)
      val=''.join(map(str,e));logs.append(val)
      case.append([n,load,s,r,k//2,k%2,p.ljust(n,'0'),val])
      if r=='G':
       bit=(k//2)^(k%2)^int(s<0 and load=='2222') if n%2 else int(k==(0 if s<0 and load=='2222' else 2))
       expected=[0]*n
       expected[0]=int(s>0)
       expected[n-1 if n%2 else n-2]=bit
       assert expected==e
     if r=='R':
      assert logs[0]==logs[1] and logs[2]==logs[3]
      if n%2:assert logs[0]!=logs[2]
     elif r!='G':assert len(set(logs))==1
 with open(out/'families.csv','w')as f:
  t=csv.writer(f,lineterminator='\n')
  t.writerow('N load sign law u v word register'.split())
  t.writerows(case)
 print(len(rows),'extension checks and',len(case),'explicit branches')
if __name__=='__main__':
 assert __debug__
 check(Path(sys.argv[1]))
