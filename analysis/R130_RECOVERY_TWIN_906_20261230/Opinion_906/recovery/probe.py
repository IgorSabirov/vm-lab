"""Anonymous one-shot probes, Python 3.10+, no third-party modules."""
import csv,itertools,json,sys
from pathlib import Path
import dense as d
d.law='G'
assert __debug__
OUT=Path(sys.argv[1] if len(sys.argv)>1 else '.')
OUT.mkdir(exist_ok=True,parents=True)
AB=['01020B15130B1544201911','01020B15430B1514201911']
silent=['18001A','1A0018']
def word(z):return ''.join('%X'%m for m,a,b in z)
def occ(z):return ''.join(str(int(bool(m&5))+2*bool(m&10))for m,a,b in z)
def rot(z,i):return z[i:]+z[:i]
def same(z,y):
 return len(z)==len(y) and any(rot(z,k)==y for k in range(len(z)))
def marks(z):
 g=occ(z)
 return [i for i in range(len(z)) if rot(g,i)[:3] in ('120','210')]
def delta(z):
 x=z[:]
 for i in marks(z):
  j=(i+1)%len(z);x[i],x[j]=x[j],x[i]
 assert marks(x)==marks(z)
 return x
def alt(z,kind):
 # One-shot on the stated domain. The anchor is the centre of 013,
 # outside the eight affected sites. It survives on the selected inputs.
 g=occ(z);i,=[i for i in range(len(z))if rot(g,i)[:3]=='013']
 start=(i-8)%len(z)
 p={'old':[5,7,1,2,3,4,6,0],'both':[6,7,1,2,3,4,5,0]}[kind]
 a=rot(z,start)
 x=[a[i]for i in p]+a[8:]
 x=rot(x,-start)
 assert [j for j in range(len(z))if rot(occ(x),j)[:3]=='013']==[i]
 y=rot(x,start)
 assert [y[p.index(i)]for i in range(8)]+y[8:]==a
 return x
def apply(z,k):
 if k=='none':return z
 if k=='delta':return delta(z)
 if k=='named':
  i,=[i for i,(_,a,b)in enumerate(z) if b==4]
  x=z[:];x[i-1],x[i]=x[i],x[i-1];return x
 return alt(z,k)
def rename(z,j):return [(m,a,(b+j)%6 if b is not None else None)for m,a,b in z]
def clocks(z,s):
 m=[x[0] for x in z]
 c=sum(u!=None and v!=None for _,u,v in z)
 w=m.count(12 if s>0 else 3)
 h=sum((m[k-1],m[k])==((8,4) if s>0 else (1,2)) for k in range(len(m)))
 return c,c-w+h
def read(z,s):
 w,y=d.step(z,s)
 u,v=clocks(w,s)
 return (len(z),occ(z),u,v,sum((m&5)==5 for m,_,_ in z)+sum((m&10)==10 for m,_,_ in z),sum(m==7 for m,_,_ in w)),y
def compare(x,y,s,limit,case):
 first=[None]*6;n=0;start=(x,y);samples=[];peak=0
 for i in range(limit+1):
  a,X=read(x,s);b,Y=read(y,s)
  eq=[a[k]==b[k] if k!=1 else len(a[k])==len(b[k])and a[k] in b[k]+b[k]for k in range(len(a))]
  if i<=6 or i==limit:samples.append([case,s,i,word(x),word(y),*a,*b])
  for j,val in enumerate(eq):
   if not val and first[j]==None:first[j]=i
  n+=not eq[1]
  peak=max(peak,abs(len(x)-len(y)))
  if i<limit:x,y=X,Y
 if case.startswith('quiet'):assert (x,y)==start
 for i in range(limit):
  x,y=d.step(x,-s)[1],d.step(y,-s)[1]
 assert same(x,start[0])and same(y,start[1])
 return [case,s,limit,*first,n,peak],samples
def main():
 # Exhaustive structural controls of occupancy-only involution.
 n=0
 for m in range(1,8):
  for w in itertools.product('0123',repeat=m):
   z=d.parse(''.join(w)); assert delta(delta(z))==z;n+=1
 print('involution',n)
 # Simultaneous relabelling of B and rotations. Test G as a tagged action.
 tests=0
 for w in AB:
  z=d.parse(w)
  assert marks(z)==[15]
  for k in ('delta','old','both'):
   base=apply(z,k)
   for r,j in itertools.product(range(22),range(6)):
    q=rename(rot(z,r),j)
    assert apply(q,k)==rename(rot(base,r),j)
    for sign in (1,-1):
     y=apply(q,k);x=base
     for _ in range(6):
      x=d.step(x,sign)[1];y=d.step(y,sign)[1]
      assert same(rename(x,j),y)
      tests+=1
 print('covariant tagged steps',tests)
 # Named positive control leaks a B-label under cyclic relabelling.
 for w in AB:
  z=d.parse(w)
  assert apply(z,'named')==delta(z)
  x=apply(z,'named');y=apply(rename(z,1),'named')
  assert occ(x)not in occ(y)*2
 assert AB[0] not in 2*AB[1] and silent[0] not in 2*silent[1]
 rows=[];prefix=[]
 for k in ('none','delta','old','both'):
  for s in (1,-1):
   x,y=[apply(d.parse(w),k)for w in AB]
   if k=='old':assert [word(x),word(y)]==['01020B151420B154301911','01020B154120B154301911']
   if k=='both':assert [word(x),word(y)]==['01020B151420B154301911','01020B154420B151301911']
   a,b=compare(x,y,s,512,k)
   if k=='delta':assert a[3:5]==[1,1]
   rows.append(a);prefix.extend(b)
 for k,T in [('none',6),('delta',18)]:
  x,y=[apply(d.parse(w),k)for w in silent]
  assert marks(x)==marks(y)==[0]
  for s in (1,-1):
   a,b=compare(x,y,s,T,'quiet_'+k)
   assert a[3:7]==[None]*4
   rows.append(a);prefix.extend(b)
 # Optional detector that uses colours; the overlap in occupancy does not imply relabelling.
 for fn,hd,data in [('contrast','test sign last first_length first_geometry first_T first_J first_N3 first_count7 unequal_geometry max_length_gap',rows),('prefix','test sign t X Y Lx Gx Tx Jx N3x count7x Ly Gy Ty Jy N3y count7y',prefix)]:
  with (OUT/(fn+'.csv')).open('w',newline='')as f:
   w=csv.writer(f,lineterminator='\n');w.writerow(hd.split());w.writerows(data)
if __name__=='__main__':main()
