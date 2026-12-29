from pathlib import Path
from collections import Counter
from fractions import Fraction as F
import sys,csv,itertools
import Hybrid_906 as h
if not __debug__:raise RuntimeError("assertions required")
out=Path(sys.argv[1])
def rows(name):
 with (out/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def save(name,head,values):
 with (out/(name+'.csv')).open('w',newline='')as f:
  w=csv.writer(f,lineterminator='\n')
  w.writerow(head.split());w.writerows(values)
rays=rows('rays')
scan=rows('scan')
assert len(rays)==len(set(v['word'] for v in rays))
def high(w):
 if not(set(w)<=set('048') and '4'in w and '8'in w):return False
 loc=[i for i,c in enumerate(w)if c!='0']
 return all((j-i)%2==1 for i,j in zip(loc,loc[1:]+[loc[0]+len(w)]))
def cyclic(w):return min(w[i:]+w[:i]for i in range(len(w)))
counts=Counter()
for t in rays:
 w=t['word'];counts[len(w),t['kind']]+=1
 a=h.named(tuple(int(i,16)for i in w))
 z=a
 for j in range(1,int(t['forward_first'])+1):
  y=h.step(z)
  assert h.equal(y,h.step(z,False))==(j<int(t['forward_first']))
  assert h.equal(h.undo(y),z)
  z=y
 z=a
 for j in range(7):
  assert all(not (m&5 and m&10)for u,m in z)
  assert high(h.hx(z))==((j%2==0)==(t['kind']=='H'))
  y=h.undo(z);assert h.equal(y,h.undo(z,False))
  assert h.equal(h.step(y),z)and len(y)>=len(z)
  z=y
A=[2,2];B=[3,2,4];L=[2,1]
ans=[]
for n in range(1,65):
 if n>=2:
  A.append(2*A[-1]+A[-2]);L.append(L[-1]+L[-2])
 if n>=3:B.append(2*B[-1]+B[-3])
 H=A[n]+1+(-1)**n-2*L[n]
 W=B[n]+1+(-1)**n-2*L[n]
 R=H+W
 mixed=16**n-2*4**n+1
 rate=F(R,mixed)
 ans.append([n,mixed,H,W,R,mixed-R,str(rate),format(float(rate),'.12g')])
 if n<=8:
  a=scan[n-1];assert int(a['n'])==n
  assert (mixed,H,W,R)==tuple(int(a[s])for s in ['mixed','back_high','back_low','back_total'])
  assert (H,W)==(counts[n,'H'],counts[n,'L'])
save('counts','n mixed H L total remaining fraction fraction_decimal',ans)
def totient(n):
 from math import gcd
 return sum(gcd(n,j)==1 for j in range(1,n+1))
def rotclasses(n,k):
 q=sum(totient(n//d)*ans[d-1][k]for d in range(1,n+1)if n%d==0)
 assert q%n==0
 return q//n
neck=[]
for n in range(1,65):
 m,r=[rotclasses(n,k)for k in (1,4)]
 if n<=8:assert r==len({cyclic(t['word'])for t in rays if len(t['word'])==n})
 neck.append([n,m,r,m-r,str(F(r,m)),format(float(F(r,m)),'.12g')])
save('rotations','n mixed ray remaining fraction fraction_decimal',neck)
print('Verified both directions for all',len(rays),'ray words of lengths 1..8. Formulae through 64.')
