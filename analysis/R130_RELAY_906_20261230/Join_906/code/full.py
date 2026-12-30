"""Post-fit checks on the candidate returned by observations and on the smallest countermodel."""
import sys,csv
from pathlib import Path
from collections import Counter,defaultdict
from math import prod
from fractions import Fraction
from functools import lru_cache
assert __debug__
def rows(f):
 with open(f) as h:return list(csv.DictReader(h))
def parse(w):return tuple(int(i,16) for i in w)
def perms(q):
 assert sorted(q)==list(range(16))
 return (tuple(q.index(i) for i in range(16)),None,q)
def load():
 return parse(Path(sys.argv[1]).read_text().strip())
def rot(w):return [w[i:]+w[:i]for i in range(len(w))]
def mirror(w):return tuple(((x&5)<<1)|((x&10)>>1)for x in w[::-1])
def canon(w):return min(rot(w)+rot(mirror(w)))
def I(w):
 pairs={(1,2),(8,4)}
 if (w[-1],w[0]) in pairs:w=w[-1:]+w[:-1]
 h=[];i=0
 while i<len(w):
  z=w[i]
  if z==3:h.extend([1,2])
  elif z==12:h.extend([8,4])
  elif w[i:i+2] in pairs:i+=1;h.append(w[i]|z)
  else:h.append(z)
  i+=1
 return tuple(h)
def step(w,law,s):
 if s>0:
  u=I(w)
  return tuple(law[2][(x&10)|(y&5)] for x,y in zip(u,u[1:]+u[:1]))
 h=tuple(law[0][x]for x in w)
 return I(tuple((x&5)|(y&10) for x,y in zip(h,h[1:]+h[:1])))
@lru_cache(None)
def power(n):return n**n
def key(w):
 n=len(w)
 v=w+w
 den=prod(map(power,Counter(x&10 for x in w).values()))*prod(map(power,Counter(x&5 for x in w).values()))
 nums=[]
 for d in range(n):
  c=Counter((v[i+d]&5)|(x&10) for i,x in enumerate(w))
  nums.append(str(Fraction(power(n)*prod(map(power,c.values())),den)))
 return ' '.join(nums)
def validate():
 law=perms(load())
 obs=[r['rational_powers']for r in rows('inputs/G_profiles.csv')]
 seeds=rows('inputs/G_histories.csv')
 assert len(seeds)==27783
 cnt=0
 for r in seeds:
  w=parse(r['mask'])
  assert key(w)==obs[int(r['t+0'])];cnt+=1
  for d,m in [(-1,6),(1,8)]:
   u=w
   for t in range(1,m+1):
    u=step(u,law,d);assert key(u)==obs[int(r[f't{t*d:+d}'])];cnt+=1
 print('All',cnt,'stored profiles agree, including reverse and held-out times.')
validate()
