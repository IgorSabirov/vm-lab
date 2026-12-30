import itertools,sys
from pathlib import Path
target=Path(sys.argv[1])
def words(n,p):
 for ia in itertools.combinations(range(n),p):
  for ib in itertools.combinations(range(n),p):
   for c in itertools.product((1,4,5),repeat=2*p):
    w=[0]*n
    for j,(a,b) in enumerate(zip(ia,ib)):
     w[a]|=c[j];w[b]|=2*c[p+j]
    yield ''.join('%X'%t for t in w)
with (target/'starts.txt').open('w') as f:
 for n in range(3,6):
  for p in (2,3):
   for w in words(n,p):
    if w[0]<w[1]:print(w,w[1]+w[0]+w[2:],p,file=f)
