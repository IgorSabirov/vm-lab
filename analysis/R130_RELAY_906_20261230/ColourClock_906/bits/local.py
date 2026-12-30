import dense, itertools
dense.law='G'
def ca(m):return (m&1)+2*int(bool(m&4))
def cb(m):return int(bool(m&2))+2*int(bool(m&8))
def mask(a,b):return '%X'%((a&1)+2*(a&2)+2*(b&1)+4*(b&2))
def seeds():
 return [''.join(mask(x,y)for x,y in zip(a,b))for a in itertools.permutations((1,2,3))for b in itertools.permutations((1,2,3))]
def angles(w):return tuple((ca(v),cb(v))for v in map(lambda x:int(x,16),w))
def row(y,s):
 e=[]
 for i,(m,a,b)in enumerate(y):
  v,j,k=y[(i+1)%len(y)]
  if a!=None and b!=None and m!=(12 if s>0 else 3):e.append((a,b,ca(m),cb(m),int(m in (3,12))))
  if s==1 and (m,v)==(8,4):e.append((j,b,2,2,-1))
  if s==-1 and (m,v)==(1,2):e.append((a,k,1,1,-1))
 return tuple(sorted(e))
def run(w,s,H):
 z=dense.parse(w);v=[]
 for t in range(H):
  y,z=dense.step(z,s);v.append(row(y,s))
 return v
if __name__=='__main__':
 for w in ('7BC','B7C'):
  for s in (1,-1):
   print(w,s)
   for t,e in enumerate(run(w,s,7)):print(t,' '.join('%d%d:%d%d[%+d]'%i for i in e))
