"""Exact affine growth proof and upper bounds on all admissible colourings."""
import dense, induct as I
import json, itertools
from pathlib import Path
I.setlaw('G')
H='10D00405'
X,Y=[H+c+'040' for c in 'BF']
U,V=[H+c+'0100' for c in '37']
forward=[x+'A'+y+'14241' for x,y in itertools.product('14', repeat=2)]
backward=[H+c+'040' for c in 'BEF']
def mark(z,s):
 N,X,C=z
 out=1 if s==1 else 2
 ret=[]
 for i in range(6):
  for j in (6,7):
   if C[i]!=C[j] or C[i]==3:continue
   l,r=(i,j) if C[i]==out else (j,i)
   if X[i]==X[j]:ret.append((i,j,1,C[i]))
   elif X[i]not in X[6:] and X[j]not in X[:6] and I.mod(X[r]-X[l],N)==1:ret.append((i,j,-1,C[i]))
 return ret
def gaps(z):
 # For the before-I geometry. Each positive gap is followed by a run
 # whose total A and B counts are unchanged by I.
 n,x,c=z
 ids=sorted(range(8),key=x.__getitem__)
 split=[]
 for j,i in enumerate(ids):
  gap=x[i]-x[ids[j-1]]-1+(n if not j else 0)
  if not gap<1:split.append((j,gap))
 assert split
 rec=[]
 for k,(j,g) in enumerate(split):
  last=split[(k+1)%len(split)][0]
  group=ids[j:last] if last>j else ids[j:]+ids[:last]
  rec.append((g.a,g.b,sum(i<6 for i in group),sum(i>=6 for i in group)))
 for k in range(1,len(rec)):
  def diff(a,b):
   if a[2:]!=b[2:]:return True
   i=a[0]-b[0];j=a[1]-b[1]
   return i!=0 and i*j>=0
  assert any(diff(a,b)for a,b in zip(rec,rec[k:]+rec[:k])), (k,rec)
 return rec
def point(z):
 n,x,c=z
 return (n.a,tuple(v.a for v in x),c)
def proof(s):
 words=forward if s==1 else backward
 offset=6 if s==1 else 0
 index,steps=(32,16) if s==1 else (320,96)
 P=[];trace=[]
 for w in words:
  p,z=I.start(w,s)
  assert p==6 and len(z[2])==8
  a=z;t=0;row=[]
  for j in range(index+steps):
   if j==index: a=z;t0=t
   if j<index: row.append((z[:2],z[2][6:],mark(z,s)))
   dt,z,_=I.tick(z,p,s);t+=dt
  trace.append(row)
  cert=I.prove(a,z,steps,p,s)
  n,x,c=a
  dz=cert['delta_L'];dx=cert['delta_x']
  f=(I.Aff(n,dz),tuple(I.Aff(v,u) for v,u in zip(x,dx)),c)
  P.append(f)
  assert t-t0==cert['duration0']
 assert all(r==trace[0]for r in trace)
 assert all(v[:2]==P[0][:2] for v in P)
 assert len(set(v[2]for v in P))==len(P)
 F=P[:]
 allowed=[set((1,2,3))for _ in range(6)]
 images=[(0,1,2,3)]*6
 reached=set();splits=[];align=[];durations=[]
 for j in range(steps):
  n,x,c=F[0]
  same=mark(F[0],s)
  assert all(z[:2]==F[0][:2] and z[2][6:]==c[6:] and mark(z,s)==same for z in F)
  if same or any(v in x[6:] for v in x[:6]):
   align.append([j,gaps(F[0])])
  if same:splits.append((j,same))
  for i,b,k,col in same: reached.update((i,b))
  # After proving that all B undergo I, their colours are forced.
  # Alternative A colours may then be tested independently at fixed geometry.
  for i in range(6):
   for color in list(allowed[i]):
    cc=c[:i]+(images[i][color],)+c[i+1:]
    if mark((n,x,cc),s)!=same: allowed[i].remove(color)
  out=[I.tick(z,6,s) for z in F]
  dt=out[0][0]
  assert all(v[0]==dt for v in out)
  F=[v[1]for v in out]
  # An event-free skip only swaps isolated colours, using the parity of dt.
  if isinstance(dt,I.Aff):
   assert dt.a>=1 and dt.b%2==0
   durations.append([dt.a,dt.b])
   if dt.a%2:images=[tuple(I.S[u]for u in perm)for perm in images]
  else:
   assert dt==1
   durations.append([1,0])
   nn,xx,_=F[0]
   for i in range(6):
    pos=xx[i] if s==1 else I.mod(xx[i]+1,nn)
    perm=I.V[s] if pos in xx[6:] else I.S
    images[i]=tuple(perm[u]for u in images[i])
  for a,b in zip(P,F):
   assert all(images[i][a[2][i]]==b[2][i]for i in range(6))
 assert {6,7}<=reached
 assert set(itertools.product(*allowed))==set(z[2][:6]for z in P)
 assert all(point(z)[2]==point(u)[2]for z,u in zip(P,F))
 assert cert['kappa']=='4'
 return dict(sign=s,words=words,offset=offset,event_index=index,start_distance=offset+t0,
             position0=point(P[0])[1],n0=point(P[0])[0],growth=dz,dx=dx,
             colours=[z[2]for z in P],duration0=cert['duration0'],slope=cert['duration_slope'],
             kappa=cert['kappa'],duration_parts=durations,active=sorted(reached),actions=splits,
             gap_signatures=align,allowed_A=[sorted(a)for a in allowed],fixed_B=point(P[0])[2][6:])
if __name__=='__main__':
 import sys
 out=Path(sys.argv[1])if len(sys.argv)>1 else Path('.')
 out.mkdir(exist_ok=True,parents=True)
 data=[proof(s)for s in (1,-1)]
 (out/'formal.json').write_text(json.dumps(data,indent=2)+'\n')
 for r in data:print({k:r[k]for k in ['sign','start_distance','n0','growth','duration0','slope','active','allowed_A','fixed_B']})
