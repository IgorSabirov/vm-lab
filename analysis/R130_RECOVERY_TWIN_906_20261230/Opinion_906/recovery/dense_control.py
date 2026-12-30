"""An exact all-time counterexample whose physical colours differ."""
from probe import d,word,occ,same,rot,OUT
import csv
X,Y='EEBEBBBBBEBB','EEBEBBBBEBBB'
P,Q='EEBEBB','EEBBEB'
def kick(z):
 assert len(z)>=6
 y=z[:];w=word(z)
 ids=[i for i in range(len(z)) if rot(w,i)[:6] in (P,Q)]
 assert len(ids)==1
 for i in ids:
  a,b=(i+3)%len(z),(i+4)%len(z)
  y[a],y[b]=y[b],y[a]
 return y
def probe(z):
 # Every occupied pair is a passage and a coincidence on this invariant sector.
 a,b=d.step(z,1)
 assert all(m&5 and m&10 and m not in (3,12)for m,i,j in z)
 assert a==z==d.I(z)
 D=len(b)-len(z)
 t=tuple(sorted((i,j)for _,i,j in z))
 y2=next(int((m&6)==6) for m,i,j in z if i==2)
 c=sum((m&5)==5 for m,_,_ in z)+sum((m&10)==10 for m,_,_ in z)
 q31=sum(m==7 for m,u,v in z)
 e02=int((0,2) in t)
 return (D,occ(z),t,c,y2,q31,e02,e02^int(q31>0),e02^(q31%2))
assert len(X)==len(Y)==12 and X not in Y+Y
rows=[]
for delta in (0,1):
 x,y=d.parse(X),d.parse(Y)
 if delta:
  x,y=kick(x),kick(y)
  assert kick(x)==d.parse(X) and kick(y)==d.parse(Y)
  assert all(rot(kick(u),j)==kick(rot(u,j))for u in (x,y)for j in range(12))
 for s in (1,-1):
  u,v=x,y
  for t in range(12):
   assert probe(u)==probe(v)
   assert word(u) not in word(v)*2
   rows.append([delta,s,t,word(u),word(v),*probe(u)])
   u=d.step(u,s)[1];v=d.step(v,s)[1]
  assert (u,v)==(x,y)
with (OUT/'silent12.csv').open('w',newline='')as f:
 wr=csv.writer(f,lineterminator='\n');wr.writerow('hit sign t X Y D geometry T_and_E N3 Y2 count31 E02 XOR_any XOR_parity'.split());wr.writerows(rows)
print('coincident dense observations',len(rows))
# A different anonymous experiment on the same two starts.
# Three sites before the unique EE, exchange colour 3 and 2 on port B.
def positive(z):
 h=[i for i in range(len(z)) if rot(word(z),i)[:2]=='EE']
 i,=h
 k=(i-3)%len(z)
 y=z[:];m,a,b=y[k]
 assert m&8
 y[k]=(m^2,a,b)
 return y
after=[]
for w in (X,Y):
 z=d.parse(w);r=positive(z)
 assert positive(r)==z
 assert all(rot(r,j)==positive(rot(z,j))for j in range(12))
 after.append([word(r),len(d.step(r,1)[1])])
assert [v[-1]for v in after]==[13,12]
print('second anonymous probe',after)
# A short probe that is identical at the chosen location and on its full mask.
def short(z):
 y=z[:];w=word(z)
 i,=[i for i in range(len(z)) if rot(w,i)[:3] in ('EEB','EE9')]
 k=(i+2)%len(z)
 m,a,b=y[k];y[k]=(m^2,a,b)
 return y
u,v=[short(d.parse(w))for w in (X,Y)]
for w,r in [(X,u),(Y,v)]:
 assert short(r)==d.parse(w)
 assert all(rot(r,j)==short(rot(d.parse(w),j))for j in range(12))
rows=[]
for s in (1,-1):
 a,b=u,v
 for t in range(21):
  rows.append((s,t,word(a),word(b),len(a),len(b)))
  a,b=d.step(a,s)[1],d.step(b,s)[1]
 assert same(a,d.step(d.step(a,1)[1],-1)[1])
assert next((t,l,k)for s,t,a,b,l,k in rows if s==1 and l!=k)==(7,12,13)
with (OUT/'active12.csv').open('w',newline='') as f:
 wr=csv.writer(f,lineterminator='\n');wr.writerow('sign t X Y Lx Ly'.split());wr.writerows(rows)
