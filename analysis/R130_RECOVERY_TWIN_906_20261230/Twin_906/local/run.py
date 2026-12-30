"""Dense controls on both rays, preserving each label through the intervention."""
from formal import X,Y,U,V,forward,backward,proof
import csv,collections,json,itertools,sys,dense
from pathlib import Path
def rot(z,i):return z[i:]+z[:i]
def encode(z):return ''.join('%X'%m for m,a,b in z)
def geom(z):return ''.join(str(int(bool(m&5))+2*bool(m&10))for m,a,b in z)
def canon(g):
 # A lexicographic representative with an occupied B at the first site.
 return min(rot(g,i)for i,c in enumerate(g)if c in '23')
def histogram(z):return collections.Counter(m for m,a,b in z)
def mults(w,k):
 return sorted(collections.Counter((w+w)[i:i+k]for i in range(len(w))).values())
def prof(w):return [mults(w,k)for k in range(1,len(w)+1)]
def anchor(z):return rot(z,next(j for j,(m,a,b)in enumerate(z)if b==0))
def labels(z):return [(a,b)for _,a,b in anchor(z)]
def observe(z):
 T=set();E=set();Y2=q13=q31=0
 for k,(m,a,b)in enumerate(z):
  if a!=None and b!=None:
   T.add((a,b))
   if m!=12:E.add((a,b))
   if a==2 and m&4 and m&2:Y2=1
   q13+=m==11;q31+=m==7
  if m==8 and z[(k+1)%len(z)][0]==4:E.add((z[(k+1)%len(z)][1],b))
 return tuple(sorted(T)),tuple(sorted(E)),Y2,int((0,2)in E),q13,q31
def Mark(m):return m in (3,7,11,15)
def pulse(z,guard=True):
 # The preceding and following markers must carry A in colour 1.
 # Checking this only uses the two adjacent marker gaps of 12 or 13.
 n=len(z);markers=[i for i,(m,a,b)in enumerate(z)if Mark(m)]
 if not markers:return z,[]
 first=markers[0]
 z=rot(z,first)
 loc=[i-first for i in markers]
 out=[];which=[]
 for j,i in enumerate(loc):
  l=loc[j-1] if j else loc[-1]-n
  h=loc[(j+1)%len(loc)] if j+1<len(loc)else n
  a=z[i:h]
  m,p,q=a[0];long=m<8
  r=4 if long else 3
  shape=[0,1,0]if long else [0,4]
  if [t for t,_,_ in a[1:r]]!=shape:
   out.extend(a);continue
  if guard:
   if i-l!=12+int(z[l%n][0]<8) or h-i!=12+int(long) or z[l%n][0]&4 or z[h%n][0]&4:
    out.extend(a);continue
  which.append(i+first)
  out.extend([(m^8,p,q),(0,None,None),(4 if long else 1,a[2][1],None)])
  if not long:out.append((0,None,None))
  out.extend(a[r:])
 # Return an arbitrary cyclic representative. Cut just before the first A label.
 return rot(out,next(k for k,(_,v,_)in enumerate(out)if v==0)),which
def seeded(pattern):
 body=''.join(X if c=='0'else Y for c in pattern)
 return dense.parse(body)
def kick(z,d):
 w,pos=pulse(z,d>1)
 assert len(pos)==1
 assert anchor(pulse(w,d>1)[0])==anchor(z)
 assert w==dense.parse(encode(w)) # Labels have not been reset.
 for k in range(len(z)):
  alt=rot(z,k)
  assert anchor(pulse(alt,d>1)[0])==anchor(w)
 for m in range(6*d):
  for q in range(2*d):
   def rename(a):
    return [(c,(i+m)%(6*d)if i!=None else None,(j+q)%(2*d)if j!=None else None)for c,i,j in a]
   assert anchor(pulse(rename(z),d>1)[0])==anchor(rename(w))
 return w,pos[0]
def fmt(x):return ' '.join('%d.%d'%p for p in x)
def forward_steps(z,s):return dense.step(z,s)[1]
def check_cell():
 for w in [X,Y,U,V]:
  z=dense.parse(w)
  X0=encode(z)
  print(X0, '->', encode(dense.step(z,+1)[1]))
 assert X!=Y and prof(X)==prof(Y) and prof(U)==prof(V)
 assert forward[:2]==['1A114241','1A414241']
 assert backward==[X,'10D00405E040',Y]
 for s in [1,-1]:
  cert=proof(s)
  for w,c in zip(cert['words'],cert['colours']):
   z=dense.parse(w)
   for _ in range(cert['start_distance']-cert['offset']):
    z=forward_steps(z,s)
   u=anchor(dense.step(z,s)[0])
   p={};col={}
   for j,(m,a,b)in enumerate(u):
    if a!=None:p[a]=j*s%len(u);col[a]=(m&1)+((m>>1)&2)
    if b!=None:p[6+b]=j*s%len(u);col[6+b]=(m>>1&1)+(m>>2&2)
   assert tuple(p[k]for k in range(8))==cert['position0']
   assert tuple(col[k]for k in range(8))==c
def experiment(left,right,h,folder):
 d=len(left);assert len(right)==d
 x,y=map(seeded,(left,right))
 u,i=kick(x,d);v,j=kick(y,d)
 assert i==j==8
 assert encode(u)==U+encode(x)[12:] and encode(v)==V+encode(y)[12:]
 if d>1:
  assert prof(left)==prof(right)
  assert histogram(x)==histogram(y)
 for w in (X,Y):
  assert w not in (w+w)[1:-1]
 assert X not in Y+Y
 assert prof(encode(x))==prof(encode(y))
 assert sorted(histogram(u).values())==sorted(histogram(v).values())
 head=['s','j','L','Lu','Lv','u_same','v_same','u_labels','v_labels','u_clocks','v_clocks','Y2','E02','q13','q31','T','E']
 tables=[];short=[];out=[]
 for s in [1,-1]:
  a,b,p,q=x,y,u,v
  nSame=[0,0]
  for k in range(h+1):
   L=len(a)
   A,B,P,Q=(observe(z)for z in (a,b,p,q))
   assert labels(a)==labels(b)
   assert A[:4]==B[:4]
   if d>1:
    assert histogram(a)==histogram(b)
    assert A==B
   base=canon(geom(a));pu=canon(geom(p))==base;qv=canon(geom(q))==base
   li=labels(a)==labels(p);lj=labels(b)==labels(q)
   if s==1 and k>=3:assert pu and li and A[:2]==P[:2]
   if s==1 and k<3:assert not pu and not qv
   if k==6 and s==1:
    for z in (a,b,p):
     w=encode(z)
     assert len(w)==8*d and all(w[j:j+8]in forward for j in range(0,len(w),8))
    assert len(q)==8*d-1
   if k==0:assert not pu and not qv
   nSame[0]+=pu;nSame[1]+=qv
   tables.append([s,k,L,len(p),len(q),int(pu),int(qv),int(li),int(lj),int(A[:2]==P[:2]),int(B[:2]==Q[:2]),*A[2:],fmt(A[0]),fmt(A[1])])
   if k<=10:short.append([s,k,*map(encode,(a,b,p,q))])
   if k!=h:a,b,p,q=(forward_steps(z,s)for z in (a,b,p,q))
  out.append([s,h,*nSame,len(a),len(p),len(q)])
 for name,cols,rows in [('events',head,tables),('short',['s','j','X','Y','after_X','after_Y'],short),('summary',['sign','h','equal_X','equal_Y','final_L','final_X','final_Y'],out)]:
  with (folder/(name+'_'+str(d)+'.csv')).open('w',newline='')as f:
   w=csv.writer(f,lineterminator='\n');w.writerow(cols);w.writerows(rows)
 print(d,out)
if __name__=='__main__':
 folder=Path(sys.argv[1])if len(sys.argv)>1 else Path('.')
 folder.mkdir(exist_ok=True,parents=True)
 check_cell()
 experiment('0','1',1024,folder)
 experiment('001110','101100',1024,folder)
 for a in ('000111','001011'):kick(seeded(a),6)
