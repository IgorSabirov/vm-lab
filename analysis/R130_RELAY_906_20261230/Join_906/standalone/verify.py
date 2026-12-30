"""Classical second-order RCA on the square lattice, no moving graph.
Run python3 -B verify.py OUTPUT. Requires Python 3.10+, numpy and active asserts.
"""
from lattice import *
import csv,sys
from collections import Counter
from math import log2
from pathlib import Path
from itertools import product
dest=Path(sys.argv[1]) if len(sys.argv)>1 else Path('data')
dest.mkdir(exist_ok=True,parents=True)
def save(name,rows):
 with (dest/(name+'.csv')).open('w',newline='')as file:
  w=csv.DictWriter(file,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def name(r):return r if r=='12o'else ''.join(map(str,r))
def swap(z):return {p:(v%2)*2+v//2 for p,v in z.items()}
rules=[(1,), (1,2),(1,3),(1,2,3),(1,2,3,4),'12o',(1,4),(1,2,4),(1,3,4)]
D={(0,0):1}
def hist(vals):
 z=Counter(vals);n=len(vals)
 return -sum(v/n*log2(v/n)for v in z.values())
# Source-level controls and coverage in passive experiments.
def natural():
 ctraces=[];observed=[];tab1=[];codes=[];inf=[]
 experiments=[('132',line(3),6),('defect',D,48)]+[('cross%+d'%d,cross(d),32)for d in range(-6,7)]
 for i,R in enumerate(rules):
  C=np.zeros((512,2),np.int64)
  rec={}
  for key,z,T in experiments:
   for s in (1,-1):
    a,e,t,h=run(R,z,T,s);C+=a
    rec[key,s]=e,t,h
    ctraces.append(dict(rule=name(R),start=key,s=s,center=t,counts=' '.join(map(str,e))))
    if key=='132':assert e==[3]*(T+1)
    if key=='defect' and i in (0,2):
     for n,v in [(2,5),(3,9),(22,181),(38,405),(42,469),(43,441)]:
      ix=n-int(s<0);assert e[ix]==v
      tab1.append(dict(rule=name(R),s=s,abs_step=ix,t_table=n,eps_table=v,eps_grid=e[ix]))
    if key=='defect' and R!='12o' and 4 not in R:assert t==('12'*25)[:49]
    if i<6 and key.startswith('cross'):
     d=int(key[5:]);diff=interaction(R,z,T,s)
     assert bool(diff)==(s>0 and abs(d)<=4)
    elif key=='132':assert interaction(R,z,T,s)==0
   if key in ('132','defect','cross+6'):
    masks=int(np.count_nonzero(C.sum(1)))
    observed.append(dict(rule=name(R),through=key,contexts=masks,untested=512-masks,contexts_both_previous_bits=int(np.count_nonzero(C.min(1)))))
  for s in (1,-1):
   # Launch a layer-conjugate input on the negative branch. Also log
   # the negative evolution from the original input in traces.csv.
   def get(k):
    if s>0:return rec[k,1]
    z,T=next((z,T)for key,z,T in experiments if k==key)
    _,e,t,h=run(R,swap(z),T,-1)
    a,b,c=rec[k,1];assert e==a and t==b.translate(str.maketrans('12','21'))
    assert h==[r.translate(str.maketrans('12','21'))for r in c]
    return e,t,h
   e,t,h=get('defect');e4,t4,h4=get('cross+4');e0,t0,h0=get('cross+0')
   code=''.join(str(int(z!='0')) for z in (h[3][0],h[4][1],t4[15]))
   rcode=''.join(map(str,map(int,(t0[8]!='0',h4[16][1]=='0',t[3]=='0'))))
   if R!='12o':assert rcode==''.join(str(int(a in R))for a in (2,3,4))
   # Independent set-based implementation for every reading.
   for z,k,j,p in [(D,3,0,(-1,-1)),(D,4,1,(0,-1)),(cross(4),15,2,(0,0))]:
    q=z if s==1 else swap(z)
    assert int(code[j])==int(p in sparse(q,k,s,R))
   codes.append(dict(rule=name(R),paper=int(i<6),launch=s,code6=code,code8=rcode))
 for s in (1,-1):
  for kind,sel,col in [('article',lambda r:r['paper'],'code6'),('edge',lambda r:r['rule']!='12o','code8')]:
   rows=[x[col]for x in codes if x['launch']==s and sel(x)]
   assert len(rows)==len(set(rows))==(6 if kind=='article'else 8)
   for k in range(4):inf.append(dict(family=kind,s=s,bits=k,distinct=len(set(z[:k]for z in rows)),mutual_information=hist([z[:k]for z in rows])))
 save('traces',ctraces);save('coverage',observed);save('table1',tab1);save('codes',codes);save('information',inf)
# Second implementation on finite subsets of Z^2, no padding.
edge=((1,0),(0,1),(-1,0),(0,-1));diag=tuple(product((-1,1),repeat=2))
def local(q,R):
 u=Counter((x+i,y+j) for x,y in q for i,j in edge)
 d={(x+i,y+j) for x,y in q for i,j in diag}
 def fired(x,y):
  n=u[x,y]
  if R!='12o':return n in R
  return n==1 or (n==2 and (((x-1,y)in q)==((x+1,y)in q)))
 return {a for a in u if a not in d and fired(*a)}
def patches(z,s,n,R):
 p={x for x,v in z.items()if v&1};q={x for x,v in z.items()if v&2}
 if s<0:p,q=q,p
 for k in range(n+1):
  yield (p,q) if s>0 else (q,p)
  p,q=q,p^local(q,R)
def sparse(z,n,s,R):
 a,b=list(patches(z,s,n,R))[-1]
 return a|b
def interaction(R,z,T,s):
 a={p:v for p,v in z.items()if p[1]==0}
 b={p:v for p,v in z.items()if p[1]!=0}
 for t,(ab,p,q)in enumerate(zip(*[patches(x,s,T,R)for x in (z,a,b)])):
  if not b:
   assert p==({(t*s,0),(1+t*s,0)},{(1+t*s,0),(2+t*s,0)})
  if ab!=(p[0]|q[0],p[1]|q[1]):return t
 return 0

def cycle(k,n):
 a=[0]*(k*n+1);seq=[]
 def visit(t,p):
  if t>n:
   if n%p==0:seq.extend(a[1:p+1])
   return
  a[t]=a[t-p];visit(t+1,p)
  for j in range(a[t-p]+1,k):a[t]=j;visit(t+1,t)
 visit(1,1)
 return np.array(seq,dtype=np.uint16)
def calibration():
 base=cycle(2,3);diff=cycle(8,2)
 shift=np.r_[0,np.cumsum(diff,dtype=int)[:-1]]
 assert int(diff.sum())%8==0
 grid=base[(shift[:,None]+np.arange(8))%8]
 U=mask(np.pad(grid,1,mode='wrap'))
 assert sorted(U.ravel())==list(range(512))
 np.savetxt(dest/'grid.txt',grid,fmt='%d',delimiter='')
 # Each experiment gives two frames. Re-index by the actual center mask.
 rows=[dict(mask=i)for i in range(512)]
 for R in rules:
  def response(s,p):
   prior=np.full_like(grid,p)
   left,right=(prior,grid)if s>0 else (grid,prior)
   if s>0:y=left^table(R)[mask(np.pad(right,1,mode='wrap'))]
   else:y=right^table(R)[mask(np.pad(left,1,mode='wrap'))]
   return y.ravel()[np.argsort(U.ravel())]
  obs=[response(s,p)for s in (1,-1)for p in (0,1)]
  # Blind recovery of a deterministic two-input binary map per 3x3 context.
  # For fair binary probes MI=1 iff the outputs differ.
  def recover(y0,y1):
   assert np.all(y0!=y1) and y0[0]==0
   return np.array(y0!=y0[0],dtype=np.uint16)
  f=recover(*obs[:2]);assert np.array_equal(f,recover(*obs[2:])) and np.array_equal(f,table(R))
  for i,v in enumerate(f):rows[i][name(R)]=int(v)
  assert all(f[i]==f[i^16] for i in range(512))
  assert all(f[32:]==0)
  if R!='12o':assert all(len({f[i]for i in range(16) if i.bit_count()==n})==1 for n in range(5))
  else:assert f[3]!=f[5]
 save('calibration',rows)
if __name__=='__main__':
 natural();calibration();print('OK')
