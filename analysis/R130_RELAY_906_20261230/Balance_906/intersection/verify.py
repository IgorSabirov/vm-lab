"""Check all positive hits using the reference tagged ring with full words."""
import dense,sys,csv
from record import get
from pathlib import Path
from collections import Counter
from math import comb
from pumping import patterns,grow
dest=Path(sys.argv[1])
def run(w,s,r,j,H):
 dense.law='G' if r=='R'else r;z=dense.parse(w)
 E,T,X=[],[],[]
 for t in range(H):
  if r=='R':
   if s>0:y,z=z,dense.L(dense.Q(z,1),1)
   else:y=z=dense.Q(dense.L(z,-1),-1)
  else:y,z=dense.step(z,s)
  e,a,b=get(y,s,t)
  X.append(str(a[0]+2*b[j]))
  T.append(str(int(any(q==0 and h==j for _,q,h in y))))
  E.append(str(int((0,j)in e)))
 return tuple(map(''.join,(E,T,X)))
def pure(e):return e[0]==e[3] and e[1]==e[2] and e[0]!=e[1]
def check():
 assert __debug__
 hits=list(csv.DictReader(open(dest/'hit.csv')));survey=list(csv.DictReader(open(dest/'survey.csv')))
 assert len(hits)==53 and len(survey)==210
 tot=Counter()
 for r in survey:
  tot.update({k:int(v) for k,v in r.items() if k not in ('load','n')})
  assert int(r['controls'])==sum(t['n']==r['n']and t['load']==r['load']for t in hits)
 for n in range(3,8):
  k=comb(n-1,2)
  assert sum(int(r['designs'])for r in survey if int(r['n'])==n)==81*2*sum(comb(j*k,2)for j in range(n))
 assert [tot[k]for k in ['designs','both','fixed','controls','fixed_controls']]==[2157840,9090,1107,53,19]
 print(tot)
 for t in hits:
  n=int(t['n']);j=int(t['indexB'])
  ws=[t['z'+i]for i in ['00','01','10','11']]
  flags=dict(fixed=True,rigid=True,raw=True,own=True)
  for s in [1,-1]:
   k=int(t['h_plus'if s>0 else'h_minus'])
   e,raw,x=zip(*(run(w,s,'G',j,2*n) for w in ws))
   assert len({v[:k-1]for v in e})==1 and pure([v[:k]for v in e])
   flags['fixed']&=pure([v[:n]for v in e])
   for law in 'FYXSV':
    z=[run(w,s,law,j,2*n)[0]for w in ws]
    assert len({v[:k]for v in z})==1
    flags['fixed']&=len({v[:n]for v in z})==1
   rr=[run(w,s,'R',j,2*n)[2]for w in ws]
   assert rr[0]==rr[1] and rr[2]==rr[3]
   flags['rigid']&=len({v[:k]for v in rr})==1
   flags['raw']&=len({v[:k]for v in raw})==1
   flags['own']&=len({v[:k]for v in x})==1
  for k,v in flags.items():assert int(v)==int(t[k])
 # Counterexamples to a global balance detector.
 for w,b in [('E0001A4',1),('F00001E',0)]:
  assert [run(w,s,'G',0,7)[0] for s in [1,-1]]==['1000000','000000'+str(b)]
 for n in [7,9,19,21,23,31,63]:
  for load,ps in patterns.items():
   for s in [1,-1]:
    a=[]
    for k,p in enumerate(ps):
     y=run(p.ljust(n,'0'),s,'G',0,n)[0]
     bit=(k//2)^(k%2)^int(s<0 and load=='2222')
     assert y==str(int(s>0))+'0'*(n-2)+str(bit)
     a.append(run(p.ljust(n,'0'),s,'R',0,n)[2])
    assert a[0]==a[1]!=a[2]==a[3]
 # Examples whose whole O=(N,J) is equal in Join_906.
 rows=[]
 for pair in [('00A458','0058A4'),('00B205','007A01')]:
  for w in pair:
   for s in [1,-1]:
    for i in [0,1]:
     for j in [0,1]:
      z=dense.parse(w);a0=next((m&1)+2*int(bool(m&4))for m,a,b in z if a==i)
      b0=next(int(bool(m&2))+2*int(bool(m&8))for m,a,b in z if b==j)
      dense.law='G';y=[]
      for t in range(18):
       u,z=dense.step(z,s)
       if (i,j)in get(u,s,t)[0]:y.append(t)
      assert y[1]-y[0]==y[2]-y[1]==6
      def norm(v):
       pos=next(k for k,(_,a,b)in enumerate(v)if a==0)
       return v[pos:]+v[:pos]
      assert norm(z)==norm(dense.parse(w))
      rows.append([w,s,i,j,a0,b0,*y])
 with open(dest/'aliased.csv','w') as f:
  t=csv.writer(f,lineterminator='\n');t.writerow('word sign A B initial_A initial_B E0 E1 E2'.split());t.writerows(rows)
 print('53 hit checks, pair counterexamples and profile ties passed')
check()
