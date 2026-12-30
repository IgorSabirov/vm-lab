from blocks import *
import verify
from shake import canon
from long import get
def refl(w):
 a=verify.parse(w)
 return verify.rot(a)==verify.rot(tuple((b,a)for a,b in reversed(a)))
def rename(w,p,q):
 return ''.join(format(verify.m(([0]+list(p))[a],([0]+list(q))[b]),'X')for a,b in verify.parse(w))
def cls(z):
 d=Counter(m>>2 for m,i,k in z)
 return d
def orbit(w,s):
 r=I.find(w,s,limit=450)
 if 'durations'in r:
    q,a,b=stats(r)
    return ['growth',r['anchor'],r['period_blocks'],r['kappa'],q[7],q[8],q[13]]
 if 'bounded_period'in r:return ['cycle',0,r['bounded_period'],0,0,0,'']
 v=get((w,s));return [v[2],v[3],v[4],v[5],*v[7:]]
def allcases(dest):
 out=[];saved={}
 for word in ['7BC','0BC7','0000840000A010205']:
  x=verify.parse(word)
  fg=verify.profile(x)
  for p,q in itertools.product(itertools.permutations([1,2,3]),repeat=2):
    w=rename(word,p,q)
    assert weight(w)=='2222' and fg==verify.profile(verify.parse(w))
    c=canon(w)
    for s in [-1,1]:
      if (c,s)not in saved:saved[c,s]=orbit(c,s)
      v=saved[c,s]
      z=dense.parse(w);d=0;first=0
      for t in range(1,33):
        _,z=dense.step(z,s)
        if t==1:l=len(z);f=rot(cut(z))
        if not d and weight(cut(z))!='2222':d=t
      out.append([word,w,s,c,int(refl(w)),f,l,d,*v])
      if v[-1]==1 and v[-3]==1:assert s<0 and refl(w)
 with open(dest/'rename.csv','w')as f:
    c=csv.writer(f,lineterminator='\n');c.writerow('base word sign canonical symmetric next size1 exit32 status anchor period_or_blocks kappa RJ supportRJ mass2222'.split());c.writerows(out)
 print('renamed',len(out),Counter((r[0],r[2],r[8])for r in out),flush=True)
if __name__=='__main__':allcases(Path(sys.argv[1]))
