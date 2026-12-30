"""Check all collisions past 32 by explicit two-layer trajectories with identities.
A common return period and exact equality along it imply a two-sided collision."""
import csv,sys,math
from pathlib import Path
from fractions import Fraction
from collections import defaultdict,Counter
from itertools import combinations,chain
import dense,verify
dense.law='G'
def sig(z):
    n,p,j=verify.profile(tuple(verify.decode(m)for m,a,b in z))
    return tuple(Fraction(j0,p)for j0 in j)
def cut(z):
    return ''.join(format(x[0],'X')for x in z)
def geom(z):
    return ''.join(str(int(bool(m&5))+2*bool(m&10))for m,a,b in z)
def rot(w):return min(w[i:]+w[:i]for i in range(len(w)))
def marks(y,s):
    m=[]
    for i,(v,a,b) in enumerate(y):
        t,j,k=y[(i+1)%len(y)]
        if a!=None and b!=None and v!=(12 if s==1 else 3):m.append((a,b,(v>>2)&1,(v>>3)&1))
        if s==1 and v==8 and t==4:m.append((j,b,1,1))
        if s<0 and v==1 and t==2:m.append((a,k,0,0))
    return sorted(m)
def row(z,s):
    y,z1=dense.step(z,s);h=marks(y,s)
    return z1,(sig(z),len(h),tuple(sorted(a+b for i,j,a,b in h)),sum(a+b for i,j,a,b in h),geom(z),tuple((i,j)for i,j,a,b in h))
def weight(w):return verify.weight(verify.parse(w))
def compare(a,b,s):
    z=dense.parse(a);u=dense.parse(b);d=[0]*4;stop=192;cycle=0
    assert verify.orbit(verify.parse(a))!=verify.orbit(verify.parse(b))
    for t in range(stop):
        z,r=row(z,s);u,k=row(u,s)
        for i in range(4):
            if not d[i] and r[i]!=k[i]:d[i]=t+1
        if rot(cut(z))==rot(a) and rot(cut(u))==rot(b):
            cycle=t+1;break
        if d[0]:break
    return [cycle,*d]
def align(w,s):
    # all time records without trying to identify labels up to separate shifts
    z=dense.parse(w);v=[]
    for t in range(64):
        z,r=row(z,s);v.append(r[4:])
        if rot(tuple(z))==rot(tuple(dense.parse(w))):return v
    raise AssertionError(w)
def clock(a,b,s):
    x,y=align(a,s),align(b,s)
    for h in range(len(b)):
        p=b[h:]+b[:h];q=align(p,s)
        if x==q:return h,len(x)
    return None,0
def generate(dest):
    out=[];manual=[]
    for sf in sorted((dest/'scans').glob('*.txt')):
        d=defaultdict(list);label,sign=sf.stem.split('_');s=1 if sign=='future'else -1
        for u in csv.reader(open(sf)):d[u[0]].append(u[1:])
        for v in d.values():
            assert len(v)>1
            for (w,a,e,z),(ww,b,ee,zz)in combinations(v,2):
                per,o,m,c,t=compare(a,b,s)
                assert (o==0 or o>32) and (e==ee)==(m==0 or m>31) and (z==zz)==(c==0 or c>31)
                out.append([label,s,w,ww,a,b,per,o,m,c,t])
                if label=='w8' and '2222'in (w,ww):
                    if w!='2222':a,b=b,a
                    h,P=clock(a,b,s)
                    manual.append([s,a,b,weight(b),per,h,P,m,c,t])
    for fname,head,rows in [('collisions','pool sign w1 w2 mask1 mask2 return_steps first_O first_M first_Z first_sum',out),('special','sign mask1 mask2 second_load return_steps alignment_shift tagged_period first_M first_Z first_sum',manual)]:
        with open(dest/(fname+'.csv'),'w')as f:
            a=csv.writer(f,lineterminator='\n');a.writerow(head.split());a.writerows(rows)
    print('pairs',len(out),'per pool',Counter((r[0],bool(r[6]),bool(r[7])) for r in out))
    print('certified',sum(r[6]>0 and r[7]==0 for r in out),'separated',sum(r[7]>0 for r in out))
if __name__=='__main__':generate(Path(sys.argv[1]))
