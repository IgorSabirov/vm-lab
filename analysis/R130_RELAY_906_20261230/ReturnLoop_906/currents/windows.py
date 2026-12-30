"""Interval, event and fault checks on the tagged dense dynamics."""
from pathlib import Path
import dense,itertools,sys,csv
from collections import Counter
from fractions import Fraction
dense.law='G'
def read(w,s):
    z=dense.parse(w)
    p=sum(i is not None for _,i,j in z);q=sum(j is not None for _,i,j in z);P=p*q
    if not P:return None
    hist={(i,j):[]for i in range(p)for j in range(q)}
    labels={('A',i):[]for i in range(p)}|{('B',j):[]for j in range(q)}
    pop=dict.fromkeys(hist,0);stats=Counter();M=sp=mg=0
    for t in range(28):
        y,z=dense.step(z,s)
        n=len(y);a=sum(m in(3,12)for m,i,j in y)
        b=sum((m,y[(r+1)%n][0])in((1,2),(8,4))for r,(m,i,j)in enumerate(y))
        assert len(z)-n==a-b
        E=[]
        for r,(m,i,j) in enumerate(y):
            m1,u,v=y[(r+1)%n]
            if i!=None and j!=None and m!=(12 if s==1 else 3):
                E.append((i,j,(m&1)+(m>>1&2),(m>>1&1)+(m>>2&2)))
            if s==1 and (m,m1)==(8,4):E.append((u,j,2,2))
            if s==-1 and (m,m1)==(1,2):E.append((i,v,1,1))
        for i,j,x,y1 in E:
            hist[i,j].append((t,n,M,sp,mg,tuple(pop.values())))
            labels['A',i].append(x);labels['B',j].append(y1)
        for i,j,x,y1 in E:pop[i,j]+=1
        M+=len(E);sp+=a;mg+=b
    for c in labels.values():
        assert all((c[j]==3)==(c[j+s]==1)for j in range(len(c))if 0<=j+s<len(c))
        a=[0]
        for v in c:a.append(a[-1]+(v==3)-(v==1))
        assert max(a)-min(a)<=1
    stats['words']=1;stats['events']=M
    for h in hist.values():
        for ix,(t0,n0,m0,a0,b0,c0) in enumerate(h[:-1]):
          r0=h[ix+1][0]-t0
          a=h[ix+1][3]-a0;b=h[ix+1][4]-b0
          assert n0-b-2<=r0<=n0+a and max(a,b)<=7*P
          stats['intervals']+=1
          for j,(t1,n1,m1,a1,b1,c1)in enumerate(h[ix+1:],ix+1):
            v=j-ix;u=n1-n0;tot=m1-m0
            assert abs(tot-P*v)<=2*P and max(a1-a0,b1-b0)<=2*tot+P
            f=[x-y for x,y in zip(c1,c0)]
            assert max(f)-min(f)<=2
            stats['count_windows']+=1
            if v>=3 and j+1<len(h):
                r1=h[j+1][0]-t1
                assert abs((r1-r0)*tot-v*P*u)<=(20*P+4)*tot
                stats['signed_windows']+=1
    return stats
def fault(s):
    z=dense.parse('3');num=0;turns=0
    for t in range(256):
        a=next(i for i,(m,k,j) in enumerate(z) if k!=None)
        m,i,j=z[a];assert i==0
        c=(m&1)+2*int(bool(m&4));r=4 if c==1 else 1
        v=list(z);v[a]=(m^r,i,j)
        for k in range(8):
            assert len(v)==len(z)
            u,v=dense.step(v,s)
            turns+=sum(m0 in (7,11,13,14,6,9)for m0,_,_ in u)
        num+=1
        z=dense.step(z,s)[1]
    return num,turns
assert __debug__
rows=[]
for s in (1,-1):
    a=Counter()
    for n in (1,2,3):
        for w in itertools.product('0123456789ABCDEF',repeat=n):
            a.update(read(''.join(w),s)or {})
    assert a['words']==4203
    rows.append((s,*(a[k]for k in ['words','events','intervals','count_windows','signed_windows']),*fault(s)))
with open(Path(sys.argv[1])/'windows.csv','w')as f:
 w=csv.writer(f,lineterminator='\n');w.writerow('sign words E intervals count_windows signed_windows injected subsequent_E'.split());w.writerows(rows)
print(rows)
