"""Inverse test for arbitrary real preparations by enumerating invariant cycle-constant lines.
No random sampling. The only stationary mean-zero direction for a rule with two cycles
is constant on each cycle with ratio fixed by cycle lengths."""
import csv,sys,itertools,collections
from pathlib import Path
D=Path(sys.argv[1]);rows=[]
def step(k,n,sites):
    i,s,mid=k
    if mid:return (i+s)%n,s,0
    return i,(-s if i in sites else s),1
def line(x):
    s=x[(0,1,0)]
    return tuple(j*(1 if s>0 else -1) for k,j in sorted(x.items()))
for n in range(3,33):
    X=list(itertools.product(range(n),(1,-1),range(2)))
    hidden=lambda x: all(x[i,1,m]+x[i,-1,m]==0 for i in range(n) for m in (0,1))
    h={k:k[1] for k in X}
    seeds=[]
    # enumerate all w for v=0. All starts are translations.
    back={k:step(k,n,{0}) for k in X}
    for w in range(n):
        sites={0}^{w}
        p={k:step(k,n,sites) for k in X}
        A=set();k=X[0]
        while k not in A:A.add(k);k=p[k]
        j=next(k for k in X if k not in A);B=set()
        while j not in B:B.add(j);j=p[j]
        assert len(A)+len(B)==len(X)
        c={k:len(B) if k in A else -len(A) for k in X}
        assert sum(c.values())==0
        visible=not hidden(c);hits=[];H=set()
        if visible:
            z=c
            for t in range(1,4*n+1):
                z={k:z[back[k]] for k in X}
                if hidden(z):
                    hits.append(t)
                    vec=line({k:val//len(A) for k,val in z.items()})
                    H.add(vec)
        assert bool(H)==(w!=0 and 2*w==n)
        if H:
            assert len(H)==3
            assert hits==[n-1,n,n+1,3*n-1,3*n,3*n+1]
            seeds=H
        rows.append([n,0,w,len(A),len(B),int(visible),len(H),' '.join(map(str,hits))])
    if n%2==0:
        for i in range(1,n):
            translated=set()
            for L in seeds:
                f=dict(zip(sorted(X),L))
                translated.add(line({((k+i)%n,s,m):a for (k,s,m),a in f.items()}))
            assert seeds&translated=={line(h)}
    else: assert not seeds
with (D/'inverse.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['n','first','second','cycle_first','cycle_second','nonzero_output','hidden_lines','valid_times']);w.writerows(rows)
print('Inverse test',len(rows),'relative positions. For even rings: three hidden lines, one common to any distinct starts.')
# Reconstruct allowed transitions from interval endpoints independently of hypothesis P5.
from math import factorial
for r in csv.DictReader(open(D/'P5.csv')):
    n=int(r['n']);bij=int(r['require_bijection'])
    a=[1,1]
    for k in range(2,n+1):a.append(a[-1]+(k-1)*a[-2])
    assert int(r['maps'])==(factorial(n-1) if bij else n**(n-1))
    assert int(r['return_at_first'])==(factorial(n-2) if bij else n**(n-2))
    assert int(r['global_involutions'])==a[n-2]
