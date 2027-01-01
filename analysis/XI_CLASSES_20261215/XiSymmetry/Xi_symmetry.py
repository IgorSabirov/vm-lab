"""Python 3.10 or newer, no dependencies. python3 -B Xi_symmetry.py new_folder"""
import sys
import csv
from itertools import combinations
from collections import Counter
from math import comb
from pathlib import Path

# Four binary words encode negative physical signs by set bits. Order G+, G-, E+, E-.
def ring(n):
    mask = (1 << n) - 1
    def rotate(a,k):
        return (a >> (n-k)) | ((a << k) & mask)
    def J(x):
        return tuple(rotate(a,n//2)^mask for a in x)
    def asym(x):
        # Full group of translations and uniform sign reversal. Reflections excluded.
        for k in range(1,n):
            s = rotate(x[0],k)^x[0]
            if s in (0,mask) and all((rotate(a,k)^a)==s for a in x[1:]):
                return False
        return True
    def step(x,off=False):
        a,b,c,d=x
        flip=0 if off else ((a^b) & ~(a^d) & ~(b^c))
        return (rotate(c,1),rotate(d,n-1),a^flip,b^flip),flip
    def distance(x):
        return sum((a^b).bit_count() for a,b in zip(x,J(x)))
    def outcome(x):
        seen=set()
        while x not in seen:
            seen.add(x)
            y,u=step(x)
            if x==y:
                if u.bit_count()==2:
                    assert rotate(u,n//2)==u and J(x)==x
                    return 'two',x
                return ('otherJ' if J(x)==x else 'other'),x
            x=y
        return 'cycle',None
    return J,asym,step,distance,outcome

def fronts(w):
    for n in range(4,65,2):
        J,asym,step,distance,outcome=ring(n)
        M=(1<<n)-1
        for i in range(n):
            v=1<<i
            x=(0,M,v,M^v)
            assert asym(x)
            z=J(x)
            free=x
            for t in range(n+1):
                y,u=step(x)
                assert J(x)==z and J(y)==step(z)[0]
                assert distance(x)==4*max(0,n-t-1)
                assert distance(free)==4*(n-1)
                assert (y==x)==(t>=n-1)
                if i==0:w.writerow([n,t,distance(x),distance(free),u.bit_count()])
                if t>=n-1:assert u.bit_count()==2 and z==x
                z=step(z)[0]
                x=y
                free=step(free,True)[0]

def compare(n,writer,wt,wp):
    J,asym,step,distance,outcome=ring(n)
    M=(1<<n)-1
    # Label by the unique address at which G is (+,-) and E is (-,+).
    labels={}
    for i in range(n):
        v=1<<i
        example=outcome((0,M,v,M^v))[1]
        a,b,c,d=example
        assert ((~a&b&c&~d)&M)==v
        labels[example]=i
    assert len(labels)==n
    flows=Counter()
    tally=Counter()
    index=[(l,i) for l in range(4) for i in range(1,n)]
    for S in combinations(index,2*(n-1)):
        # Baseline at site 0 is (+,-) on G and (+,-) on E.
        w=[0,1,0,1]
        for l,i in S:w[l]|=1<<i
        a,b,c,d=w
        base=tuple(w)
        seed=(a,b,c^1,d^1)
        sham=(a^1,b^1,c,d)
        # Swapping G instead of E merges exactly with the control on the first step.
        assert step(sham)[0]==step(base)[0]
        opposite_environment=(a^(M-1),b^(M-1),c^(M-1),d^(M-1))
        assert step(seed)[0]==tuple(M^r for r in step(opposite_environment)[0])
        ob,xb=outcome(base)
        oe,xe=outcome(seed)
        if (ob=='two' or oe=='two') and n==4:
            wt.writerow([*base,int(asym(base)),int(asym(seed)),int(asym(sham)),ob,oe])
        flags=['all']
        if asym(base):
            flags.append('base_asym')
            if asym(seed):
                flags.append('base_E_asym')
                if asym(sham):flags.append('all_asym')
        for k in flags:
            tally[k,ob,oe]+=1
            ib=labels[xb] if ob=='two' else -1
            ie=labels[xe] if oe=='two' else -1
            flows[k,ib,ie]+=1
    for (k,ib,ie),v in sorted(flows.items()):
        wp.writerow([n,k,ib,ie,v])
    for j in range(n):
        assert sum(v for (k,i,l),v in flows.items() if k=='all' and i==j)==sum(v for (k,i,l),v in flows.items() if k=='all' and l==(j+n//2)%n)
    assert sum(v for (k,x,y),v in tally.items() if k=='all')==comb(4*(n-1),2*(n-1))
    for (k,ob,oe),v in sorted(tally.items()):
        writer.writerow([n,k,ob,oe,v])
    for group in ['all','base_asym','base_E_asym','all_asym']:
        h=Counter()
        for (k,b,e),v in tally.items():
            if k!=group:continue
            h['worlds']+=v
            h['two_control']+=v*(b=='two')
            h['two_seed']+=v*(e=='two')
            h['both']+=v*(b==e=='two')
            h['J_control']+=v*(b in ('two','otherJ'))
            h['J_seed']+=v*(e in ('two','otherJ'))
        print(n,group,dict(h))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Remove -O.')
    target=Path(sys.argv[1])
    target.mkdir()
    def out(h,header):
        w=csv.writer(h,lineterminator='\n')
        w.writerow(header.split())
        return w
    with (target/'fronts.csv').open('w') as f:
        fronts(out(f,'n t mismatch free_mismatch active'))
    with (target/'environments.csv').open('w') as f,(target/'examples4.csv').open('w') as g,(target/'outcomes.csv').open('w') as p:
        wp=out(p,'n subset base_target seed_target count')
        w=out(f,'n subset base seed count')
        wt=out(g,'Gp Gm Ep Em asym_base asym_E asym_G result_base result_E')
        for n in (4,6):compare(n,w,wt,wp)
