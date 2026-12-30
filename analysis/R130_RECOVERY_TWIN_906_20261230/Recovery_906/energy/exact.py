"""Exact Gaussian integers, compensated joint sector, fixed global energy 5h."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import csv, law, second as m
from probe import metrics

m.r=law.Ring('607')
def init(z):
    return {tuple((i,int(c,16)) for i,c in enumerate(z)):law.E}
def norm(z):
    return sum(law.norm(a) for a in z.values())
def check(x):
    assert law.counts(x)==(2,2)
    assert m.R(x)==5 and len(x)==3  # oscillator vacuum on every path
def edges(x,op,s):
    check(x)
    if op=='P':
        idx=[i for i,(_,z) in enumerate(x) if (z&5) and (z&10) and (z&12)]
        assert len(idx)<=2
        for flags in product((0,1),repeat=len(idx)):
            # Common denominator 4 for the entire step.
            v=(4>>len(idx),0); y=list(x)
            for i,k in zip(idx,flags):
                v=law.mul(v,(1,s*(1-2*k)))
                u,z=x[i]; y[i]=(u,z^(z>>2)) if k else (u,z)
            yield tuple(y),v
    else:
        if op in 'IJ':
            y=m.I(x)
            assert y==x or m.R(y)>5  # I and J act as identity
        if op=='S':
            y=m.S(x)
            yield y if m.R(y)<=5 else x,law.E
        elif op=='Q':
            yield law.rot(m.r.move(x,s)),law.E
        else:
            assert op in 'NIJ'
            yield x,law.E

def evolve(v,s):
    u={(x,0):a for x,a in v.items()}
    for op in ('NJIQPS' if s>0 else 'SPQIJN'):
        w=defaultdict(lambda:law.O)
        for (x,e),a in u.items():
            b=e
            if op==('J' if s>0 else 'I'):
                b+=sum(bool(z&5 and z&10) and z!=(12 if s>0 else 3) for _,z in x)
            trans=dict(edges(x,op,s))
            ref=dict(m.terms(x,op,s,.5))
            # Every amplitude used here is exactly dyadic and representable.
            assert {y:complex(*c)/(4 if op=='P' else 1) for y,c in trans.items()}==ref
            for y,c in trans.items():
                check(y)
                j=b
                if op==('I' if s>0 else 'J'):j+=sum(z==(12 if s>0 else 3) for _,z in y)
                assert 0<=j<=2
                w[y,j]=law.add(w[y,j],law.mul(a,c))
        u={a:b for a,b in w.items() if b!=law.O}
    assert len({e for x,e in u})==1 # the clock value is deterministic, no dephasing
    out={x:a for (x,e),a in u.items()}
    assert norm(out)==16*norm(v)
    return out,next(iter(u))[1]

def dist(v,project):
    d=defaultdict(int)
    for x,a in v.items():d[project(x)]+=law.norm(a)
    return d
def tv(u,v,proj):
    a=dist(u,proj); b=dist(v,proj)
    return F(sum(abs(a[k]-b[k]) for k in set(a)|set(b)),2*norm(u))
def rotproj(x):
    z=law.word(x)
    return min(z[k:]+z[:k] for k in range(len(z)))
def obs(x):return metrics(tuple(z for i,z in x))
def rows(raw):
    for z in ('607','670'):
        other='7'+z[1:]
        for s in (1,-1):
            v0=init(z); w0=init(other); v=v0;w=w0
            prev_e=None
            hist=[]
            for t in range(19):
                assert norm(v)==norm(w)==16**t
                # Check both real and imaginary parts in integers.
                assert tuple(map(sum,zip(law.O,*(law.mul(law.conj(v[k]),w[k]) for k in v.keys()&w.keys()))))==law.O
                d=tv(v,w,lambda x:x)
                for title,u in ((z,v),(other,w)):
                    for x,(a,b) in sorted(u.items()):
                        raw.writerow((z,s,t,title,prev_e,'|'.join(str(j) for j,m in x),law.word(x),a,b,4**t))
                hist.append(d)
                yield (z,other,s,t,s*t,prev_e,d,tv(v,w,rotproj),tv(v,w,obs),d/2)
                if t==18:
                    assert v=={x:(4**18,0) for x in v0} and w=={x:(4**18,0) for x in w0}
                    break
                if t>0:assert len(v)>1 and len(w)>1
                v,e=evolve(v,s);w,f=evolve(w,s)
                assert e==f
                prev_e=e
            assert hist[0]==hist[18]==1 and hist[3]==F(1,2)
            assert any(not a and not b for a,b in zip(hist,hist[1:]))==(z=='607')
            print(z,other,s,[j for j,d in enumerate(hist) if d==0])
with open('period.csv','w',newline='') as f, open('amplitudes.csv','w',newline='') as g:
    raw=csv.writer(g)
    raw.writerow(('case','s','k','input','e_arrival','names_in_law','masks','a','b','denominator'))
    wr=csv.writer(f)
    wr.writerow(('input','kick','s','k','t','e_arrival_both','tv_named','tv_cyclic','tv_l_n_F_R','tv_named_mixed'))
    wr.writerows(rows(raw))
