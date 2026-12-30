#!/usr/bin/env python3
"""Compare every pair of vacuum time slices and check the slot automorphisms."""
from pathlib import Path
from math import factorial, gcd
from itertools import permutations
from ast import literal_eval
import csv
import hashlib

ROOT = Path(__file__).resolve().parent


def load(name, expected):
    f = ROOT / 'input' / (name + '.csv')
    assert hashlib.sha256(f.read_bytes()).hexdigest() == expected
    with f.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def save(name, rows):
    with (ROOT / (name + '.csv')).open('w', encoding='utf-8', newline='') as out:
        wr = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)


def unpack(u):
    if u[0]=='atom':
        return 2*u[1], 2*u[1]+1
    assert u[0]=='v' and u[1][0]=='r' and u[2][0]=='l'
    return 2*u[1][1][1]+1, 2*u[2][1][1]


def describe(row):
    # Inverse permutation: slot occupied by each initial half, in initial order.
    m=len(row)
    pos=[-1]*m
    for i, item in enumerate(row):
        assert pos[item]==-1
        pos[item]=i
    # Equal signatures iff displacement is constant around the cycle, seam included.
    return pos[0], bytes((x-y)%m for x,y in zip(pos[1:]+pos[:1],pos))


def phases(n, samples, totals):
    m=2*n
    origin=tuple(range(m))
    ring=tuple(zip(origin[::2],origin[1::2]))
    forward=ring
    backward=origin
    positive=[]; negative=[]; aligned=[]
    reference=0
    for t in range(m):
        flat=tuple(h for pair in forward for h in pair)
        # In a fixed slot coordinate chart, undo moves the opposite way.
        # Restoring the list chart rotates this slice by t whole vertices.
        reverse_list=backward[(2*t)%m:]+backward[:(2*t)%m]
        assert flat==reverse_list
        positive.append(describe(flat))
        negative.append(describe(reverse_list))
        aligned.append(describe(backward))
        for sign, seq in [(1,flat),(-1,reverse_list)]:
            key=n,sign,sign*(t or m)   # last sample equals initial frame
            if key in samples:
                assert seq==samples.pop(key)
                reference+=1
        forward=tuple((here[1],there[0]) for here,there in zip(forward,forward[1:]+forward[:1]))
        backward=backward[-1:]+backward[:-1]
    assert forward==ring and backward==origin
    assert reference==(2*m if n in (1,2,5,6) else 0)
    for sign in (1,-1):
        r=totals[n,sign]
        assert r['period_mod_rotation']==2 and r['period_list']==r['steps']==m
        assert r['site_steps']==r['names_changed']==n*m
        assert not any(r[k] for k in ('occupied_A','occupied_B','splits','merges',
            'I_changes','phase_misses','asymmetries','inverse_errors'))
    frequencies=[[0]*m for _ in range(2)]
    errors=[0,0]
    for a,(p,dp) in enumerate(positive):
        for b in range(m):
            q,dq=negative[b]
            offset=(q-p)%m
            frequencies[0][offset]+=1
            errors[0]+=int(dp!=dq)
            assert offset==(a-b)%m
            v,dv=aligned[b]
            shift=(v-p)%m
            frequencies[1][shift]+=1
            errors[1]+=int(dp!=dv)
            assert shift==(a+b)%m
    assert frequencies[0]==frequencies[1]==[m]*m and sum(errors)==0
    info=dict(n=n,slots=m,slice_pairs=m*m,raw_equal=frequencies[0][0],
              even_shift=sum(frequencies[0][::2]),odd_shift=sum(frequencies[0][1::2]),
              nonuniform_list=errors[0],nonuniform_fixed=errors[1],reference_names=reference)
    hist=[dict(n=n,shift=d,list_pairs=frequencies[0][d],fixed_pairs=frequencies[1][d]) for d in range(m)]
    return info,hist


def compose(a,b):
    return tuple(a[j] for j in b)


def graph(n):
    m=2*n
    ident=tuple(range(m))
    tau=tuple((j-1)%m for j in ident)
    inv=tuple((j+1)%m for j in ident)
    rho=tuple((1-j)%m for j in ident)
    flip=tuple(j^1 for j in ident)
    assert compose(rho,rho)==ident and compose(rho,compose(tau,rho))==inv
    assert compose(tau,tau)==tuple((j-2)%m for j in ident)
    # Neighbours in the undirected slot graph. For m=2 there is just one.
    adj=[{tau[j],inv[j]} for j in ident]
    aut=set()
    for first in ident:
        for second in adj[first]:
            p=[first,second]
            while len(p)<m:
                p.append(next(iter(adj[p[-1]]-{p[-2]})))
            assert first in adj[p[-1]] and len(set(p))==m
            aut.add(tuple(p))
    preserves=lambda p: all(p[j+1]==(p[j]^1) for j in range(0,m,2))
    is_cycle=lambda p: all(p[tau[j]] in adj[p[j]] for j in ident)
    def normal(p):
        a=(p[1]-p[0])%m
        return gcd(a,m)==1 and all(p[tau[j]]==(p[j]-a)%m for j in ident)
    plus={p for p in aut if compose(p,tau)==compose(tau,p)}
    minus={p for p in aut if compose(p,tau)==compose(inv,p)}
    both={p for p in aut if preserves(p)}
    on_vertices={tuple(p[j]//2 for j in range(0,m,2)) for p in both}
    translations={tuple((i+b)%m for i in ident) for b in ident}
    assert plus==translations and minus=={compose(rho,p) for p in plus}
    assert plus|minus==aut and len(both)==2*n
    assert all(normal(p) and is_cycle(p) for p in aut)
    assert len(on_vertices)==(n if n<=2 else 2*n)
    fwd_flip=flip in plus
    rev_flip=flip in minus
    assert fwd_flip==(n==1) and rev_flip==(n<=2)
    matching=2**n*factorial(n)
    norm=m*sum(gcd(b,m)==1 for b in ident)
    if n<=4:
        # Independent exhaustive check on every permutation, not a new state.
        c=set();h=set();w=set()
        for p in permutations(ident):
            if is_cycle(p):c.add(p)
            if preserves(p):h.add(p)
            if normal(p):w.add(p)
        assert c==aut and len(h)==matching and c&h==both and len(w)==norm
        if n==2:assert c!=h and rho==flip
    return dict(n=n,slots=m,commuting=len(plus),reversing=len(minus),overlap=len(plus&minus),
                cycle=len(aut),matching=matching,cycle_and_matching=len(both),
                projected_vertices=len(on_vertices),normalizer=norm,flip_commutes=int(fwd_flip),
                flip_reverses=int(rev_flip),exhaustive_permutations=factorial(m) if n<=4 else 0)


def run():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    refs=load('names','c02bd7c4c1921183f7a3002bc34e7767faf9de6b61c499e78086dc13655cd9bb')
    runs=load('runs','bbc55b4a45c9b7d7e296073d62ee21041cc0f6f89346ce5f2f5e616735d3f51f')
    samples={}
    for r in refs:
        n=int(r['n'])
        assert r['masks']=='0'*n
        k=n,int(r['sign']),int(r['t'])
        assert k not in samples
        samples[k]=tuple(i for name in literal_eval(r['names']) for i in unpack(name))
    totals={(int(r['n']),int(r['sign'])):{k:int(v) for k,v in r.items()} for r in runs if int(r['n'])<=128}
    assert len(totals)==256
    rows=[];hist=[];groups=[]
    for n in range(1,129):
        info,counts=phases(n,samples,totals)
        rows.append(info);hist.extend(counts);groups.append(graph(n))
    assert not samples
    save('comparison',rows)
    save('relative',hist)
    save('groups',groups)
    print({k:sum(row[k] for row in rows) for k in list(rows[0])[2:]})
    print('relative shifts',len(hist),'sizes',len(groups))


if __name__=='__main__':
    run()
