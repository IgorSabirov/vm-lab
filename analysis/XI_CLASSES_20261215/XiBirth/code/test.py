"""Scalar coordinate evolution, exact rank checks and comparison with frozen A3."""
import csv, sys, math, io, hashlib
from collections import Counter
from itertools import product
from pathlib import Path
out=Path(sys.argv[1])
def csvout(name,header):
    f=(out/name).open('w',newline='')
    w=csv.writer(f,lineterminator='\n')
    w.writerow(header.split())
    return f,w
fp,cw=csvout("comparison.csv","claim_id attempt key unit expected actual abs_error rel_error uncertainty tolerance status")
def compare(c,key,expected,actual,unit="count",attempt="exact"):
    ok=expected==actual
    num=isinstance(actual,int)
    err=abs(actual-expected) if num else ('0' if ok else 'NA')
    rel= ('0' if ok else 'NA') if num and expected else 'NA'
    cw.writerow([c,attempt,key,unit,expected,actual,err,rel,0,0,'PASS' if ok else 'FAIL'])
    if not ok:raise ValueError((c,key,expected,actual))
r=Path('inputs/A3.csv').read_bytes()
assert hashlib.sha256(r).hexdigest()=='35d6ddf0c48d5ff6607f6998fe3fb096b5b15078b1f7c18f48ea77709d1271a7'
orig=list(csv.DictReader(io.StringIO(r.decode())))
def key(row):return (row["n"],row["flipped"])
alt=list(csv.DictReader((out/'A3_new.csv').open()))
table={key(r):r for r in alt}
assert len(alt)==len(orig)==len(table)==len(set(map(key,orig)))==12208
for k,r in enumerate(orig,2):
    a=table[key(r)]
    for field in ['events','last_state','final_m']:
        f=int if field=='final_m' else str
        compare('A3',f'A3.csv:{k}:{field}',f(r[field]),f(a[field]),'signs' if f==int else 'exact_text')
print('A3 rows',len(orig),'fields matched',len(orig)*3)
stats=list(csv.DictReader((out/'B1.csv').open()))
assert len(stats)==10
for row in stats:
    n=int(row['n']);N=2**n;u=2**math.gcd(n,2)
    claims={'t1':N*(N-u),'t2':0,'t3':2*(N-u),'never':2*u+(u-2)*N,'all':N*N,'return_tests':2*N,'erase_tests':(u-2)*N}
    for k,v in claims.items():compare('B1' if k in ['t1','t2','t3','never','all'] else 'B2',f'B1.csv:n{n}:{k}',v,int(row[k]))
print('B1 inputs',sum(int(r['all']) for r in stats))
def advance(x,b,record=True):
    # x[i] = G+,G-,E+,E-. Each outgoing component is read at its new address.
    n=len(x)
    if record:
        b=b|frozenset(i for i,(a,c,u,w) in enumerate(x) if a!=c and (a,c)==(w,u))
    return tuple((x[i-1][2],x[(i+1)%n][3],*(((c,a) if i in b else (a,c)))) for i,(a,c,u,w) in enumerate(x)),b
def project(x):
    return tuple(tuple(a[j]+a[j+1] for a in x) for j in (0,2)) # twice m
def visible(x):
    g,e=project(x); return {i for i in range(len(x)) if g[i] or e[i]}
def signword(x):return ''.join('+' if a==1 else '-' if a==-1 else '0' for a in x)
def gates(b):return ' '.join(map(str,sorted(b)))
def state0(n,v=None):return tuple((-1,1,1,-1) if i==v else (1,-1,1,-1) for i in range(n))
def effort(x):
    return sum(q!=[1,-1,1,-1][j] for row in x for j,q in enumerate(row))
def response(n,v,kind,trace=None):
    h=state0(n)
    b=frozenset()
    x=state0(n,v) if kind in ('seed','free','erase','shift') else h
    found=[];ti=[];states=[];sw=[]
    for t in range(4*n+1):
        if t==1:
            if kind=='erase':b=frozenset()
            if kind=='shift':b=frozenset([(v+1)%n])
            if kind=='write':b=frozenset([v])
        present=visible(x)
        if present:ti.append(t)
        if t<=3:found.append((x,b))
        states.append((x,b))
        y,c=advance(x,b,record=(kind!='free'))
        assert not (present & (c-b))
        if c-b:sw.append((t,tuple(sorted(c-b))))
        if trace is not None:
            g,e=project(x)
            trace.writerow([n,v,kind,t,signword([z for a in x for z in a]),gates(b),gates(c-b),effort(x),len(present),signword([d//2 for d in g]),signword([d//2 for d in e])])
        x,b=y,c
    first=ti[0] if ti else -1
    return states,sw,first
ft,tr=csvout('trace12.csv','n v control t field_by_node_GpGmEpEm B_before new_B distance visible_sites mG mE')
fc,cc=csvout('B3.csv','n v first_on first_free first_erased first_rewritten first_shifted final_visible final_B')
for n in range(3,33):
    h=state0(n); empty=frozenset()
    for v in range(n):
        trace=tr if n==12 and v==0 else None
        S,sw,t=response(n,v,'seed',trace)
        F,_,tf=response(n,v,'free',trace)
        E,_,te=response(n,v,'erase',trace)
        W,_,tw=response(n,v,'write',trace)
        R,_,ts=response(n,v,'shift',trace)
        U,_,tu=response(n,v,'untouched',trace)
        assert S[1]==(h,{v}) and E[1:]==U[1:]==[(h,empty)]*(4*n) and S[1:]==W[1:]
        assert all((a[-1],*a[:-1])==d and {(i+1)%n for i in b}==c for (a,b),(d,c) in zip(S[1:],R[1:]))
        assert all(advance(tuple(tuple(-q for q in row) for row in x),b)==(tuple(tuple(-q for q in row) for row in y),c) for (x,b),(y,c) in zip(S,S[1:]))
        assert sw[0]==(0,(v,))
        compare("B3",f'n{n}v{v}:first','3/2/-1/3/3/-1',f'{t}/{tf}/{te}/{tw}/{ts}/{tu}','clock')
        x,b=S[-1];cc.writerow([n,v,t,tf,te,tw,ts,len(visible(x)),gates(b)])
        if n%2==0:
            w=(v+n//2)%n
            assert sw==[(0,(v,)),(n+1,(w,))] and S[-1]==S[n+2]
            assert advance(x,b)==(x,b)
            g,e=project(x)
            pred=tuple(0 if i in (v,w) else -2 if (i-v)%n<n//2 else 2 for i in range(n))
            assert g==e==pred and b=={w,v}
            compare('B3',f'n{n}v{v}:visible',n-2,len(visible(x)),'sites')
        else:assert len(sw)==1
ft.close();fc.close()
print('B3 conditions passed.')
def rank(cols):
    # Fraction-free elimination over Q.
    base={}
    for c in cols:
        c=list(c)
        for i in range(len(c)):
            if not c[i]:continue
            if i not in base:
                base[i]=c;break
            r=base[i]; c=[r[i]*a-c[i]*b for a,b in zip(c,r)]
    return len(base)
def columns(n,b):
    C=[]
    for v in range(n):
        z=tuple((1,-1,0,0) if j==v else (0,0,0,0) for j in range(n))
        y=advance(z,b,False)[0]; y=advance(y,b,False)[0]
        g,e=project(y)
        assert not any(e)
        C.append(g)
    return C
fr,wr=csvout('B4.csv','n B rank_K rank_joint rank_delta')
for n in range(3,13):
    zero=columns(n,set())
    for val in range(1<<n):
        b={i for i in range(n) if val>>i&1}
        C=columns(n,b)
        assert all(C[j]==tuple((-1 if j in b else 1)*(int((j+1)%n==i)-int((j-1)%n==i)) for i in range(n)) for j in range(n))
        r=rank(C);s=rank(C+zero)
        delta=rank([[u-w for u,w in zip(col,q)] for col,q in zip(C,zero)])
        assert r==s==n-math.gcd(n,2)
        if len(b)==1:assert delta==1
        wr.writerow([n,gates(b),r,s,delta])
        compare("B4",f'n{n}:mask{val}:rank',n-math.gcd(n,2),r,'dimension')
fr.close()
print('B4 columns and ranks passed.')
fp.close()
