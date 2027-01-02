"""Cross-check each rotation class and each compressed history against core.py."""
import sys,csv,ast
from pathlib import Path
from collections import Counter,defaultdict
from growth import start, tick, lower, norm,rows,base,certify,shape,numbers
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import core
def key(b,w):
    z=bytes(x+16*y for x,y in zip(b,w))
    return min(z[i:]+z[:i] for i in range(len(z)))
def anchor(X):
    n,l=X
    a=bytearray(n)
    for i,c in l:a[i]=c
    return min(bytes(a[i:]+a[:i]) for i in range(n))
def encode(b,w):
    return min(bytes(lower(c) for c in z) for z in [a[i:]+a[:i] for a in [bytes(u+16*v for u,v in zip(b,w))] for i in range(len(a))])
def advance(b,w,s):
    if s==1:return b,w
    a=[core.colour_nibble(x,'G',-1) for x in b]
    return core.transport(a,w,-1)
def model(b,w,s):return core.step(b,w,s,'G')
per=defaultdict(Counter)
total=Counter()
meta=rows()
nonret={(u,v,s):(wt,m,k) for u,v,wt,s,m,k,p,*r in meta if not p}
assert len(meta)==len(set(tuple(r[:4]) for r in meta))==2*256*257//2
for u,v,wt,s,m,k,p,*r in meta:
    assert 0<=u<=v<=255 and s in (-1,1) and wt==1+int(u!=v)
    assert (m,k)==tuple(sum(bool(x&mask) for x in (u,v)) for mask in (5,10))
    if not p:continue
    b=[u&15,v&15];w=[u>>4,v>>4]
    seq=[]
    for t in range(1,p+1):
        b,w=model(b,w,s)
        assert (len(b)==2 and key(b,w)==bytes([u,v]))==(t==p)
        per[p][t%p]-=s*len(b)*wt
    total['periodic_'+str(s)]+=wt
assert max(per)==94 and total['periodic_1']==total['periodic_-1']==64862
assert {(u,v) for u,v,s in nonret if s==1}=={(u,v) for u,v,s in nonret if s==-1}
print('periodic states verified',total,flush=True)
with (base/'periodic.csv').open('w',newline='') as f:
    h=csv.writer(f);h.writerow('period t B_num'.split())
    for p,D in sorted(per.items()):
        for i in range(p):
            assert D[i]==-D[(-i)%p]
            h.writerow([p,i,D[i]])
for r in csv.DictReader((base/'cert.csv').open()):
    u,v,wt,s,m,k,uu,vv,t0,L0,pre,p,A,B,d=(int(r[x]) for x in 'u v weight s m k reduced_u reduced_v t0 L0 pre macro_period A B d'.split())
    assert nonret.pop((u,v,s))==(wt,m,k)
    assert sorted([lower(u),lower(v)])==[uu,vv]
    b=[u&15,v&15];w=[u>>4,v>>4]
    assert all(sum(bool(x&q) for x in w)<=1 for q in (5,10))
    X=start(uu,vv,s)
    ts=0; events=ast.literal_eval(r['events']);prefix=ast.literal_eval(r['prefix'])
    changes=dict(prefix)
    for j in range(3):
        for f,g,jump in events:changes[t0+A*j+B*j*(j-1)//2+f+g*j]=jump
    for i in range(pre+3*p+1):
        assert core.D(w,s)==w
        assert anchor(X)==encode(*advance(b,w,s)),(u,v,s,i,X,b,w)
        if i>=pre and (i-pre)%p==0:
            j=(i-pre)//p
            assert X[0]==L0+d*j and ts==t0+A*j+B*j*(j-1)//2
            if j==0:X0=X
            if j==1:
                assert certify(X0,X,s,p)==(A,B,d,events)
                X1=X
            if j>=2:
                assert all(x==a+j*(z-a) for x,a,z in zip(numbers(X),numbers(X0),numbers(X1)))
                assert shape(X)==shape(X0)
            if j==3:break
        X,dt=tick(X,s)
        total['sparse_boundaries']+=1
        for j in range(dt):
            old=len(b);b,w=model(b,w,s);ts+=1
            assert len(b)-old==changes.pop(ts,0)
        assert X[0]==len(b)
    assert not changes
    total['nonreturn_'+str(s)]+=wt
    total['literal_core_steps']+=ts
assert not nonret and total['nonreturn_1']==total['nonreturn_-1']==674
print('all cross-checks',total,flush=True)
