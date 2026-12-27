"""Independent Vlasov m=2, L=5 full periods and exact shared latencies."""
import math, itertools, csv, sys
from pathlib import Path
from collections import Counter
from functools import lru_cache
from itertools import product
R=1;L=5
@lru_cache(None)
def flip(x):
    w=0
    for i in range(25):
        a,b=i%5,i//5
        def at(dx,dy):
            return x>>((a+dx)%5+5*((b+dy)%5))&1
        if 1<=sum(at(dx,dy) for dx,dy in ((-1,0),(1,0),(0,-1),(0,1)))<=2 and not any(at(dx,dy)for dx,dy in product((-1,1),repeat=2)):w|=1<<i
    return w
def step(z):
    p,x=z
    return x,p^flip(x)
def put(z,i,c):
    return tuple((u&~(1<<i))|(((c>>k)&1)<<i)for k,u in enumerate(z))
def val(z,i=1):
    return (z[0]>>i&1)+2*(z[1]>>i&1)
def cycle(state):
    z=state;colors=[]
    while True:
        colors.append(val(z))
        w=step(z)
        assert step(w[::-1])[::-1]==z
        if w==state:break
        z=w
    return bytes(colors)
def run(u,v,c,age=8):
    z=(0,0)
    for i,d in enumerate("0u00000002v21202"):
        z=put(z,(i//4)*5+i%4,u if d=='u'else v if d=='v'else int(d))
    for j in range(age):z=step(z)
    if age==8:assert val(z)==(2 if v==1 else 0)
    return cycle(put(z,R,c))
def spectra(age=8):
    return {(u,v,c):run(u,v,c,age)for u,v,c in product((1,2),(1,2),range(4))}
def hits(S):
    return {k:bytes(x==(2 if k[1]==1 else 0)for x in z)for k,z in S.items()}
def join(H):
    P=list(map(len,H));M=math.lcm(*P)
    D=[math.gcd(p,math.lcm(*(P[:i]+P[i+1:])))for i,p in enumerate(P)]
    C=math.lcm(*D)
    tab=[]
    for i,z in enumerate(H):
        d=D[i];cnt=[sum(z[j::d])for j in range(d)]
        tab.append((d,cnt))
    possible=[(0,1)];s=1
    for d,t in sorted(tab,key=lambda x: sum(bool(i)for i in x[1])/x[0]):
        r=math.lcm(s,d)
        possible=[(j,a*t[j%d])for j0,a in possible for j in range(j0,r,s)if t[j%d]]
        s=r
    assert s==C
    return M,C,possible
def first(H,M,C,A):
    import heapq
    queue=[j or C for j,w in A]
    heapq.heapify(queue)
    while queue:
        i=heapq.heappop(queue)
        assert i<=M
        if all(z[i%len(z)]for z in H):return i
        heapq.heappush(queue,i+C)
    return None

def save(head,rows,path):
    with path.open('w',newline='')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(rows)

def analyze(out):
    out.mkdir(exist_ok=True,parents=True)
    S=spectra();H=hits(S)
    rows=[];branches=[]
    for k,z in S.items():
        u,v,c=k;target=(2 if v==1 else 0);a=H[k]
        branches.append([*k,target,len(z),a.count(1),next(t for t in range(1,len(z)+1)if a[t%len(z)]),''.join(map(str,z))])
    save('u v kick original period hits first colors_at_0_through_period_minus_1',branches,out/'branches.csv')
    def scan(label,keys,start=True):
        hh=[H[k]for k in keys];M,C,A=join(hh)
        t=first(hh,M,C,A)if start else None
        rows.append([label,len(hh),M,C,len(A),sum(a for j,a in A),t])
        return t
    assert scan('all',H)is None
    for i in (1,2):
        for j in (1,2):scan('uv'+str(i)+str(j),[k for k in H if k[:2]==(i,j)])
    for z in range(3):
        for v in sorted(set(k[z]for k in H)):scan('uvc'[z]+str(v),[k for k in H if k[z]==v])
    scan('actual_changes_only',[k for k in H if k[2]!=(2 if k[1]==1 else 0)])
    for k in H:
        t=scan('except'+''.join(map(str,k)),[kk for kk in H if kk!=k])
        if t:
            assert k==(1,1,3)
            print('best 15/16',t)
            assert sum(h[t%len(h)]for h in H.values())==15
    save('subset branches joint_period shared_mod common_residues hits_per_period first_latency',rows,out/'subsets.csv')
    # Minimal inconsistent triples
    bad=[]
    for n in range(1,4):
        for group in itertools.combinations(H,n):
            m,r,a=join([H[k]for k in group])
            if not a:bad.append(group)
    assert bad==[((1,1,1),(1,1,3),(2,1,i))for i in (1,3)]
    w=[i for i in range(600)if H[1,1,1][i%200]and H[1,1,3][i%300]]
    assert len(w)==43 and not any(i%2 for i in w)
    assert all(not any(H[2,1,i][::2])for i in (1,3))
    # Search all unnamed functions from (u,v) to four colors.
    choices=[];Frows=[]
    for a,c in product(range(4),repeat=2):
        V1=[bytes(y==(a if k[0]==1 else c) for y in x) for k,x in S.items() if k[1]==1]
        allowed=bool(join(V1)[2])
        for b,d in product(range(4),repeat=2):
            F=(a,b,c,d)
            if not allowed:Frows.append([*F,0,None]);continue
            hh=[bytes(y==F[2*(k[0]-1)+k[1]-1]for y in x)for k,x in S.items()]
            M,C,A=join(hh)
            n=sum(w for j,w in A)
            t=first(hh,M,C,A)if A else None
            Frows.append([*F,n,t])
            if n:choices.append(F)
    print('profiles',len(choices),choices)
    save('f11 f12 f21 f22 hits_per_period first_latency',sorted(Frows),out/'profiles.csv')
    assert len(Frows)==256
if __name__=='__main__':analyze(Path(sys.argv[1]))
def binary(S,out):
    rows=[]
    for read in (4,8):
        if read==8:
            # Last transition's native flip, inferred by the defining XOR.
            A={k:bytes((x>>1)^(z[j-1]&1)for j,x in enumerate(z))for k,z in S.items()}
        else:A={k:bytes(0 if x==0 else (read>>(x-1))&1 for x in z)for k,z in S.items()}
        for F in ((0,1,1,0),(1,0,0,1),(0,1,0,1),(1,0,1,0)):
            H=[bytes(y==F[2*(k[0]-1)+k[1]-1]for y in x)for k,x in A.items()]
            M,C,B=join(H)
            n=sum(w for j,w in B)
            t=first(H,M,C,B)if B else None
            rows.append([read,''.join(map(str,F)),n,t])
    save('reader profile hits_per_period first_latency',rows,out/'short.csv')
if __name__=='__main__':binary(spectra(),Path(sys.argv[1]))
def causal(out):
    rows=[]
    for u,v in product((1,2),repeat=2):
        z=(0,0)
        for i,d in enumerate("0u00000002v21202"):
            z=put(z,(i//4)*5+i%4,u if d=='u'else v if d=='v'else int(d))
        for j in range(6):z=step(z)
        for intervention in range(-1,4):
            w=z if intervention==-1 else put(z,2,intervention)
            q=step(w);b=step(q)
            f8=flip(q[1])>>R&1
            f9=[flip(put(b,R,c)[1])>>R&1 for c in range(4)]
            assert len(set(f9))==1
            if intervention==-1:assert f9[0]==(u==v)
            rows.append([u,v,val(z,2),intervention,f8,val(b),*f9])
    save('u v natural_M6 replacement_M6 flip8 r8 flip9_c0 flip9_c1 flip9_c2 flip9_c3',rows,out/'causal.csv')
if __name__=='__main__':causal(Path(sys.argv[1]))
